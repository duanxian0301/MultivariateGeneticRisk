#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Harmonize INTERVAL GWAS and write analysis-ready variant sets."""
from __future__ import annotations

import argparse
import csv
import ctypes
import gc
import gzip
import io
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import traceback
from collections import Counter, defaultdict
from datetime import datetime, timezone, timedelta
from pathlib import Path

ROOT = Path(os.environ.get("INTERVAL_WORKSPACE", "."))
GWAS_DIR = ROOT / "gwas_step2"
MANIFEST = ROOT / "INTERVAL_99_TRAIT_MANIFEST.tsv"
ASTLE_N = ROOT / "supplements" / "astle2016_TableS2_INTERVAL_N.tsv"
DOWNLOAD_STATUS = ROOT / "download_remaining91" / "download_status.json"
OUT = ROOT / "phase2b_99_dual_output"
SCRIPTS = OUT / "scripts"
HM3_SLIM = OUT / "hm3_slim"
HM3_MUNGED = OUT / "hm3_munged"
FULL_DIR = OUT / "full_common_qc"
LOGS = OUT / "logs"
H2_LOGS = OUT / "h2_logs"
SENS_DIR = OUT / "sensitivity"
QC_DIR = OUT / "qc"
STATUS_DIR = OUT / "status"
LOCK_DIR = OUT / "lock8"
REPORTS_DIR = OUT / "reports"

STEP2 = ROOT / "ldsc_step2"
STEP2_MUNGED = STEP2 / "munged"
STEP2_SLIM = STEP2 / "harmonized"
STEP2_QC = STEP2 / "results" / "step2_harmonize_munge_qc.tsv"
STEP2_H2 = STEP2 / "results" / "step2_ldsc_h2.tsv"
TOOLS = STEP2 / "tools" / "ldsc"
WORKER_PY = Path(os.environ.get("INTERVAL_LDSC_PYTHON", "python"))
ORCH_PY = Path(os.environ.get("INTERVAL_PYTHON_EXE", "python"))

REF_DIR = Path(os.environ.get("INTERVAL_EUR_W_LD_CHR", "references/eur_w_ld_chr"))
HM3_PATH = REF_DIR / "w_hm3.snplist"
KG_BIM = Path(os.environ.get("INTERVAL_1KG_PHASE3_EUR_BIM", "references/1kg_phase3_EUR.bim"))
KG_FAM = Path(os.environ.get("INTERVAL_1KG_PHASE3_EUR_FAM", "references/1kg_phase3_EUR.fam"))
PHASE0B_SHA = Path(os.environ.get("INTERVAL_PHASE0B_LDSC_REFERENCE_SHA256_TSV", "references/ldsc_reference_sha256.tsv"))

INFO_MIN_HM3 = 0.9
INFO_MIN_FULL = 0.6
MAF_MIN = 0.01
SAFE_HEADROOM_GIB = 40.0
EXTREME_CHI2_FOR_SENS = 80.0
LOCK8_NAMES = ["HGB", "PLT#", "IPF%", "NE-SSC", "MO-FSC", "LY-FSC", "RDW-SD", "RET-He"]
STEP2_ID_OVERRIDE = {
    "HGB": "HGB",
    "PLT#": "PLT",
    "IPF%": "IPFpct",
    "NE-SSC": "NE_SSC",
    "MO-FSC": "MO_FSC",
    "LY-FSC": "LY_FSC",
    "RDW-SD": "RDW_SD",
    "RET-He": "RET_He",
}
LOCAL_NAME = {
    "IG%.tsv.gz": "IGpct.tsv.gz",
    "RE-LYMP%.tsv.gz": "RE-LYMPpct.tsv.gz",
    "RE-LYMP(L)%.tsv.gz": "RE-LYMP(L)pct.tsv.gz",
    "IPF%.tsv.gz": "IPF_pct.tsv.gz",
}

SHANGHAI = timezone(timedelta(hours=8), name="Asia/Shanghai")
STATUS_PATH = STATUS_DIR / "phase2b_status.json"
HEARTBEAT_PATH = STATUS_DIR / "heartbeat.txt"
PID_PATH = STATUS_DIR / "supervisor.pid"
PIPELINE_LOG = LOGS / "pipeline.log"

ES_CONTINUOUS = 0x80000000
ES_SYSTEM_REQUIRED = 0x00000001
ES_AWAYMODE_REQUIRED = 0x00000040


def now() -> str:
    return datetime.now(SHANGHAI).strftime("%Y-%m-%d %H:%M:%S") + " Asia/Shanghai"


def log(msg: str) -> None:
    line = f"{now()}  {msg}"
    print(line, flush=True)
    PIPELINE_LOG.parent.mkdir(parents=True, exist_ok=True)
    with PIPELINE_LOG.open("a", encoding="utf-8") as f:
        f.write(line + "\n")


def prevent_sleep() -> None:
    try:
        ctypes.windll.kernel32.SetThreadExecutionState(
            ES_CONTINUOUS | ES_SYSTEM_REQUIRED | ES_AWAYMODE_REQUIRED
        )
        log("SetThreadExecutionState: system required + away-mode (prevent sleep)")
    except Exception as e:
        log(f"SetThreadExecutionState failed: {e}")


def allow_sleep() -> None:
    try:
        ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS)
    except Exception:
        pass


def disk_free_bytes(path: Path) -> int:
    usage = shutil.disk_usage(str(path))
    return int(usage.free)


def gib(n) -> float:
    return round(float(n) / (1024 ** 3), 3)

def make_trait_id(name: str) -> str:
    if name in STEP2_ID_OVERRIDE:
        return STEP2_ID_OVERRIDE[name]
    s = name
    s = s.replace("%", "pct")
    s = s.replace("#", "n")
    s = s.replace("(", "").replace(")", "")
    s = s.replace("+", "plus")
    s = s.replace("-", "_")
    s = s.replace(" ", "_")
    return s


def load_traits() -> list:
    astle_rows = list(csv.DictReader(ASTLE_N.open(encoding="utf-8"), delimiter="\t"))
    astle_by_abbr = {r["abbr"]: r for r in astle_rows}
    man = list(csv.DictReader(MANIFEST.open(encoding="utf-8"), delimiter="\t"))
    if len(man) != 99:
        raise RuntimeError(f"Manifest has {len(man)} data rows, expected 99")
    cached_sha = {}
    if DOWNLOAD_STATUS.exists():
        st = json.loads(DOWNLOAD_STATUS.read_text(encoding="utf-8"))
        for rec in st.get("files", {}).values():
            if rec.get("sha256"):
                cached_sha[rec.get("file") or rec.get("manifest_name")] = rec
                if rec.get("manifest_name"):
                    cached_sha[rec["manifest_name"]] = rec

    traits = []
    ids = []
    for r in man:
        name = r["trait_standard_name"]
        kind = "astle" if r["source_class"] == "conventional_astle" else "sysmex"
        if kind == "astle":
            if name not in astle_by_abbr:
                raise RuntimeError(f"No Astle Table S2 N for {name}")
            a = astle_by_abbr[name]
            n = int(a["interval_n"])
            nf = int(a["interval_n_female"])
            nm = int(a["interval_n_male"])
            meta = ""
            m = re.search(r"_N(\d+)_", r["file_name"])
            if m:
                meta = m.group(1)
            n_source = (
                "Astle et al. 2016 Supplemental Table 2 "
                "(mmc2.xlsx / astle2016_TableS2_INTERVAL_N.tsv); "
                f"INTERVAL N = N females + N males = {nf} + {nm} = {n}. "
                f"Not the filename meta-N {meta or 'NA'}."
            )
        else:
            if not str(r["sample_n"]).strip().isdigit():
                raise RuntimeError(f"Missing Sysmex sample_n for {name}")
            n = int(r["sample_n"])
            n_source = (
                "INTERVAL_99_TRAIT_MANIFEST.tsv sample_n, documented as "
                "Akbari et al. 2023 Supplementary Data 2 "
                "'Number of participants contributing to GWAS'."
            )
        man_file = r["file_name"]
        local_file = LOCAL_NAME.get(man_file, man_file)
        src = GWAS_DIR / local_file
        exp = int(r["file_bytes"]) if str(r["file_bytes"]).strip().isdigit() else None
        tid = make_trait_id(name)
        ids.append(tid)
        sha_rec = cached_sha.get(local_file) or cached_sha.get(man_file) or {}
        traits.append({
            "id": tid,
            "name": name,
            "long_name": r.get("trait_long_name", ""),
            "kind": kind,
            "source_class": r["source_class"],
            "manifest_file": man_file,
            "file": local_file,
            "src": src,
            "expected_bytes": exp,
            "N": n,
            "N_source": n_source,
            "sample_n_basis": r.get("sample_n_basis", ""),
            "url": r.get("file_url", ""),
            "cached_sha256": sha_rec.get("sha256") or "",
            "cached_gzip_magic": sha_rec.get("gzip_magic") or "",
            "is_lock8": name in LOCK8_NAMES,
        })
    if len(set(ids)) != len(ids):
        dups = [i for i, c in Counter(ids).items() if c > 1]
        raise RuntimeError(f"Non-unique trait IDs: {dups}")
    lock = [t for t in traits if t["is_lock8"]]
    rest = [t for t in traits if not t["is_lock8"]]
    if len(lock) != 8:
        raise RuntimeError(f"Lock-8 set has {len(lock)} traits, expected 8")
    lock_map = {t["name"]: t for t in lock}
    lock_ordered = [lock_map[n] for n in LOCK8_NAMES]
    return lock_ordered + rest


def load_hm3() -> set:
    snps = set()
    with HM3_PATH.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            snps.add(line.split("\t", 1)[0])
    return snps


def load_1kg():
    """Map (chr, pos) -> list of (rsid, a1, a2). Also rsid set."""
    by_pos = defaultdict(list)
    rsids = set()
    n = 0
    with KG_BIM.open(encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split()
            chrom, snp, _cm, pos, a1, a2 = p[0], p[1], p[2], p[3], p[4], p[5]
            key = (int(chrom), int(pos))
            a1u, a2u = a1.upper(), a2.upper()
            by_pos[key].append((snp, a1u, a2u))
            if snp.startswith("rs"):
                rsids.add(snp)
            n += 1
    return by_pos, rsids, n


def first_rs(val: str) -> str:
    if not val:
        return ""
    for tok in re.split(r"[,;| ]+", val.strip()):
        if tok.startswith("rs") and len(tok) > 2:
            return tok
    return ""


def is_chr(x: str) -> bool:
    if x.startswith("chr") or x.startswith("CHR"):
        x = x[3:]
    return x.isdigit() and 1 <= int(x) <= 22


def finite_float(s):
    try:
        v = float(s)
        if v != v or v in (float("inf"), float("-inf")):
            return None
        return v
    except (TypeError, ValueError):
        return None


class HashingReader(io.RawIOBase):
    """SHA-256 the compressed bytes while gzip decompressed-reads the same handle."""

    def __init__(self, path: Path):
        super().__init__()
        self._f = path.open("rb")
        self.h = hashlib.sha256()
        self.n = 0

    def readable(self) -> bool:
        return True

    def readinto(self, b):
        data = self._f.read(len(b))
        n = len(data)
        if n:
            self.h.update(data)
            self.n += n
            b[:n] = data
        return n

    def read(self, size: int = -1) -> bytes:
        b = self._f.read(size)
        if b:
            self.h.update(b)
            self.n += len(b)
        return b

    def drain_and_close(self) -> str:
        chunk = 256 * 1024
        while True:
            try:
                b = self._f.read(chunk)
            except MemoryError:
                if chunk <= 16 * 1024:
                    raise
                chunk = max(16 * 1024, chunk // 4)
                gc.collect()
                continue
            if not b:
                break
            self.h.update(b)
            self.n += len(b)
        self._f.close()
        return self.h.hexdigest()

    def close(self) -> None:
        try:
            self._f.close()
        except Exception:
            pass


def load_status() -> dict:
    if STATUS_PATH.exists():
        try:
            return json.loads(STATUS_PATH.read_text(encoding="utf-8"))
        except Exception:
            bak = STATUS_PATH.with_suffix(".json.bak")
            if bak.exists():
                return json.loads(bak.read_text(encoding="utf-8"))
    return {
        "started": now(),
        "updated": now(),
        "phase": "init",
        "pid": os.getpid(),
        "traits": {},
        "lock8": {},
        "disk": {},
        "fatal": [],
        "notes": [],
    }


def save_status(st: dict) -> None:
    st["updated"] = now()
    st["pid"] = os.getpid()
    STATUS_DIR.mkdir(parents=True, exist_ok=True)
    tmp = STATUS_PATH.with_suffix(".json.tmp")
    data = json.dumps(st, indent=2, ensure_ascii=False, default=str)
    tmp.write_text(data, encoding="utf-8")
    if STATUS_PATH.exists():
        shutil.copy2(STATUS_PATH, STATUS_PATH.with_suffix(".json.bak"))
    tmp.replace(STATUS_PATH)
    HEARTBEAT_PATH.write_text(now(), encoding="utf-8")

def parse_munge_log(path: Path) -> dict:
    out = {"munge_log": str(path)}
    if not path.exists():
        return out
    text = path.read_text(encoding="utf-8", errors="replace")
    patterns = {
        "munge_read_variants": r"Read list of (\d+) SNPs from --merge-alleles",
        "munge_dropped_p": r"Removed (\d+) SNPs with p-?values? outside of \(0,1\]",
        "munge_dropped_info": r"Removed (\d+) SNPs with INFO",
        "munge_dropped_maf": r"Removed (\d+) SNPs with MAF",
        "munge_dropped_strand_ambiguous": r"Removed (\d+) SNPs with strand-ambiguous",
        "munge_dropped_allele_mismatch": r"Removed (\d+) variants? that did not match",
        "munge_dropped_dup": r"Removed (\d+) SNPs with duplicated rs numbers",
        "munge_written": r"Writing summary statistics for (\d+) SNPs",
        "munge_mean_chi2": r"Mean chi\^2 = ([0-9.eE+-]+)",
        "munge_lambda": r"Lambda GC = ([0-9.eE+-]+)",
        "munge_max_chi2": r"Max chi\^2 = ([0-9.eE+-]+)",
        "N_used_by_munge": r"Using N = ([0-9.eE+-]+)",
    }
    for k, pat in patterns.items():
        m = re.search(pat, text, re.I)
        if m:
            out[k] = m.group(1)
    out["munge_log_tail"] = "\n".join(text.strip().splitlines()[-30:])
    return out


def parse_h2_log(path: Path) -> dict:
    out = {"h2_log": str(path)}
    if not path.exists():
        return out
    text = path.read_text(encoding="utf-8", errors="replace")

    def grab(pat, key, typ=float):
        m = re.search(pat, text, re.I | re.M)
        if m and key not in out:
            try:
                out[key] = typ(m.group(1))
                if m.lastindex and m.lastindex >= 2:
                    out[key + "_se"] = typ(m.group(2))
            except ValueError:
                out[key] = m.group(1)

    grab(r"After merging with reference panel LD,\s+(\d+) SNPs remain", "n_snp_after_refld", int)
    grab(r"After merging with regression SNP LD,\s+(\d+) SNPs remain", "n_snp", int)
    grab(r"Using two-step estimator with cutoff at (\d+)", "two_step_cutoff", int)
    grab(r"Mean Chi\^2(?: among remaining SNPs)?:\s+([0-9.eE+-]+)", "mean_chi2")
    grab(r"Mean chi\^2\s*=\s*([0-9.eE+-]+)", "mean_chi2")
    grab(r"Lambda GC\s*:?\s*([0-9.eE+-]+)", "lambda_gc")
    grab(r"Lambda GC\s*=\s*([0-9.eE+-]+)", "lambda_gc")
    grab(r"Max Chi\^2\s*:?\s*([0-9.eE+-]+)", "max_chi2")
    grab(r"Max chi\^2\s*=\s*([0-9.eE+-]+)", "max_chi2")
    grab(r"Total Observed scale h2[:\s]+([0-9.eE+-]+)\s*\(\s*([0-9.eE+-]+)\s*\)", "h2")
    grab(r"Intercept[:\s]+([0-9.eE+-]+)\s*\(\s*([0-9.eE+-]+)\s*\)", "intercept")
    grab(r"Ratio[:\s]+([0-9.eE+-]+)\s*\(\s*([0-9.eE+-]+)\s*\)", "ratio")
    warns = []
    for line in text.splitlines():
        up = line.upper()
        if "WARNING" in up or "CAUTION" in up or line.strip().startswith("ERROR"):
            warns.append(line.strip())
    out["warnings"] = " | ".join(warns[:8])
    out["h2_log_excerpt"] = "\n".join(text.strip().splitlines()[-40:])
    return out


def run_logged(cmd, env, cons_path: Path, cwd=None) -> int:
    cons_path.parent.mkdir(parents=True, exist_ok=True)
    with cons_path.open("w", encoding="utf-8") as cons:
        cons.write("CMD " + " ".join(str(c) for c in cmd) + "\n")
        cons.write("CWD " + str(cwd or TOOLS) + "\n")
        cons.write("START " + now() + "\n")
        cons.flush()
        proc = subprocess.run(
            [str(c) for c in cmd],
            cwd=str(cwd or TOOLS),
            env=env,
            stdout=cons,
            stderr=subprocess.STDOUT,
        )
        cons.write(f"\nEND {now()} exit={proc.returncode}\n")
    return proc.returncode


def column_map(trait: dict, header: list) -> tuple:
    idx = {c: i for i, c in enumerate(header)}
    if header and header[0].startswith("#"):
        bare = header[0][1:]
        if bare not in idx:
            idx[bare] = 0
    if trait["kind"] == "astle":
        need = ["CHR", "BP", "REF", "ALT", "EFFECT_INT", "SE_INT", "P_INT", "ALT_FREQ_INT", "INFO_INT"]
        missing = [c for c in need if c not in idx]
        if missing:
            raise RuntimeError(f"{trait['name']} missing INTERVAL columns: {missing}")
        rsid_col = "ID" if "ID" in idx else "ID_dbSNP49"
        if rsid_col not in idx:
            raise RuntimeError(f"{trait['name']} has no ID/ID_dbSNP49")
        cols = {
            "rsid": rsid_col, "chr": "CHR", "bp": "BP",
            "a1": "ALT", "a2": "REF",
            "beta": "EFFECT_INT", "se": "SE_INT", "p": "P_INT",
            "frq": "ALT_FREQ_INT", "info": "INFO_INT",
        }
    else:
        rsid_col = "ID_dbSNP"
        need = ["CHR", "BP", "REF", "ALT", "EFFECT", "SE", "P", "ALT_FREQ", "INFO", rsid_col]
        missing = [c for c in need if c not in idx]
        if missing:
            raise RuntimeError(f"{trait['name']} missing columns: {missing}")
        cols = {
            "rsid": rsid_col, "chr": "CHR", "bp": "BP",
            "a1": "ALT", "a2": "REF",
            "beta": "EFFECT", "se": "SE", "p": "P",
            "frq": "ALT_FREQ", "info": "INFO",
        }
    return {k: idx[v] for k, v in cols.items()}, cols

def process_trait(trait: dict, hm3: set, kg_by_pos, status_rec: dict) -> dict:
    src = trait["src"]
    tid = trait["id"]
    slim_path = HM3_SLIM / f"{tid}.slim.tsv"
    full_path = FULL_DIR / f"{tid}.full_common_qc.tsv.gz"
    qc_path = QC_DIR / f"{tid}.extract_qc.json"
    loci_path = QC_DIR / f"{tid}.high_chi2_loci.tsv"
    tmp_slim = slim_path.with_name(slim_path.name + ".partial")
    tmp_full = full_path.with_suffix(full_path.suffix + ".partial")

    qc = {
        "trait_id": tid,
        "trait_name": trait["name"],
        "kind": trait["kind"],
        "source_file": str(src),
        "manifest_file": trait["manifest_file"],
        "N": trait["N"],
        "N_source": trait["N_source"],
        "expected_bytes": trait["expected_bytes"],
        "on_disk_bytes": src.stat().st_size if src.exists() else None,
        "gzip_magic": "",
        "sha256": "",
        "cached_sha256": trait.get("cached_sha256") or "",
        "sha256_match_cached": None,
        "header": "",
        "n_header_fields": 0,
        "rsid_column_used": None,
        "effect_column": None,
        "raw_rows": 0,
        "rows_field_mismatch": 0,
        "non_autosome": 0,
        "autosome": 0,
        "indel_or_non_acgt_or_a1eqa2": 0,
        "rsid_present": 0,
        "rsid_in_hm3": 0,
        "invalid_effect": 0,
        "valid_effect_autosome_biallelic": 0,
        "hm3_dropped_info": 0,
        "hm3_dropped_maf": 0,
        "hm3_written": 0,
        "hm3_ambiguous_at_gc": 0,
        "full_info_missing": 0,
        "full_dropped_info": 0,
        "full_dropped_maf": 0,
        "full_matched_1kg": 0,
        "full_allele_mismatch_at_1kg_pos": 0,
        "full_not_in_1kg": 0,
        "full_written_1kg": 0,
        "full_written_hm3_only": 0,
        "full_written": 0,
        "full_ambiguous_at_gc": 0,
        "raw_variant_keys": 0,
        "raw_duplicate_variant_keys": 0,
        "raw_duplicate_rsids": 0,
        "high_chi2_ge80_hm3": 0,
        "max_chi2_seen_hm3": 0.0,
        "seconds": 0.0,
        "started": now(),
    }

    if not src.exists():
        raise RuntimeError(f"Raw file missing: {src}")
    if trait["expected_bytes"] is not None and qc["on_disk_bytes"] != trait["expected_bytes"]:
        raise RuntimeError(
            f"Size mismatch {src.name}: on disk {qc['on_disk_bytes']} != expected {trait['expected_bytes']}"
        )

    with src.open("rb") as f:
        magic = f.read(4)
    qc["gzip_magic"] = " ".join(f"{b:02x}" for b in magic)
    if magic != b"\x1f\x8b\x08\x04":
        if magic[:3] != b"\x1f\x8b\x08":
            raise RuntimeError(f"Bad gzip magic {qc['gzip_magic']} for {src.name}")
        log(f"NOTE {trait['name']}: gzip magic {qc['gzip_magic']} is not bgzip 1f 8b 08 04")

    t0 = time.time()
    log(f"EXTRACT start {trait['name']} ({tid}) from {src.name} size={qc['on_disk_bytes']}")

    reader = HashingReader(src)
    seen_keys = set()
    rsid_counts = Counter()
    high_loci = []

    try:
        with gzip.open(reader, "rt", encoding="utf-8", errors="replace") as fin, \
                tmp_slim.open("w", encoding="utf-8", newline="\n") as fslim, \
                gzip.open(tmp_full, "wt", encoding="utf-8", newline="\n") as ffull:
            header_line = fin.readline()
            header = header_line.rstrip("\n").split("\t")
            qc["header"] = header_line.rstrip("\n")
            qc["n_header_fields"] = len(header)
            j, cols_used = column_map(trait, header)
            qc["rsid_column_used"] = cols_used["rsid"]
            qc["effect_column"] = cols_used["beta"]
            fslim.write("SNP\tA1\tA2\tBETA\tP\tFRQ\tINFO\tSE\n")
            ffull.write(
                "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tFRQ\tINFO\t"
                "SNP_GWAS\tSNP_1KG\tALLELE_MATCH\tIN_HM3\tSOURCE\n"
            )
            max_j = max(j.values())
            for line in fin:
                qc["raw_rows"] += 1
                f = line.rstrip("\n").split("\t")
                if len(f) <= max_j:
                    qc["rows_field_mismatch"] += 1
                    continue
                chrom = f[j["chr"]]
                if not is_chr(chrom):
                    qc["non_autosome"] += 1
                    continue
                qc["autosome"] += 1
                try:
                    chr_i = int(chrom[3:] if chrom.lower().startswith("chr") else chrom)
                    bp_i = int(float(f[j["bp"]]))
                except (TypeError, ValueError):
                    qc["non_autosome"] += 1
                    continue
                a1 = f[j["a1"]].upper()
                a2 = f[j["a2"]].upper()
                vkey = (chr_i, bp_i, a1, a2)
                if vkey in seen_keys:
                    qc["raw_duplicate_variant_keys"] += 1
                else:
                    seen_keys.add(vkey)
                rs = first_rs(f[j["rsid"]])
                if rs:
                    qc["rsid_present"] += 1
                    rsid_counts[rs] += 1
                if a1 not in "ACGT" or a2 not in "ACGT" or a1 == a2:
                    qc["indel_or_non_acgt_or_a1eqa2"] += 1
                    continue
                beta = finite_float(f[j["beta"]])
                se = finite_float(f[j["se"]])
                p = finite_float(f[j["p"]])
                frq = finite_float(f[j["frq"]])
                info = finite_float(f[j["info"]])
                if beta is None or se is None or se <= 0 or p is None or not (0 < p <= 1):
                    qc["invalid_effect"] += 1
                    continue
                qc["valid_effect_autosome_biallelic"] += 1

                in_hm3 = bool(rs) and (rs in hm3)
                if rs and in_hm3:
                    qc["rsid_in_hm3"] += 1

                hm3_ok = False
                if in_hm3:
                    if info is None or info < INFO_MIN_HM3:
                        qc["hm3_dropped_info"] += 1
                    elif frq is None or frq < MAF_MIN or frq > (1 - MAF_MIN):
                        qc["hm3_dropped_maf"] += 1
                    else:
                        hm3_ok = True
                        if {a1, a2} in ({"A", "T"}, {"C", "G"}):
                            qc["hm3_ambiguous_at_gc"] += 1
                        fslim.write(f"{rs}\t{a1}\t{a2}\t{beta}\t{p}\t{frq}\t{info}\t{se}\n")
                        qc["hm3_written"] += 1
                        chi2 = (beta / se) ** 2
                        if chi2 > qc["max_chi2_seen_hm3"]:
                            qc["max_chi2_seen_hm3"] = chi2
                        if chi2 >= EXTREME_CHI2_FOR_SENS:
                            qc["high_chi2_ge80_hm3"] += 1
                            if len(high_loci) < 200:
                                high_loci.append((chi2, rs, chr_i, bp_i, a1, a2, beta, se, p))

                maf_ok = frq is not None and (MAF_MIN <= frq <= (1 - MAF_MIN))
                info_ok_full = info is not None and info >= INFO_MIN_FULL
                if info is None:
                    qc["full_info_missing"] += 1
                elif info < INFO_MIN_FULL:
                    qc["full_dropped_info"] += 1
                if not maf_ok:
                    qc["full_dropped_maf"] += 1

                kg_hits = kg_by_pos.get((chr_i, bp_i))
                allele_match = ""
                snp_1kg = ""
                matched_1kg = False
                if kg_hits:
                    for kg_rs, kg_a1, kg_a2 in kg_hits:
                        if {kg_a1, kg_a2} == {a1, a2}:
                            matched_1kg = True
                            snp_1kg = kg_rs
                            if a1 == kg_a1 and a2 == kg_a2:
                                allele_match = "exact"
                            else:
                                allele_match = "swapped"
                            break
                    if not matched_1kg:
                        qc["full_allele_mismatch_at_1kg_pos"] += 1
                else:
                    qc["full_not_in_1kg"] += 1
                if matched_1kg:
                    qc["full_matched_1kg"] += 1

                write_full = False
                source = ""
                if matched_1kg and maf_ok and info_ok_full:
                    write_full = True
                    source = "1kg"
                    qc["full_written_1kg"] += 1
                elif hm3_ok:
                    write_full = True
                    source = "hm3_only"
                    qc["full_written_hm3_only"] += 1
                    if not allele_match:
                        allele_match = "not_in_1kg" if not kg_hits else "allele_mismatch"

                if write_full:
                    if {a1, a2} in ({"A", "T"}, {"C", "G"}):
                        qc["full_ambiguous_at_gc"] += 1
                    snp_primary = rs or snp_1kg or f"{chr_i}:{bp_i}:{a2}:{a1}"
                    ffull.write(
                        f"{snp_primary}\t{chr_i}\t{bp_i}\t{a1}\t{a2}\t"
                        f"{beta}\t{se}\t{p}\t{frq}\t{info if info is not None else ''}\t"
                        f"{rs}\t{snp_1kg}\t{allele_match}\t"
                        f"{int(in_hm3)}\t{source}\n"
                    )
                    qc["full_written"] += 1
    finally:
        digest = reader.drain_and_close()
        qc["sha256"] = digest
        qc["sha256_bytes_hashed"] = reader.n

    if trait.get("cached_sha256"):
        qc["sha256_match_cached"] = digest == trait["cached_sha256"]
        if not qc["sha256_match_cached"]:
            log(f"SHA256 MISMATCH {trait['name']}: cached {trait['cached_sha256']} got {digest}")

    qc["raw_variant_keys"] = len(seen_keys)
    qc["raw_duplicate_rsids"] = sum(c - 1 for c in rsid_counts.values() if c > 1)
    qc["seconds"] = round(time.time() - t0, 1)
    qc["ended"] = now()
    qc["hm3_slim_path"] = str(slim_path)
    qc["full_path"] = str(full_path)

    tmp_slim.replace(slim_path)
    tmp_full.replace(full_path)
    qc["hm3_slim_bytes"] = slim_path.stat().st_size
    qc["full_bytes"] = full_path.stat().st_size

    if high_loci:
        high_loci.sort(reverse=True)
        with loci_path.open("w", encoding="utf-8", newline="\n") as lf:
            lf.write("chi2\tSNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\n")
            for row in high_loci:
                lf.write("\t".join(str(x) for x in row) + "\n")
        qc["high_chi2_loci_path"] = str(loci_path)

    qc_path.write_text(json.dumps(qc, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    log(
        f"EXTRACT done {trait['name']}: raw={qc['raw_rows']:,} "
        f"hm3_written={qc['hm3_written']:,} full_written={qc['full_written']:,} "
        f"(1kg={qc['full_written_1kg']:,} hm3_only={qc['full_written_hm3_only']:,}) "
        f"in {qc['seconds']}s sha256={digest[:12]}..."
    )
    return qc

def reextract_hm3_from_full(trait: dict, hm3: set, qc: dict) -> dict:
    """Apply INFO>=0.9, MAF>=0.01, official HM3 list to FULL; compare to direct slim."""
    tid = trait["id"]
    full_path = FULL_DIR / f"{tid}.full_common_qc.tsv.gz"
    slim_path = HM3_SLIM / f"{tid}.slim.tsv"
    if not slim_path.exists():
        slim_path = HM3_SLIM / f"{tid}.slim.tsv.gz"
    rex = {
        "trait_id": tid,
        "full_rows": 0,
        "reextract_n": 0,
        "direct_hm3_n": 0,
        "overlap_n": 0,
        "missing_from_full": 0,
        "extra_in_reextract": 0,
        "beta_mismatch": 0,
        "gate5_pass": False,
    }
    def _open_text(path):
        return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else path.open(encoding="utf-8")

    direct = {}
    with _open_text(slim_path) as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            direct[p[0]] = p
    rex["direct_hm3_n"] = len(direct)

    reex = {}
    with gzip.open(full_path, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            rex["full_rows"] += 1
            p = line.rstrip("\n").split("\t")
            rs = p[ix["SNP_GWAS"]]
            if not rs or rs not in hm3:
                continue
            info = finite_float(p[ix["INFO"]])
            frq = finite_float(p[ix["FRQ"]])
            if info is None or info < INFO_MIN_HM3:
                continue
            if frq is None or frq < MAF_MIN or frq > (1 - MAF_MIN):
                continue
            reex[rs] = p

    rex["reextract_n"] = len(reex)
    missing = [s for s in direct if s not in reex]
    extra = [s for s in reex if s not in direct]
    rex["missing_from_full"] = len(missing)
    rex["extra_in_reextract"] = len(extra)
    rex["overlap_n"] = rex["direct_hm3_n"] - rex["missing_from_full"]
    n_chk = 0
    for s, prow in reex.items():
        if s in direct:
            b1 = finite_float(direct[s][3])
            b2 = finite_float(prow[ix["BETA"]])
            if b1 is None or b2 is None or (
                abs(b1 - b2) > 1e-10 and abs(b1 - b2) > 1e-8 * max(abs(b1), abs(b2), 1.0)
            ):
                rex["beta_mismatch"] += 1
            n_chk += 1
    rex["beta_checked"] = n_chk
    rex["missing_examples"] = missing[:10]
    rex["extra_examples"] = extra[:10]
    rex["gate5_pass"] = (rex["missing_from_full"] == 0 and rex["beta_mismatch"] == 0)
    (QC_DIR / f"{tid}.reextract_hm3.json").write_text(
        json.dumps(rex, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    log(
        f"REEXTRACT {trait['name']}: direct={rex['direct_hm3_n']:,} "
        f"from_full={rex['reextract_n']:,} missing={rex['missing_from_full']} "
        f"extra={rex['extra_in_reextract']} beta_mismatch={rex['beta_mismatch']} "
        f"PASS={rex['gate5_pass']}"
    )
    return rex


def munge_trait(trait: dict, env: dict) -> dict:
    tid = trait["id"]
    slim = HM3_SLIM / f"{tid}.slim.tsv"
    slim_gz = HM3_SLIM / f"{tid}.slim.tsv.gz"
    if (not slim.exists()) and slim_gz.exists():
        log(f"Decompress {slim_gz.name} -> {slim.name} for munge")
        with gzip.open(slim_gz, "rt", encoding="utf-8") as fin, slim.open("w", encoding="utf-8", newline="\n") as fout:
            shutil.copyfileobj(fin, fout)

    munge_out = HM3_MUNGED / tid
    munge_log = LOGS / f"munge_{tid}.log"
    cmd = [
        str(WORKER_PY), str(TOOLS / "munge_sumstats.py"),
        "--sumstats", str(slim),
        "--signed-sumstats", "BETA,0",
        "--snp", "SNP", "--a1", "A1", "--a2", "A2",
        "--p", "P", "--frq", "FRQ", "--info", "INFO",
        "--info-min", str(INFO_MIN_HM3),
        "--maf-min", str(MAF_MIN),
        "--N", str(trait["N"]),
        "--merge-alleles", str(HM3_PATH),
        "--chunksize", "500000",
        "--out", str(munge_out),
    ]
    rc = run_logged(cmd, env, munge_log)
    parsed = parse_munge_log(munge_log)
    parsed["munge_exit"] = rc
    ss = Path(str(munge_out) + ".sumstats.gz")
    if not ss.exists():
        alt = HM3_MUNGED / f"{tid}.sumstats.gz"
        if alt.exists():
            ss = alt
    parsed["munged_path"] = str(ss) if ss.exists() else ""
    if ss.exists():
        nss = n_z = 0
        with gzip.open(ss, "rt") as f:
            hdr = f.readline()
            parsed["munged_header"] = hdr.strip()
            cols = hdr.strip().split()
            try:
                z_i = cols.index("Z")
            except ValueError:
                z_i = 3
            for line in f:
                nss += 1
                parts = line.split()
                if len(parts) > z_i and parts[z_i] not in ("", ".", "NA", "nan"):
                    n_z += 1
        parsed["munged_n_snp"] = nss
        parsed["munged_n_snp_nonmissing"] = n_z
        parsed["munged_bytes"] = ss.stat().st_size
    log(f"MUNGE {trait['name']} exit={rc} n_snp={parsed.get('munged_n_snp')}")
    return parsed


def h2_trait(trait: dict, env: dict, munged: dict) -> dict:
    tid = trait["id"]
    ss = Path(munged.get("munged_path") or "")
    if not ss.exists():
        return {"h2_exit": None, "error": "no munged sumstats"}
    h2_stem = H2_LOGS / f"h2_{tid}"
    cons = H2_LOGS / f"h2_{tid}.console.log"
    cmd = [
        str(WORKER_PY), str(TOOLS / "ldsc.py"),
        "--h2", str(ss),
        "--ref-ld-chr", str(REF_DIR) + os.sep,
        "--w-ld-chr", str(REF_DIR) + os.sep,
        "--out", str(h2_stem),
    ]
    rc = run_logged(cmd, env, cons)
    official = Path(str(h2_stem) + ".log")
    parsed = parse_h2_log(official if official.exists() else cons)
    parsed["h2_exit"] = rc
    if "h2" in parsed and "h2_se" in parsed and parsed["h2_se"]:
        try:
            parsed["h2_z"] = float(parsed["h2"]) / float(parsed["h2_se"])
        except (TypeError, ValueError, ZeroDivisionError):
            parsed["h2_z"] = None
    else:
        parsed["h2_z"] = None
    z = parsed.get("h2_z")
    if z is None:
        parsed["h2_tier"] = "no_estimate"
    elif z >= 4:
        parsed["h2_tier"] = "Z>=4"
    elif z >= 2:
        parsed["h2_tier"] = "Z_2_to_4"
    else:
        parsed["h2_tier"] = "Z<2"
    log(
        f"H2 {trait['name']} exit={rc} h2={parsed.get('h2')} SE={parsed.get('h2_se')} "
        f"Z={None if z is None else round(z, 2)} intercept={parsed.get('intercept')} "
        f"mean_chi2={parsed.get('mean_chi2')} n_snp={parsed.get('n_snp')}"
    )
    return parsed


def run_sensitivity(trait: dict, env: dict, munged: dict, h2: dict) -> dict:
    """Chi-square caps 30 and 80, without overwriting official h2 logs."""
    tid = trait["id"]
    ss = Path(munged.get("munged_path") or "")
    out = {"ran": False, "caps": {}}
    maxc = h2.get("max_chi2")
    try:
        maxc_f = float(maxc) if maxc is not None and str(maxc) != "" else 0.0
    except (TypeError, ValueError):
        maxc_f = 0.0
    # Caller already decided to run; do not drop caps just because the h2 log omitted Max Chi^2.
    out["ran"] = True
    out["official_h2_log_max_chi2"] = maxc_f if maxc_f else None
    for cap in (30, 80):
        stem = SENS_DIR / f"h2_{tid}_chisqmax{cap}"
        cons = SENS_DIR / f"h2_{tid}_chisqmax{cap}.console.log"
        cmd = [
            str(WORKER_PY), str(TOOLS / "ldsc.py"),
            "--h2", str(ss),
            "--ref-ld-chr", str(REF_DIR) + os.sep,
            "--w-ld-chr", str(REF_DIR) + os.sep,
            "--chisq-max", str(float(cap)),
            "--out", str(stem),
        ]
        rc = run_logged(cmd, env, cons)
        official = Path(str(stem) + ".log")
        parsed = parse_h2_log(official if official.exists() else cons)
        parsed["h2_exit"] = rc
        if "h2" in parsed and parsed.get("h2_se"):
            try:
                parsed["h2_z"] = float(parsed["h2"]) / float(parsed["h2_se"])
            except (TypeError, ValueError, ZeroDivisionError):
                parsed["h2_z"] = None
        out["caps"][str(cap)] = {k: v for k, v in parsed.items() if k != "h2_log_excerpt"}
        log(f"SENS {trait['name']} chisq-max={cap} h2={parsed.get('h2')} SE={parsed.get('h2_se')}")
    loci = QC_DIR / f"{tid}.high_chi2_loci.tsv"
    if loci.exists():
        out["loci_path"] = str(loci)
        rows = loci.read_text(encoding="utf-8").splitlines()[1:6]
        out["top_loci"] = rows
    (SENS_DIR / f"{tid}_sensitivity.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    return out

def compare_to_step2(trait: dict, qc: dict, munged: dict, h2: dict) -> dict:
    """Consistency check against existing 8-trait HM3 outputs. Never overwrites them."""
    tid = trait["id"]
    out = {"trait_id": tid, "compared": False, "ok": False, "notes": []}
    old_slim = STEP2_SLIM / f"{tid}.slim.tsv"
    old_munged = STEP2_MUNGED / f"{tid}.sumstats.gz"
    if not old_slim.exists() or not old_munged.exists():
        out["notes"].append("missing historical slim or munged")
        return out
    out["compared"] = True
    if STEP2_QC.exists():
        rows = list(csv.DictReader(STEP2_QC.open(encoding="utf-8"), delimiter="\t"))
        hist = next((r for r in rows if r.get("trait_id") == tid), None)
        if hist:
            for key, newk in [
                ("raw_rows", "raw_rows"),
                ("written_for_munge", "hm3_written"),
                ("rsid_in_hm3", "rsid_in_hm3"),
            ]:
                if hist.get(key) not in (None, ""):
                    try:
                        hv, nv = int(hist[key]), int(qc.get(newk) or -1)
                        out[f"hist_{key}"] = hv
                        out[f"new_{newk}"] = nv
                        if hv != nv:
                            out["notes"].append(f"{key} hist={hv} new={nv}")
                    except ValueError:
                        pass
    new_snps = set()
    slim_new = HM3_SLIM / f"{tid}.slim.tsv"
    if not slim_new.exists():
        slim_new = HM3_SLIM / f"{tid}.slim.tsv.gz"
    opener = gzip.open(slim_new, "rt", encoding="utf-8") if str(slim_new).endswith(".gz") else slim_new.open(encoding="utf-8")
    with opener as f:
        f.readline()
        for line in f:
            new_snps.add(line.split("\t", 1)[0])
    old_snps = set()
    with old_slim.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            old_snps.add(line.split("\t", 1)[0])
    only_new = new_snps - old_snps
    only_old = old_snps - new_snps
    out["slim_n_new"] = len(new_snps)
    out["slim_n_old"] = len(old_snps)
    out["slim_only_new"] = len(only_new)
    out["slim_only_old"] = len(only_old)
    out["slim_only_new_ex"] = list(sorted(only_new)[:8])
    out["slim_only_old_ex"] = list(sorted(only_old)[:8])
    if only_new or only_old:
        out["notes"].append(
            f"slim SNP set differs: only_new={len(only_new)} only_old={len(only_old)}"
        )
    def _count_munged(path):
        n_all = n_z = 0
        with gzip.open(path, "rt") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            try:
                z_i = hdr.index("Z")
            except ValueError:
                z_i = 3 if len(hdr) > 3 else 0
            for line in f:
                n_all += 1
                cols = line.rstrip("\n").split("\t")
                if len(cols) > z_i and cols[z_i] not in ("", ".", "NA", "nan"):
                    n_z += 1
        return n_all, n_z
    old_all, old_n = _count_munged(old_munged)
    out["munged_n_old_all_rows"] = old_all
    out["munged_n_old"] = old_n
    out["munged_n_new"] = munged.get("munged_n_snp")
    out["munged_n_new_nonmissing"] = munged.get("munged_n_snp_nonmissing")
    compare_new = munged.get("munged_n_snp_nonmissing", munged.get("munged_n_snp"))
    # Official munge --merge-alleles writes one row per HM3 SNP (including missing Z).
    # Lock comparison uses nonmissing Z only. All-rows != nonmissing is expected and is not a failure.
    new_all = munged.get("munged_n_snp")
    if new_all not in (None, "") and old_all and int(new_all) != int(old_n):
        out["notes"].append(
            f"note: munge all-rows new={new_all} hist={old_all}; "
            f"comparison uses nonmissing Z new={compare_new} hist={old_n}"
        )
    if compare_new != old_n:
        out["notes"].append(f"munged nonmissing Z hist={old_n} new={compare_new} (all_rows hist={old_all})")
    if STEP2_H2.exists():
        rows = list(csv.DictReader(STEP2_H2.open(encoding="utf-8"), delimiter="\t"))
        hist = next((r for r in rows if r.get("trait_id") == tid), None)
        if hist:
            out["hist_h2"] = hist.get("h2_observed")
            out["hist_h2_se"] = hist.get("h2_se")
            out["hist_intercept"] = hist.get("intercept")
            out["hist_n_snp"] = hist.get("n_snp")
            out["new_h2"] = h2.get("h2")
            out["new_h2_se"] = h2.get("h2_se")
            out["new_intercept"] = h2.get("intercept")
            try:
                if hist.get("h2_observed") and h2.get("h2") is not None:
                    dh = abs(float(hist["h2_observed"]) - float(h2["h2"]))
                    out["h2_abs_diff"] = dh
                    if dh > 1e-4:
                        out["notes"].append(f"h2 differs by {dh}")
            except (TypeError, ValueError):
                out["notes"].append("could not compare h2 floats")
    out["ok"] = (
        out.get("slim_only_new", 1) == 0
        and out.get("slim_only_old", 1) == 0
        and compare_new == old_n
        and not any("h2 differs" in n for n in out["notes"])
    )
    (LOCK_DIR / f"{tid}_vs_step2.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    log(f"LOCK-COMPARE {trait['name']} ok={out['ok']} notes={out['notes']}")
    return out


def gate_summary(trait, qc, rex, munged, h2, lock_cmp=None) -> dict:
    gates = {}
    size_ok = qc.get("on_disk_bytes") == qc.get("expected_bytes") or qc.get("expected_bytes") is None
    magic_ok = str(qc.get("gzip_magic", "")).startswith("1f 8b 08")
    sha_ok = True
    if qc.get("cached_sha256"):
        sha_ok = bool(qc.get("sha256_match_cached"))
    sha_ok = sha_ok and bool(qc.get("sha256")) and len(qc.get("sha256", "")) == 64
    gates["g1_raw_integrity"] = bool(size_ok and magic_ok and sha_ok)
    gates["g2_full_read_audit"] = bool(qc.get("raw_rows", 0) > 0 and qc.get("n_header_fields", 0) > 0)
    hm3_ok = qc.get("hm3_written", 0) > 100000 and munged.get("munge_exit") == 0 and munged.get("munged_n_snp")
    if lock_cmp and lock_cmp.get("compared"):
        hm3_ok = hm3_ok and lock_cmp.get("ok")
    gates["g3_hm3_protocol"] = bool(hm3_ok)
    gates["g4_full_keeps_hm3"] = bool(
        rex.get("missing_from_full", 1) == 0 and qc.get("full_written", 0) >= qc.get("hm3_written", 0)
    )
    gates["g5_hm3_reextract"] = bool(rex.get("gate5_pass"))
    gates["g6_output_hashes"] = bool(
        qc.get("hm3_slim_bytes") and qc.get("full_bytes") and munged.get("munged_n_snp")
    )
    gates["g7_logs_provenance"] = bool(
        trait.get("N") and trait.get("N_source") and h2.get("h2_log") and munged.get("munge_log")
    )
    gates["all_pass"] = all(gates.values())
    failed = [k for k, v in gates.items() if k != "all_pass" and not v]
    gates["failed"] = failed
    return gates


def _write_tsv(path: Path, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    keys = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore", delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: "" if r.get(k) is None else r.get(k) for k in keys})

def write_deliverables(traits: list, st: dict) -> list:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    man_rows = []
    h2_rows = []
    for t in traits:
        rec = st.get("traits", {}).get(t["id"], {})
        qc = rec.get("qc") or {}
        rex = rec.get("reextract") or {}
        munged = rec.get("munge") or {}
        h2 = rec.get("h2") or {}
        gates = rec.get("gates") or {}
        man_rows.append({
            "trait_id": t["id"],
            "trait_name": t["name"],
            "kind": t["kind"],
            "N": t["N"],
            "N_source": t["N_source"],
            "raw_file": t["file"],
            "raw_bytes": qc.get("on_disk_bytes"),
            "raw_sha256": qc.get("sha256"),
            "gzip_magic": qc.get("gzip_magic"),
            "raw_rows": qc.get("raw_rows"),
            "autosome": qc.get("autosome"),
            "rsid_present": qc.get("rsid_present"),
            "raw_duplicate_variant_keys": qc.get("raw_duplicate_variant_keys"),
            "raw_duplicate_rsids": qc.get("raw_duplicate_rsids"),
            "hm3_written": qc.get("hm3_written"),
            "hm3_slim_path": qc.get("hm3_slim_path"),
            "hm3_slim_bytes": qc.get("hm3_slim_bytes"),
            "munged_path": munged.get("munged_path"),
            "munged_n_snp": munged.get("munged_n_snp"),
            "munged_bytes": munged.get("munged_bytes"),
            "full_written": qc.get("full_written"),
            "full_written_1kg": qc.get("full_written_1kg"),
            "full_written_hm3_only": qc.get("full_written_hm3_only"),
            "full_path": qc.get("full_path"),
            "full_bytes": qc.get("full_bytes"),
            "reextract_n": rex.get("reextract_n"),
            "reextract_missing": rex.get("missing_from_full"),
            "reextract_extra": rex.get("extra_in_reextract"),
            "gate5_pass": rex.get("gate5_pass"),
            "gates_all_pass": gates.get("all_pass"),
            "gates_failed": ";".join(gates.get("failed") or []),
            "status": rec.get("status", ""),
            "effect_column": qc.get("effect_column"),
            "rsid_column_used": qc.get("rsid_column_used"),
        })
        z = h2.get("h2_z")
        h2_rows.append({
            "trait_id": t["id"],
            "trait_name": t["name"],
            "kind": t["kind"],
            "N": t["N"],
            "N_source": t["N_source"],
            "h2": h2.get("h2"),
            "h2_se": h2.get("h2_se"),
            "h2_z": None if z is None else round(float(z), 4),
            "h2_tier": h2.get("h2_tier"),
            "intercept": h2.get("intercept"),
            "intercept_se": h2.get("intercept_se"),
            "ratio": h2.get("ratio"),
            "ratio_se": h2.get("ratio_se"),
            "mean_chi2": h2.get("mean_chi2"),
            "lambda_gc": h2.get("lambda_gc"),
            "max_chi2": h2.get("max_chi2"),
            "n_snp": h2.get("n_snp"),
            "two_step_cutoff": h2.get("two_step_cutoff"),
            "munged_n_snp": munged.get("munged_n_snp"),
            "warnings": h2.get("warnings"),
            "h2_log": h2.get("h2_log"),
            "sensitivity_ran": bool((rec.get("sensitivity") or {}).get("ran")),
            "sens_h2_chisqmax30": ((rec.get("sensitivity") or {}).get("caps") or {}).get("30", {}).get("h2"),
            "sens_h2_se_chisqmax30": ((rec.get("sensitivity") or {}).get("caps") or {}).get("30", {}).get("h2_se"),
            "sens_h2_chisqmax80": ((rec.get("sensitivity") or {}).get("caps") or {}).get("80", {}).get("h2"),
            "sens_h2_se_chisqmax80": ((rec.get("sensitivity") or {}).get("caps") or {}).get("80", {}).get("h2_se"),
            "status": rec.get("status", ""),
        })

    man_path_root = ROOT / "INTERVAL_99_DUAL_OUTPUT_MANIFEST.tsv"
    man_path_rep = REPORTS_DIR / "INTERVAL_99_DUAL_OUTPUT_MANIFEST.tsv"
    h2_path_root = ROOT / "INTERVAL_99_H2_SCREENING.tsv"
    h2_path_rep = REPORTS_DIR / "INTERVAL_99_H2_SCREENING.tsv"
    _write_tsv(man_path_root, man_rows)
    _write_tsv(man_path_rep, man_rows)
    _write_tsv(h2_path_root, h2_rows)
    _write_tsv(h2_path_rep, h2_rows)

    n_complete = sum(1 for t in traits if (st.get("traits", {}).get(t["id"], {}).get("status") == "complete"))
    n_fail = sum(1 for t in traits if str(st.get("traits", {}).get(t["id"], {}).get("status", "")).startswith("fail"))
    tiers = Counter(
        (st.get("traits", {}).get(t["id"], {}).get("h2") or {}).get("h2_tier") or "no_estimate"
        for t in traits
    )
    qc_md = _render_qc_report(traits, st, n_complete, n_fail, tiers)
    aud_md = _render_storage_audit(traits, st)
    for p in [
        ROOT / "INTERVAL_99_DOWNLOAD_QC_REPORT.md",
        REPORTS_DIR / "INTERVAL_99_DOWNLOAD_QC_REPORT.md",
        ROOT / "INTERVAL_99_STORAGE_AUDIT.md",
        REPORTS_DIR / "INTERVAL_99_STORAGE_AUDIT.md",
    ]:
        if "DOWNLOAD_QC" in p.name:
            p.write_text(qc_md, encoding="utf-8")
        else:
            p.write_text(aud_md, encoding="utf-8")
    log("Wrote four deliverables to project root and phase2b_99_dual_output/reports/")
    return [
        man_path_root,
        h2_path_root,
        ROOT / "INTERVAL_99_DOWNLOAD_QC_REPORT.md",
        ROOT / "INTERVAL_99_STORAGE_AUDIT.md",
    ]


def _render_qc_report(traits, st, n_complete, n_fail, tiers) -> str:
    lock = st.get("lock8") or {}
    lines = []
    lines.append("# INTERVAL Phenome：99 性状下载质控与双层输出报告")
    lines.append("")
    lines.append(f"- 生成时间：{now()}")
    lines.append("- 本轮只做双层输出与单变量 LDSC h² 筛选；未启动 GenomicSEM、因子 GWAS、PRS、MR 或 99×99 rg。")
    lines.append("- 原始 GWAS 本轮全部保留，未删除。")
    lines.append("")
    lines.append("## 1. 下载核对")
    lines.append("")
    present = sum(1 for t in traits if t["src"].exists())
    size_ok = sum(
        1 for t in traits
        if t["src"].exists() and t["expected_bytes"] and t["src"].stat().st_size == t["expected_bytes"]
    )
    lines.append(f"- 清单 99 项，本地 `gwas_step2` 中对应文件共 {present} 个。")
    lines.append(
        f"- 与清单 `file_bytes` 完全一致：{size_ok} / {present}"
        "（4 个含 `%` 的文件名在本地已改为 `pct` 拼写，字节数仍一致）。"
    )
    lines.append(
        "- 剩余 91 项监督进程于 2026-11-30 08:41:21 Asia/Shanghai 正常退出；"
        "本轮对每项在流式读取时重算 SHA-256，并与 `download_status.json` 中已有哈希对照"
        "（原 8 项测试文件无缓存哈希，以本轮计算值为准）。"
    )
    lines.append("")
    lines.append("## 2. 原 8 项双层锁定")
    lines.append("")
    lines.append(f"- 锁定结论：`{lock.get('verdict', '未完成')}`")
    if lock.get("notes"):
        for n in lock.get("notes") or []:
            lines.append(f"- {n}")
    for tid, rec in (lock.get("per_trait") or {}).items():
        lines.append(
            f"- {tid}: vs Step2 ok={rec.get('ok')} notes={rec.get('notes')}; "
            f"reextract missing={rec.get('missing_from_full')} extra={rec.get('extra_in_reextract')}"
        )
    lines.append("")
    lines.append("## 3. 双层输出与七项门控")
    lines.append("")
    lines.append(f"- 完成（七项门控均通过且已有 h²）：{n_complete} / 99")
    lines.append(f"- 失败或未完成：{n_fail}（详见清单 `gates_failed` / `status` 列）")
    lines.append(
        "- HM3_LDSC：INFO≥0.9、MAF≥0.01、官方 `w_hm3.snplist`、`--merge-alleles`、"
        "`--signed-sumstats BETA,0`；效应等位基因为 ALT，A2 为 REF。"
    )
    lines.append(
        "- FULL_COMMON_QC：不限 HM3；与 1000G Phase 3 EUR GRCh37（`1kg_phase3_EUR`，"
        "已是常染色体、双等位、MAF≥0.01）按 CHR:BP + 等位基因匹配；INFO≥0.6（有 INFO 才过滤，不填补）；"
        "另保留可通过 HM3 层的记录，以便从 FULL 回提 HM3。"
    )
    lines.append(
        "- 36 项 Astle 常规性状只用 INTERVAL 列（EFFECT_INT / SE_INT / P_INT / ALT_FREQ_INT / INFO_INT），"
        "N 来自 Astle 2016 Table S2 男女合计。63 项 Sysmex 的 N 来自清单（Akbari 2023 SD2）。"
    )
    lines.append("")
    lines.append("## 4. 单变量 h² 筛选（不因 h² 低而剔除性状）")
    lines.append("")
    lines.append(f"- Z≥4：{tiers.get('Z>=4', 0)}")
    lines.append(f"- Z 2–4：{tiers.get('Z_2_to_4', 0)}")
    lines.append(f"- Z<2：{tiers.get('Z<2', 0)}")
    lines.append(f"- 无估计：{tiers.get('no_estimate', 0)}")
    lines.append("- 估计方法与 Step 2 相同：two-step，χ² cutoff 30，不排除 MHC。")
    lines.append("- 若官方日志 max χ²≥80，另做 χ² cap 30/80 敏感性（不覆盖官方 h² 日志）。")
    lines.append("")
    lines.append("## 5. 软件与参照")
    lines.append("")
    lines.append(f"- 编排：`{ORCH_PY}`")
    lines.append(
        f"- munge / LDSC worker：`{WORKER_PY}`"
        "（Step 2 venv；由 `D:\\\\conda\\\\envs\\\\sc` 创建，含 bitarray；"
        "`sc` 环境本身缺 bitarray，未改官方 ldsc 树）"
    )
    lines.append(
        "- EUR HM3 LD scores：`D:\\\\LDSC\\\\ldsc-master\\\\eur_w_ld_chr\\\\`；"
        "本轮复核 45 个文件 SHA-256 仍与 `PHASE0B_LDSC_REFERENCE_SHA256.tsv` 一致。"
    )
    lines.append(
        "- 1000G：`D:\\\\codex\\\\SCZ\\\\02_LD_REFERENCE\\\\LD_1KG_EUR\\\\processed\\\\1kg_phase3_EUR.{bed,bim,fam}`"
        "（2026-09-09，503 EUR，8,550,209 常染色体双等位 SNP；rs1800562 在 6:26093141）。未使用 GRCh38 副本。"
    )
    lines.append("")
    lines.append("详细逐性状计数见 `INTERVAL_99_DUAL_OUTPUT_MANIFEST.tsv` 与 `phase2b_99_dual_output/qc/`。")
    lines.append("")
    return "\n".join(lines)

def _render_storage_audit(traits, st) -> str:
    raw_total = 0
    out_total = 0
    lines = []
    lines.append("# INTERVAL Phenome：99 性状存储审计")
    lines.append("")
    lines.append(f"- 生成时间：{now()}")
    lines.append("- 原则：本轮不删除任何原始 GWAS，也不删除原 8 项测试文件。删除与否留待后续由用户决定。")
    lines.append("")
    lines.append("## 原始文件（全部保留）")
    lines.append("")
    lines.append("| trait_id | trait | kind | file | bytes | sha256 |")
    lines.append("| --- | --- | --- | --- | ---: | --- |")
    for t in traits:
        rec = st.get("traits", {}).get(t["id"], {})
        qc = rec.get("qc") or {}
        b = qc.get("on_disk_bytes") or (t["src"].stat().st_size if t["src"].exists() else 0)
        raw_total += int(b or 0)
        sha = qc.get("sha256") or ""
        lines.append(f"| {t['id']} | {t['name']} | {t['kind']} | {t['file']} | {b} | {sha} |")
    lines.append("")
    lines.append("## 本轮产出（新目录，不覆盖 Step 2 历史结果）")
    lines.append("")
    lines.append(f"- 根目录：`{OUT}`")

    def dir_size(p: Path) -> int:
        if not p.exists():
            return 0
        return sum(x.stat().st_size for x in p.rglob("*") if x.is_file())

    for label, p in [
        ("HM3 slim (gz)", HM3_SLIM),
        ("HM3 munged", HM3_MUNGED),
        ("FULL_COMMON_QC", FULL_DIR),
        ("logs / h2 / qc / sensitivity", None),
    ]:
        if p is None:
            sz = (
                dir_size(LOGS) + dir_size(H2_LOGS) + dir_size(QC_DIR)
                + dir_size(SENS_DIR) + dir_size(STATUS_DIR) + dir_size(LOCK_DIR)
            )
        else:
            sz = dir_size(p)
        out_total += sz
        lines.append(f"- {label}：{sz} bytes（{gib(sz)} GiB）")
    free = disk_free_bytes(ROOT)
    lines.append("")
    lines.append("## 体积合计与磁盘")
    lines.append("")
    lines.append(f"- 原始 99 项合计：{raw_total} bytes（{gib(raw_total)} GiB）")
    lines.append(f"- 本轮产出合计（上列）：{out_total} bytes（{gib(out_total)} GiB）")
    lines.append(f"- 当前 Workspace 剩余：{free} bytes（{gib(free)} GiB）")
    lines.append("- 确认：未删除 `gwas_step2` 下任何原始 gzip，也未改写 `ldsc_step2` 历史 munge / h² 日志。")
    if st.get("disk"):
        lines.append("")
        lines.append("## 生成前空间预估")
        lines.append("")
        lines.append("```json")
        lines.append(json.dumps(st["disk"], indent=2, ensure_ascii=False, default=str))
        lines.append("```")
    lines.append("")
    return "\n".join(lines)


def project_disk(lock_traits, st) -> dict:
    astle_full, sysmex_full = [], []
    astle_hm3, sysmex_hm3 = [], []
    astle_munged, sysmex_munged = [], []
    for t in lock_traits:
        rec = st["traits"].get(t["id"], {})
        qc = rec.get("qc") or {}
        m = rec.get("munge") or {}
        bucket_full = astle_full if t["kind"] == "astle" else sysmex_full
        bucket_hm3 = astle_hm3 if t["kind"] == "astle" else sysmex_hm3
        bucket_munged = astle_munged if t["kind"] == "astle" else sysmex_munged
        bucket_full.append(int(qc.get("full_bytes") or 0))
        bucket_hm3.append(int(qc.get("hm3_slim_bytes") or 0))
        bucket_munged.append(int(m.get("munged_bytes") or 0))

    def mean(xs):
        return (sum(xs) / len(xs)) if xs else 0.0

    n_astle, n_sys = 36, 63
    proj = mean(astle_full) * n_astle + mean(sysmex_full) * n_sys
    proj += mean(astle_hm3) * n_astle + mean(sysmex_hm3) * n_sys
    proj += mean(astle_munged) * n_astle + mean(sysmex_munged) * n_sys
    proj += 5 * 1024 ** 3
    free = disk_free_bytes(ROOT)
    written = 0
    for t in lock_traits:
        rec = st["traits"].get(t["id"], {})
        qc = rec.get("qc") or {}
        m = rec.get("munge") or {}
        written += int(qc.get("full_bytes") or 0) + int(qc.get("hm3_slim_bytes") or 0) + int(m.get("munged_bytes") or 0)
    remaining_cost = max(proj - written, 0)
    headroom = free - remaining_cost
    return {
        "measured_at": now(),
        "free_now_bytes": free,
        "free_now_GiB": gib(free),
        "proj_all99_output_bytes": int(proj),
        "proj_all99_output_GiB": gib(proj),
        "already_written_lock8_bytes": written,
        "remaining_cost_bytes": int(remaining_cost),
        "remaining_cost_GiB": gib(remaining_cost),
        "projected_free_after_GiB": gib(headroom),
        "safe_headroom_GiB": SAFE_HEADROOM_GIB,
        "proceed": headroom / (1024 ** 3) >= SAFE_HEADROOM_GIB,
        "lock8_full_bytes_astle": astle_full,
        "lock8_full_bytes_sysmex": sysmex_full,
    }


def env_for_ldsc() -> dict:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(TOOLS)
    env["PYTHONUNBUFFERED"] = "1"
    return env


def verify_prereqs(traits: list) -> None:
    missing = [t["file"] for t in traits if not t["src"].exists()]
    if missing:
        raise RuntimeError(f"Missing raw files: {missing}")
    mismatch = []
    for t in traits:
        got = t["src"].stat().st_size
        if t["expected_bytes"] is not None and got != t["expected_bytes"]:
            mismatch.append((t["file"], t["expected_bytes"], got))
    if mismatch:
        raise RuntimeError(f"Size mismatches: {mismatch}")
    if not WORKER_PY.exists():
        raise RuntimeError(f"Worker python missing: {WORKER_PY}")
    if not KG_BIM.exists() or not HM3_PATH.exists():
        raise RuntimeError("1KG bim or w_hm3.snplist missing")
    n_fam = sum(1 for _ in KG_FAM.open())
    if n_fam != 503:
        raise RuntimeError(f"1KG fam has {n_fam} rows, expected 503")
    log(f"Prereqs OK: 99 raw files size-matched; worker={WORKER_PY}; 1KG fam=503")

def run_one(trait, hm3, kg_by_pos, env, st, do_lock_compare: bool) -> str:
    tid = trait["id"]
    rec = st["traits"].setdefault(tid, {"trait_name": trait["name"], "status": "pending"})
    if rec.get("status") == "complete" and rec.get("gates", {}).get("all_pass"):
        log(f"SKIP complete {trait['name']}")
        return "skipped_complete"
    try:
        gc.collect()
        rec["status"] = "running"
        rec["started"] = rec.get("started") or now()
        save_status(st)

        if not rec.get("qc"):
            rec["qc"] = process_trait(trait, hm3, kg_by_pos, rec)
            save_status(st)
        if not rec.get("reextract"):
            rec["reextract"] = reextract_hm3_from_full(trait, hm3, rec["qc"])
            save_status(st)
        if rec["reextract"].get("missing_from_full", 1) != 0 and do_lock_compare:
            rec["status"] = "fail_gate5"
            rec["gates"] = gate_summary(
                trait, rec["qc"], rec["reextract"], rec.get("munge") or {}, rec.get("h2") or {}
            )
            save_status(st)
            return "fail_gate5"

        if not rec.get("munge") or not (rec.get("munge") or {}).get("munged_path"):
            rec["munge"] = munge_trait(trait, env)
            save_status(st)
        if not rec.get("h2") or rec.get("h2", {}).get("h2") is None:
            rec["h2"] = h2_trait(trait, env, rec["munge"])
            save_status(st)
        def _max_chi2_sources(rec):
            vals = []
            for src in (
                (rec.get("h2") or {}).get("max_chi2"),
                (rec.get("munge") or {}).get("munge_max_chi2"),
                (rec.get("qc") or {}).get("max_chi2_seen_hm3"),
            ):
                try:
                    if src is not None and str(src) != "":
                        vals.append(float(src))
                except (TypeError, ValueError):
                    pass
            return max(vals) if vals else 0.0

        # Official h2 logs from this LDSC port sometimes omit a Max Chi^2 line;
        # also trigger from munge / extract chi2 so traits like NE-SSC still get caps.
        if not rec.get("sensitivity") and _max_chi2_sources(rec) >= EXTREME_CHI2_FOR_SENS:
            rec["sensitivity"] = run_sensitivity(trait, env, rec["munge"], rec["h2"])
            rec["sensitivity"]["trigger_max_chi2"] = _max_chi2_sources(rec)
            save_status(st)

        lock_cmp = None
        if do_lock_compare:
            rec["lock_compare"] = compare_to_step2(trait, rec["qc"], rec["munge"], rec["h2"])
            lock_cmp = rec["lock_compare"]
            save_status(st)

        rec["gates"] = gate_summary(
            trait, rec["qc"], rec["reextract"], rec["munge"], rec["h2"], lock_cmp
        )
        rec["ended"] = now()
        if rec["gates"]["all_pass"]:
            rec["status"] = "complete"
        else:
            rec["status"] = "fail_gates:" + ",".join(rec["gates"]["failed"])
        save_status(st)
        gc.collect()
        return rec["status"]
    except Exception as e:
        rec["status"] = "fail_exception"
        rec["error"] = f"{type(e).__name__}: {e}"
        rec["traceback"] = traceback.format_exc()
        rec["ended"] = now()
        save_status(st)
        log(f"EXCEPTION {trait['name']}: {e}\n{rec['traceback']}")
        gc.collect()
        return rec["status"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resume", action="store_true", default=True)
    parser.add_argument("--lock8-only", action="store_true")
    parser.add_argument(
        "--skip-lock-stop",
        action="store_true",
        help="Do not halt after a lock-8 failure (not recommended).",
    )
    parser.add_argument("--only")
    args = parser.parse_args()

    for d in (
        OUT, SCRIPTS, HM3_SLIM, HM3_MUNGED, FULL_DIR, LOGS, H2_LOGS,
        SENS_DIR, QC_DIR, STATUS_DIR, LOCK_DIR, REPORTS_DIR,
    ):
        d.mkdir(parents=True, exist_ok=True)

    prevent_sleep()
    PID_PATH.write_text(str(os.getpid()), encoding="utf-8")
    st = load_status() if args.resume else {
        "started": now(), "updated": now(), "phase": "init",
        "pid": os.getpid(), "traits": {}, "lock8": {}, "disk": {}, "fatal": [], "notes": [],
    }
    if not st.get("started"):
        st["started"] = now()
    log("=" * 72)
    log(f"Phase 2B start pid={os.getpid()} argv={sys.argv}")
    log(f"Available workspace storage {gib(disk_free_bytes(ROOT))} GiB")

    traits = load_traits()
    _write_tsv(OUT / "traits_99.tsv", [
        {k: t[k] for k in (
            "id", "name", "kind", "file", "manifest_file", "N", "N_source",
            "expected_bytes", "is_lock8",
        )} | {"src": str(t["src"])} for t in traits
    ])
    verify_prereqs(traits)
    if args.only:
        traits = [t for t in traits if t["id"] == args.only or t["name"] == args.only]
        if not traits:
            raise SystemExit(f"--only {args.only} not found")

    log("Loading HM3 list...")
    hm3 = load_hm3()
    log(f"HM3 SNPs: {len(hm3):,}")
    log("Loading 1000G Phase 3 EUR GRCh37 bim (this may take ~30s)...")
    kg_by_pos, kg_rs, kg_n = load_1kg()
    log(f"1KG EUR: {kg_n:,} SNPs, {len(kg_by_pos):,} positions, {len(kg_rs):,} rsIDs")
    if kg_n != 8550209:
        raise RuntimeError(f"1KG bim has {kg_n} SNPs, expected 8,550,209 — refusing to continue")
    env = env_for_ldsc()

    lock_traits = [t for t in traits if t["is_lock8"]]
    rest_traits = [t for t in traits if not t["is_lock8"]]

    st["phase"] = "lock8"
    save_status(st)
    systematic = False
    lock_notes = []
    lock_per = {}
    for t in lock_traits:
        status = run_one(t, hm3, kg_by_pos, env, st, do_lock_compare=True)
        rec = st["traits"][t["id"]]
        cmp_ = rec.get("lock_compare") or {}
        rex = rec.get("reextract") or {}
        lock_per[t["id"]] = {
            "status": status,
            "ok": cmp_.get("ok"),
            "notes": cmp_.get("notes"),
            "missing_from_full": rex.get("missing_from_full"),
            "extra_in_reextract": rex.get("extra_in_reextract"),
            "gates": rec.get("gates"),
        }
        if status == "fail_exception":
            systematic = True
            lock_notes.append(f"exception on {t['name']}")
        if cmp_.get("compared") and not cmp_.get("ok"):
            systematic = True
            lock_notes.append(f"Step2 consistency failed for {t['name']}: {cmp_.get('notes')}")
        if rex.get("missing_from_full"):
            systematic = True
            lock_notes.append(
                f"HM3 not fully re-extractable from FULL for {t['name']}: "
                f"missing={rex.get('missing_from_full')}"
            )

    disk = project_disk(lock_traits, st) if lock_traits else {}
    st["disk"] = disk
    verdict = "PASS" if (
        not systematic
        and lock_traits
        and all((st["traits"].get(t["id"], {}).get("status") == "complete") for t in lock_traits)
    ) else "FAIL"
    if disk and not disk.get("proceed"):
        verdict = "FAIL_DISK"
        lock_notes.append(
            f"Projected remaining free {disk.get('projected_free_after_GiB')} GiB "
            f"< safe headroom {SAFE_HEADROOM_GIB} GiB"
        )
        systematic = True
    st["lock8"] = {
        "verdict": verdict,
        "finished": now(),
        "notes": lock_notes,
        "per_trait": lock_per,
        "disk": disk,
    }
    save_status(st)
    (LOCK_DIR / "LOCK8_REPORT.json").write_text(
        json.dumps(st["lock8"], indent=2, ensure_ascii=False, default=str), encoding="utf-8"
    )
    log(f"LOCK8 verdict={verdict} notes={lock_notes} disk={disk}")

    if verdict != "PASS" and not args.skip_lock_stop:
        st["phase"] = "stopped_after_lock8"
        st["fatal"].append({"when": now(), "reason": f"lock8 {verdict}", "notes": lock_notes})
        save_status(st)
        try:
            write_deliverables(load_traits(), st)
        except Exception as e:
            log(f"Partial deliverable write failed: {e}")
        log("Stopped after lock-8 (systematic issue or insufficient disk). Raw files untouched.")
        allow_sleep()
        return 2

    if args.lock8_only:
        try:
            write_deliverables(load_traits() if not args.only else traits, st)
        except Exception as e:
            log(f"Deliverable write failed: {e}")
        allow_sleep()
        return 0

    st["phase"] = "all99"
    save_status(st)
    n_sys_fail = 0
    for t in rest_traits:
        prevent_sleep()
        status = run_one(t, hm3, kg_by_pos, env, st, do_lock_compare=False)
        if status == "fail_exception":
            n_sys_fail += 1
            if n_sys_fail >= 3:
                st["phase"] = "stopped_systematic"
                st["fatal"].append({
                    "when": now(),
                    "reason": ">=3 exceptions on non-lock traits",
                    "last": t["name"],
                })
                save_status(st)
                log("Stopped: 3+ exceptions on remaining traits (possible systematic error).")
                break

    st["phase"] = "writing_deliverables" if st["phase"] != "stopped_systematic" else st["phase"]
    save_status(st)
    try:
        paths = write_deliverables(load_traits(), st)
        st["deliverables"] = [str(p) for p in paths]
    except Exception as e:
        log(f"Deliverable write failed: {e}\n{traceback.format_exc()}")
        st["fatal"].append({"when": now(), "reason": f"deliverable write: {e}"})
    if st["phase"] != "stopped_systematic":
        st["phase"] = "done"
    save_status(st)
    log(f"Phase 2B finished phase={st['phase']}")
    allow_sleep()
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    finally:
        allow_sleep()
