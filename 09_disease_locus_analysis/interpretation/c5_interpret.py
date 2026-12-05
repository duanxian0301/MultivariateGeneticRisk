from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from c5_extract import read,write,root
import requests
manual=[
 ("rs2736100","POLYCYTVERA","10.1038/ncomms7691","Exact TERT variant in primary MPN report; includes PV comparisons"),
 ("rs558240","Neale VTE","23650146","Regional ABO鈥揤TE evidence in CHARGE; not an exact lead claim"),
 ("rs8176720","Neale VTE","23650146","Regional ABO鈥揤TE evidence in CHARGE; not an exact lead claim"),
 ("rs962993","J10_ASTHMA_EXMORE","23817569","Exact variant in GATA3 allergy context; phenotype differs from strict asthma"),
 ("rs1438673","J10_ASTHMA_EXMORE","23817569","Exact variant in WDR36鈥揅AMK4 allergy context"),
 ("rs2155219","J10_ASTHMA_EXMORE","24388013","Exact published asthma with hay fever signal; linked traits not the same diagnosis"),
 ("rs653178","M13_RHEUMA","21383967","Exact lead in shared celiac and RA analysis"),
 ("rs12568930","K11_IBD_STRICT","23128233","Exact marker in IBD GWAS")]
known={str(r["PMID"]):r for r in read("05_C5_VERIFIED_REFERENCES.tsv") if r.get("bibliography_status")=="PMID resolved"}
known["10.1038/ncomms7691"]={"PMID":"25849990","DOI":"10.1038/ncomms7691",
    "verified_title":"Genetic variation at MECOM, TERT, JAK2 and HBS1L-MYB predisposes to myeloproliferative neoplasms.",
    "bibliography_status":"PubMed and primary journal verified"}
def resolve(row):
    sn,ep,pmid,note=row
    url="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    is_doi=pmid.startswith("10.")
    d=dict(snp=sn,endpoint=ep,PMID="NE" if is_doi else pmid,status=note,query="https://doi.org/"+pmid if is_doi else "https://pubmed.ncbi.nlm.nih.gov/"+pmid+"/")
    if pmid in known:
        hit=known[pmid]
        d.update({k:hit[k] for k in ("PMID","DOI","verified_title","bibliography_status")})
        return d
    j=requests.get(url,params={"query":"DOI:"+pmid if is_doi else "EXT_ID:"+pmid+" AND SRC:MED","format":"json"},timeout=(8,15)).json()["resultList"]["result"]
    if j and ((is_doi and j[0].get("doi","").lower()==pmid.lower()) or str(j[0].get("pmid",""))==pmid):
        p=j[0]
        d.update(PMID=p.get("pmid","NE"),DOI=p.get("doi","NE"),verified_title=p["title"],bibliography_status="PMID resolved")
    return d
with ThreadPoolExecutor(5) as p: c=list(p.map(resolve,manual))
refs=[x for x in read("05_C5_VERIFIED_REFERENCES.tsv") if x["status"].startswith(("Exact Catalog","No disease-term","API result"))]
write("05_C5_VERIFIED_REFERENCES.tsv",refs+c)
biology={
"rs2736100":"TERT telomerase locus with published MPN/PV predisposition. This additional erythroid association recovers known peripheral-blood disease genetics.",
"rs558240":"ABO region. The exact lead association in this audit comes from Neale VTE. ABO is an established VTE region.",
"rs8176720":"ABO region. Blood-group context and separate published ABO VTE evidence. This clump also had shared-axis or published phenotype-factor coverage.",
"rs962993":"GATA3-region allergy and asthma context from the literature, distinct from the local nearest transcript.",
"rs1438673":"WDR36鈥揅AMK4 region. Allergy-associated marker; local phenotype covariation may reflect established allergic biology.",
"rs2155219":"11q13.5 EMSY鈥揕RRC32 region, supporting a known allergy/IBD overlap. One distinct clump appears in two outcomes.",
"rs653178":"ATXN2鈥揝H2B3 region with shared immune evidence and existing phenotype factor coverage. Signals in multiple diseases/axes within this interval are dependent.",
"rs11757155":"BACH2 is the nearest annotated immune regulator. Gene mechanism and matching disease causal variant are unresolved.",
"rs12568930":"Known IBD locus with Catalog evidence at the exact variant. Nearest transcript alone gives limited mechanistic resolution.",
"rs6092765":"ZNF831-region candidate. No detected GWS overlap with either full blood-cell benchmark under frozen LD, but neither disease novelty nor causality is established.",
"rs741175":"CLEC16A-region immune annotation. Historical broad asthma evidence is contextual and may use a different endpoint.",
"rs10755885":"An iron-deficiency-associated marker in FinnGen and a supported original blood trait marker. Local transcript annotation is positional.",
"rs174566":"FADS1/FADS2 interval. Lipid-metabolism genes give a regional hypothesis; this comparison does not identify the relevant effector gene.",
"rs9386796":"Local CCDC162P intronic annotation. Strong existing blood trait and factor overlap in the frozen region precludes a claim of unique coverage."
}
evidence=list(read("AUDIT/C5_EXACT_EFFECT_QC.tsv"))
trial=defaultdict(list)
for r in refs+c:trial[r["snp"],r["endpoint"]].append(r)
qc={(r["frozen_endpoint"]):r for r in read(root/"C4_C5_GENETIC_DISCOVERY_UTILITY/AUDIT/C5_ENDPOINTS.tsv")}
for r in evidence:
    u=trial[r["lead"],r["endpoint"]]
    ix=[x for x in u if x.get("bibliography_status","NE") in ("PMID resolved","PubMed and primary journal verified")]
    exact=[x for x in u if x["status"].startswith("Exact Catalog variant")]
    r.update(catalog_exact_related_trait_records=len(exact),reference_PMIDs=";".join(dict.fromkeys(str(x["PMID"]) for x in ix)) or "NE",
        reference_DOIs=";".join(dict.fromkeys(x["DOI"] for x in ix if x.get("DOI","NE")!="NE")) or "NE",
        catalog_query_status="; ".join(dict.fromkeys(x["status"] for x in u)),
        clinical_biology=biology.get(r["lead"],f'Positional annotation near {r["nearest_gene"]}; no verified disease mechanism or causal gene assignment.'),
        disease_release_cases=qc.get(r["endpoint"],{}).get("cases","NE"),disease_release_controls=qc.get(r["endpoint"],{}).get("controls","NE"))
write("04_C5_DISEASE_LOCUS_INTERPRETATION.tsv",sorted(evidence,key=lambda r:(float(r["Bonferroni_493x6"]),r["factor"])))
