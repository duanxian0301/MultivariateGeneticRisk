from c5_extract import read,write,res
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import requests
terms={
'J10_ASTHMA_EXMORE':("asthma","allergy","allergic","atopy"),
'Neale VTE':("thromboembol","thrombosis","blood group","von willebrand"),
'K11_IBD_STRICT':("inflammatory bowel","crohn","colitis"),
'POLYCYTVERA':("polycyth","myeloprolif","essential thrombocy","clonal hematopoiesis"),
'M13_RHEUMA':("rheumatoid",),
'D3_ANAEMIA_IRONDEF':("anaemia","anemia","iron deficiency")}
rows=[r for r in read(res/"C5_ASSOCIATION_EVIDENCE.tsv") if r["passes_exact_family"]=="1"]
needs=defaultdict(set)
for r in rows:needs[r["lead"]].add(r["endpoint"])
def assoc(snp):
   u=f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={snp}"
   try:
       rr=requests.get(u,params={"size":100},timeout=(8,15));rr.raise_for_status()
       j=rr.json();a=j.get("_embedded",{}).get("associations",[]);total=j.get("page",{}).get("totalElements",len(a))
       while "next" in j.get("_links",{}) and len(a)<total:
           more=requests.get(j["_links"]["next"]["href"],timeout=(8,15));more.raise_for_status();j=more.json()
           a.extend(j.get("_embedded",{}).get("associations",[]))
       found=[]
       for e in needs[snp]:
           urows=[]
           for d in a:
               trait="; ".join(d.get("reported_trait") or [])+" | "+"; ".join(x.get("efo_trait","") for x in d.get("efo_traits",[]))
               if not any(x in trait.lower() for x in terms[e]): continue
               p=float(d.get("p_value") or 1)
               urows.append(dict(snp=snp,endpoint=e,query=u,accession=d.get("accession_id"),PMID=d.get("pubmed_id"),trait=trait.strip(),P=p,
                   mapped_genes=";".join(d.get("mapped_genes",[])),status="Exact Catalog variant; compare trait definition"))
           found.extend(sorted(urows,key=lambda r:r["P"])[:3] or [dict(snp=snp,endpoint=e,query=u,status=f"No disease-term hit among {len(a)}/{total} retrieved exact catalog associations")])
       return found
   except Exception as er:return [dict(snp=snp,endpoint=e,query=u,status="API result unavailable",error=str(er)) for e in needs[snp]]
with ThreadPoolExecutor(5) as p:
    evidence=[r for xs in p.map(assoc,needs) for r in xs]
write("AUDIT/GWAS_CATALOG_QUERY.tsv",evidence)
def resolve(r):
    if not r.get("PMID"):return r
    try:
       u="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
       jj=requests.get(u,params={"query":"EXT_ID:"+str(r["PMID"])+" AND SRC:MED","format":"json"},timeout=(6,12)).json()
       hit=jj["resultList"]["result"][0]
       assert str(hit["pmid"])==str(r["PMID"])
       r.update(DOI=hit.get("doi","NE"),verified_title=hit["title"],bibliography_status="PMID resolved")
    except Exception:r["bibliography_status"]="PMID metadata unavailable"
    return r
with ThreadPoolExecutor(5) as p:evidence=list(p.map(resolve,evidence))
write("05_C5_VERIFIED_REFERENCES.tsv",evidence)
print(len(evidence))
