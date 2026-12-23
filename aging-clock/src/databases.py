"""Public biology databases this project can read.

Every source here is open and needs no key. Each function returns plain Python or a
DataFrame, caches nothing, and raises on a bad response instead of returning a guess.

  python3 src/databases.py CDKN2A        # what every source says about one gene
"""
import json
import sys
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

TIMEOUT = 30
AGENT = "aging-clock (public-data analysis; contact via GitHub)"


def _request(url, data=None, headers=None):
    body = json.dumps(data).encode() if data is not None else None
    head = {"user-agent": AGENT, "accept": "application/json"}
    if body:
        head["content-type"] = "application/json"
    head.update(headers or {})
    req = urllib.request.Request(url, data=body, headers=head)
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
            text = r.read().decode()
    except urllib.error.HTTPError as e:
        raise RuntimeError(f"{url} answered {e.code}") from e
    return json.loads(text) if text.lstrip()[:1] in "[{" else text


# ---------------------------------------------------------------- gene identity

def gene_info(symbol):
    """MyGene.info: Entrez and Ensembl IDs, full name, aliases. https://mygene.info"""
    q = urllib.parse.urlencode({"q": f"symbol:{symbol}", "species": "human",
                                "fields": "symbol,name,entrezgene,ensembl.gene,alias,summary"})
    hits = _request(f"https://mygene.info/v3/query?{q}").get("hits", [])
    return hits[0] if hits else None


def ensembl_gene(symbol):
    """Ensembl REST: position, strand, biotype, stable ID. https://rest.ensembl.org"""
    return _request(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{symbol}")


# ---------------------------------------------------------------- what a gene does

def pathways(genes, sources=("GO:BP", "REAC", "KEGG"), top=15):
    """g:Profiler: which pathways a gene list is enriched for. https://biit.cs.ut.ee/gprofiler"""
    out = _request("https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
                   {"organism": "hsapiens", "query": list(genes), "sources": list(sources),
                    "user_threshold": 0.05, "significance_threshold_method": "g_SCS", "no_evidences": True})
    rows = [{"source": r["source"], "term": r["native"], "name": r["name"],
             "p": r["p_value"], "genes_in_term": r["term_size"], "overlap": r["intersection_size"]}
            for r in out.get("result", [])]
    return pd.DataFrame(rows).head(top)


def interactions(genes, min_score=0.7):
    """STRING: known and predicted protein interactions. https://string-db.org"""
    q = urllib.parse.urlencode({"identifiers": "\r".join(genes), "species": 9606,
                                "required_score": int(min_score * 1000), "caller_identity": "aging-clock"})
    rows = _request(f"https://string-db.org/api/json/network?{q}")
    return pd.DataFrame([{"a": r["preferredName_A"], "b": r["preferredName_B"], "score": r["score"]} for r in rows])


def tissue_expression(symbol):
    """Human Protein Atlas: normal-tissue RNA levels. https://www.proteinatlas.org"""
    q = urllib.parse.urlencode({"search": symbol, "format": "json", "columns": "g,gs,rnatsm,rnatd", "compress": "no"})
    rows = _request(f"https://www.proteinatlas.org/api/search_download.php?{q}")
    return next((r for r in rows if r.get("Gene") == symbol), None)


# ---------------------------------------------------------------- is it a drug target

def target(symbol=None, ensembl_id=None):
    """Open Targets: disease links, how druggable it looks, drugs already against it.

    https://platform.opentargets.org (GraphQL). Pass a symbol and the Ensembl ID is looked up.
    """
    if not ensembl_id:
        ensembl_id = ensembl_gene(symbol)["id"]
    query = """query ($id: String!) {
      target(ensemblId: $id) {
        approvedSymbol approvedName biotype
        tractability { modality value label }
        associatedDiseases(page: {index: 0, size: 10}) { count rows { score disease { name } } }
      }
    }"""
    out = _request("https://api.platform.opentargets.org/api/v4/graphql", {"query": query, "variables": {"id": ensembl_id}})
    if "errors" in out:
        raise RuntimeError(out["errors"][0]["message"])
    t = out["data"]["target"]
    if not t:
        return None
    return {
        "symbol": t["approvedSymbol"], "name": t["approvedName"], "biotype": t["biotype"],
        "tractable_as": sorted({x["modality"] for x in t["tractability"] if x["value"]}),
        "diseases": [(r["disease"]["name"], round(r["score"], 3)) for r in t["associatedDiseases"]["rows"]],
        "disease_count": t["associatedDiseases"]["count"],
    }


def trials(condition, intervention=None, size=20):
    """ClinicalTrials.gov: studies for a condition, to see what is already being tried."""
    q = {"query.cond": condition, "pageSize": size, "fields": "NCTId,BriefTitle,OverallStatus,Phase"}
    if intervention:
        q["query.intr"] = intervention
    out = _request("https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(q))
    rows = []
    for st in out.get("studies", []):
        idm = st["protocolSection"]["identificationModule"]
        status = st["protocolSection"].get("statusModule", {})
        rows.append({"nct_id": idm["nctId"], "title": idm["briefTitle"], "status": status.get("overallStatus")})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- more data to analyze

def geo_datasets(term, size=20):
    """NCBI GEO: public expression datasets matching a search. Use with 'aging', a tissue, a disease."""
    q = urllib.parse.urlencode({"db": "gds", "term": f"{term} AND human[orgn]", "retmax": size, "retmode": "json"})
    ids = _request(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{q}")["esearchresult"]["idlist"]
    if not ids:
        return pd.DataFrame()
    s = _request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
                 + urllib.parse.urlencode({"db": "gds", "id": ",".join(ids), "retmode": "json"}))["result"]
    return pd.DataFrame([{"accession": s[i]["accession"], "title": s[i]["title"],
                          "samples": s[i].get("n_samples"), "type": s[i].get("gdstype")} for i in ids])


def single_cell_collections(query=None, size=20):
    """CZI CELLxGENE: public single-cell collections, the way in for a senescence atlas."""
    rows = _request("https://api.cellxgene.cziscience.com/curation/v1/collections?visibility=PUBLIC")
    if query:
        rows = [c for c in rows if query.lower() in (c.get("name") or "").lower()]
    return pd.DataFrame([{"name": c["name"], "id": c["collection_id"],
                          "doi": c.get("doi"), "url": c.get("collection_url")} for c in rows[:size]])


SOURCES = {
    "GTEx v10": "bulk RNA-seq in 50+ human tissues with donor age bracket, sex and death circumstances (src/gtex.py)",
    "MyGene.info": "gene identifiers and names",
    "Ensembl REST": "gene position, biotype, stable IDs",
    "g:Profiler": "pathway enrichment for a gene list",
    "STRING": "protein interaction networks",
    "Human Protein Atlas": "RNA and protein levels across normal tissues",
    "Open Targets": "disease associations, druggability, known drugs",
    "ClinicalTrials.gov": "trials already running for a condition or drug",
    "NCBI GEO": "public expression datasets to reuse",
    "CZI CELLxGENE": "public single-cell datasets",
}


if __name__ == "__main__":
    symbol = sys.argv[1] if len(sys.argv) > 1 else "CDKN2A"
    print(f"== {symbol}")
    print(gene_info(symbol)["name"])
    print(target(symbol))
    print(interactions([symbol, "TP53"]).to_string(index=False))
    print(pathways([symbol, "TP53", "CDKN1A", "LMNB1", "GLB1"], top=5).to_string(index=False))
