"""Public biology databases this project can read.

Every source here is open and needs no key. Each function returns plain Python or a
DataFrame, caches nothing, and raises on a bad response instead of returning a guess.

  python3 src/databases.py CDKN2A        # what every source says about one gene
"""
import json
import re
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
                                "fields": "symbol,name,entrezgene,ensembl.gene,uniprot,alias,summary"})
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


def _labels(value):
    """GWAS Catalog returns a plain string, a list of strings, or a list of {key,label}."""
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    out = []
    for v in value:
        out.append(v.get("label") or v.get("key") if isinstance(v, dict) else str(v))
    return ", ".join(x for x in out if x)


# ---------------------------------------------------------------- gene to disease

def gwas_associations(symbol, size=20):
    """GWAS Catalog (API v2): published genome-wide associations for a gene.

    The primary human evidence that a gene relates to a trait. https://www.ebi.ac.uk/gwas
    """
    q = urllib.parse.urlencode({"size": size})
    out = _request(f"https://www.ebi.ac.uk/gwas/api/v2/genes/{symbol}/associations?{q}")
    rows = []
    for a in out.get("_embedded", {}).get("associations", []):
        rows.append({
            "variant": _labels(a.get("riskAllele")),
            "trait": _labels(a.get("traitName")),
            "p_value": f"{a.get('pValueMantissa', '')}e{a.get('pValueExponent', '')}",
            "effect": a.get("orValue") or a.get("beta"),
            "study": a.get("accessionId"),
        })
    return pd.DataFrame(rows)


def clinvar_variants(symbol, size=10):
    """ClinVar: clinically interpreted variants in a gene, with significance.

    Rare high-effect variants, where GWAS gives common low-effect ones.
    """
    q = urllib.parse.urlencode({"db": "clinvar", "term": f"{symbol}[gene]", "retmax": size, "retmode": "json"})
    res = _request(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{q}")["esearchresult"]
    ids = res["idlist"]
    if not ids:
        return pd.DataFrame(), 0
    s = _request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
                 + urllib.parse.urlencode({"db": "clinvar", "id": ",".join(ids), "retmode": "json"}))["result"]
    rows = []
    for i in ids:
        r = s[i]
        cls = r.get("germline_classification") or r.get("clinical_significance") or {}
        rows.append({"variant": r.get("title"), "type": r.get("obj_type"),
                     "significance": cls.get("description"), "reviewed": cls.get("review_status")})
    return pd.DataFrame(rows), int(res["count"])


def monarch_associations(symbol, category=None, size=20):
    """Monarch Initiative: curated links from a gene to diseases, phenotypes and pathways.

    Curated by people, so narrower and cleaner than a statistical association. Pass a
    category such as "biolink:GeneToPhenotypicFeatureAssociation" to narrow it.
    """
    hit = _request("https://api.monarchinitiative.org/v3/api/search?"
                   + urllib.parse.urlencode({"q": symbol, "category": "biolink:Gene", "limit": 1}))
    items = hit.get("items", [])
    if not items:
        return pd.DataFrame()
    params = {"subject": items[0]["id"], "limit": size}
    if category:
        params["category"] = category
    out = _request("https://api.monarchinitiative.org/v3/api/association?" + urllib.parse.urlencode(params))
    rows = [{"link": a.get("category", "").replace("biolink:", ""),
             "predicate": a.get("predicate", "").replace("biolink:", ""),
             "to": a.get("object_label") or a.get("object"),
             "source": a.get("primary_knowledge_source")}
            for a in out.get("items", [])]
    return pd.DataFrame(rows)


def phenotypes(symbol):
    """Human Phenotype Ontology: the diseases a gene is annotated to. https://hpo.jax.org"""
    info = gene_info(symbol)
    if not info or not info.get("entrezgene"):
        return pd.DataFrame()
    out = _request(f"https://ontology.jax.org/api/network/annotation/NCBIGene:{info['entrezgene']}")
    return pd.DataFrame([{"disease": d.get("name"), "id": d.get("id"), "mondo": d.get("mondoId")}
                         for d in out.get("diseases", [])])


# ---------------------------------------------------------------- gene to treatment

def drugs_for_gene(symbol):
    """DGIdb: drugs reported to act on a gene, with the kind of interaction. https://dgidb.org"""
    query = """query ($names: [String!]) {
      genes(names: $names) { nodes { name interactions {
        drug { name conceptId approved } interactionTypes { type directionality }
      } } }
    }"""
    out = _request("https://dgidb.org/api/graphql", {"query": query, "variables": {"names": [symbol]}})
    nodes = out.get("data", {}).get("genes", {}).get("nodes", [])
    rows = []
    for n in nodes:
        for i in n.get("interactions", []):
            rows.append({"drug": i["drug"]["name"], "approved": i["drug"].get("approved"),
                         "interaction": ", ".join(t["type"] for t in i.get("interactionTypes", []) if t.get("type")),
                         "id": i["drug"].get("conceptId")})
    return pd.DataFrame(rows)


def chembl_target(symbol, limit=20):
    """ChEMBL: the target record for this gene, and any drug mechanisms against it.

    Matched by UniProt accession, not by name search, which returns the wrong protein
    for a gene whose name resembles another (APOE finds Apolipoprotein B-100).
    """
    info = gene_info(symbol) or {}
    acc = (info.get("uniprot") or {}).get("Swiss-Prot")
    if isinstance(acc, list):
        acc = acc[0]
    if not acc:
        return None, pd.DataFrame()
    found = _request("https://www.ebi.ac.uk/chembl/api/data/target?"
                     + urllib.parse.urlencode({"target_components__accession": acc,
                                               "format": "json", "limit": limit})).get("targets", [])
    single = [t for t in found if t.get("target_type") == "SINGLE PROTEIN"] or found
    if not single:
        return None, pd.DataFrame()
    tid = single[0]["target_chembl_id"]
    mech = _request("https://www.ebi.ac.uk/chembl/api/data/mechanism?"
                    + urllib.parse.urlencode({"target_chembl_id": tid, "format": "json", "limit": 20}))
    rows = [{"drug": m.get("molecule_chembl_id"), "action": m.get("action_type"),
             "mechanism": m.get("mechanism_of_action"), "phase": m.get("max_phase")}
            for m in mech.get("mechanisms", [])]
    return {"chembl_id": tid, "uniprot": acc, "name": single[0].get("pref_name"),
            "type": single[0].get("target_type")}, pd.DataFrame(rows)


def supplements(ingredient, size=10):
    """NIH Dietary Supplement Label Database: products containing an ingredient, as labelled.

    Label claims only. It says what is sold and in what dose, never whether it works.
    https://dsld.od.nih.gov
    """
    q = urllib.parse.urlencode({"q": ingredient, "size": size})
    out = _request(f"https://api.ods.od.nih.gov/dsld/v9/search-filter?{q}")
    rows = []
    for h in out.get("hits", []):
        src = h.get("_source", {})
        rows.append({"product": src.get("fullName"), "brand": src.get("brandName"),
                     "form": src.get("physicalState", {}).get("langualCodeDescription")
                     if isinstance(src.get("physicalState"), dict) else None,
                     "status": src.get("offMarket") and "off market" or "on market"})
    return pd.DataFrame(rows), out.get("total", {}).get("value") if isinstance(out.get("total"), dict) else None


def adverse_events(drug, size=10):
    """openFDA FAERS: adverse events reported for a drug. Reports, not proof of cause."""
    q = urllib.parse.urlencode({"search": f'patient.drug.medicinalproduct:"{drug}"',
                                "count": "patient.reaction.reactionmeddrapt.exact", "limit": size})
    out = _request(f"https://api.fda.gov/drug/event.json?{q}")
    return pd.DataFrame([{"reaction": r["term"], "reports": r["count"]} for r in out.get("results", [])])


# ---------------------------------------------------------------- aging in particular

def aging_evidence(symbol):
    """Open Genes: curated evidence that a gene affects aging or lifespan. https://open-genes.com"""
    try:
        g = _request(f"https://open-genes.com/api/gene/{symbol}")
    except RuntimeError:
        return None
    if not isinstance(g, dict) or not g.get("symbol"):
        return None
    return {"symbol": g.get("symbol"), "name": g.get("name"),
            "why_in_the_database": [c.get("name") if isinstance(c, dict) else c
                                    for c in (g.get("commentCause") or {}).values()]
            if isinstance(g.get("commentCause"), dict) else g.get("commentCause"),
            "aging_mechanisms": [m.get("name") for m in (g.get("agingMechanisms") or []) if isinstance(m, dict)],
            "lifespan_experiments": len(g.get("researches", {}).get("increaseLifespan", []))
            if isinstance(g.get("researches"), dict) else None}


def reactome_pathways(symbol, size=10):
    """Reactome: curated pathways a gene appears in. https://reactome.org"""
    q = urllib.parse.urlencode({"query": symbol, "species": "Homo sapiens", "cluster": "true",
                                "types": "Pathway"})
    out = _request(f"https://reactome.org/ContentService/search/query?{q}")
    rows = []
    for group in out.get("results", []):
        for e in group.get("entries", []):
            rows.append({"name": re.sub(r"<[^>]+>", "", e.get("name", "")),
                         "id": e.get("stId"), "species": e.get("species", [""])[0] if e.get("species") else ""})
    return pd.DataFrame(rows).head(size)


def physical_interactions(symbol, size=20):
    """IntAct: experimentally measured molecular interactions. https://www.ebi.ac.uk/intact"""
    q = urllib.parse.urlencode({"page": 0, "pageSize": size})
    out = _request(f"https://www.ebi.ac.uk/intact/ws/interaction/findInteractions/{symbol}?{q}")
    rows = [{"a": c.get("moleculeA"), "b": c.get("moleculeB"), "type": c.get("type"),
             "detection": c.get("detectionMethod"), "score": c.get("intactMiscore")}
            for c in out.get("content", [])]
    return pd.DataFrame(rows)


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
    "GWAS Catalog": "published genome-wide associations, gene to trait",
    "ClinVar": "clinically interpreted variants in a gene",
    "Monarch Initiative": "curated gene to disease and phenotype links",
    "Human Phenotype Ontology": "diseases a gene is annotated to",
    "DGIdb": "drugs reported to act on a gene",
    "ChEMBL": "drug mechanisms and development phase against a target",
    "NIH DSLD": "dietary supplement labels: what is sold, and at what dose",
    "openFDA FAERS": "adverse events reported for a drug",
    "Open Genes": "curated evidence that a gene affects aging or lifespan",
    "Reactome": "curated pathways",
    "IntAct": "measured molecular interactions",
}


if __name__ == "__main__":
    symbol = sys.argv[1] if len(sys.argv) > 1 else "CDKN2A"
    print(f"== {symbol}")
    print(gene_info(symbol)["name"])
    print(target(symbol))
    print(interactions([symbol, "TP53"]).to_string(index=False))
    print(pathways([symbol, "TP53", "CDKN1A", "LMNB1", "GLB1"], top=5).to_string(index=False))

    def show(title, frame, n=5):
        print(f"\n-- {title}")
        print("none" if frame is None or len(frame) == 0 else frame.head(n).to_string(index=False))

    show("GWAS associations", gwas_associations(symbol))
    variants, total = clinvar_variants(symbol)
    show(f"ClinVar ({total} variants)", variants)
    show("phenotypes (HPO)", phenotypes(symbol))
    show("drugs against it (DGIdb)", drugs_for_gene(symbol))
    record, mechanisms = chembl_target(symbol)
    print(f"\n-- ChEMBL target: {record}")
    show("mechanisms", mechanisms)
    print(f"\n-- aging evidence: {aging_evidence(symbol)}")
