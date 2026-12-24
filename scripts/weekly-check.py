"""Weekly health check for this repo. No LLM, no API keys, no cost.

Checks the things that rot by themselves:
  - every public database the code calls still answers, and in the shape expected
  - every link in the markdown still resolves
  - the offline test suite passes

Writes a short markdown report to weekly-report.md and exits 1 if anything failed,
so the workflow can open an issue with the report in it.
"""
import re
import subprocess
import time
import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AGENT = {"user-agent": "aging-clock weekly check (github.com/daniel-lu-bio/Bioinformatics)"}
lines, failed = [], False


def say(mark, text):
    lines.append(f"- {mark} {text}")


def link_ok(url):
    try:
        req = urllib.request.Request(url, headers=AGENT, method="HEAD")
        with urllib.request.urlopen(req, timeout=25) as r:
            return r.status < 400
    except urllib.error.HTTPError as e:
        if e.code in (403, 405):                  # many sites refuse HEAD but are alive
            return True
        return False
    except Exception:
        return False


lines.append("## Databases")
sys.path.insert(0, str(ROOT / "aging-clock" / "src"))
try:
    import databases as db
    checks = [
        ("MyGene.info", lambda: db.gene_info("APOE")["symbol"] == "APOE"),
        ("Ensembl", lambda: db.ensembl_gene("APOE")["id"].startswith("ENSG")),
        ("Open Targets", lambda: db.target("APOE")["disease_count"] > 0),
        ("GWAS Catalog", lambda: not db.gwas_associations("APOE", size=3).empty),
        ("ClinVar", lambda: db.clinvar_variants("APOE", size=3)[1] > 0),
        ("Monarch", lambda: not db.monarch_associations("APOE", size=3).empty),
        ("HPO", lambda: not db.phenotypes("APOE").empty),
        ("DGIdb", lambda: not db.drugs_for_gene("EGFR").empty),
        ("ChEMBL", lambda: db.chembl_target("EGFR")[0]["uniprot"] == "P00533"),
        ("NIH supplement labels", lambda: not db.supplements("nicotinamide riboside", size=3)[0].empty),
        ("openFDA", lambda: not db.adverse_events("metformin", size=3).empty),
        ("Open Genes", lambda: db.aging_evidence("APOE") is not None),
        ("Reactome", lambda: not db.reactome_pathways("APOE", size=3).empty),
        ("IntAct", lambda: not db.physical_interactions("APOE", size=2).empty),
        ("STRING", lambda: not db.interactions(["APOE", "APP"]).empty),
        ("g:Profiler", lambda: not db.pathways(["APOE", "APP", "TP53"], top=3).empty),
        ("ClinicalTrials.gov", lambda: not db.trials("Alzheimer disease", size=3).empty),
        ("GEO", lambda: not db.geo_datasets("aging muscle", size=3).empty),
        ("CELLxGENE", lambda: not db.single_cell_collections(size=3).empty),
        ("Human Protein Atlas", lambda: db.tissue_expression("APOE") is not None),
    ]
    for name, check in checks:
        problem = None
        for attempt in (1, 2):              # public APIs rate-limit; one retry, then believe it
            try:
                if check():
                    problem = None
                    break
                problem = "answered, but not in the shape the code expects"
            except Exception as e:
                problem = str(e)
            time.sleep(8 * attempt)
        say("ok" if problem is None else "DOWN", name if problem is None else f"{name}: {problem}")
        if problem is not None:
            failed = True
        time.sleep(1)                        # NCBI allows 3 calls a second without a key
except Exception as e:
    say("DOWN", f"could not import the connector module: {e}")
    failed = True

lines.append("\n## Links")
urls = set()
for md in ROOT.rglob("*.md"):
    urls |= set(re.findall(r"\]\((https?://[^)\s]+)\)", md.read_text()))
dead = sorted(u for u in urls if not link_ok(u))
say("ok", f"{len(urls) - len(dead)} of {len(urls)} links resolve")
for u in dead:
    say("DEAD", u)
    failed = True

lines.append("\n## Tests")
test = subprocess.run([sys.executable, "-m", "unittest", "discover", "tests"],
                      cwd=ROOT / "aging-clock", capture_output=True, text=True)
say("ok" if test.returncode == 0 else "FAILED", "offline test suite")
if test.returncode != 0:
    failed = True
    lines.append("```\n" + test.stderr[-1500:] + "\n```")

report = "# Weekly check\n\n" + "\n".join(lines) + "\n"
(ROOT / "weekly-report.md").write_text(report)
print(report)
sys.exit(1 if failed else 0)
