"""From an age-related gene to what has already been tried in people.

A gene that changes with age is a correlation. This asks the next three questions,
in the order that decides whether a gene is worth anyone's time:

  1. Does human genetics tie it to a disease?   (Open Targets, GWAS Catalog)
  2. Is there anything that acts on it?          (ChEMBL mechanisms, DGIdb)
  3. Has that been tried in people?              (ClinicalTrials.gov)

A gene that clears all three is not a discovery. It means someone else got there first,
which is the cheapest possible way to find out. A gene that changes strongly with age,
has genetic disease evidence, and has nothing pointing at it is the interesting column.

  python3 evidence.py                      # the shared age genes, top 40 by change
  python3 evidence.py --genes 20 --out results/evidence.csv
  python3 evidence.py --symbols APOE TLN2

Writes results/evidence.csv and prints a short read of it.
"""
import argparse
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import databases as db  # noqa: E402

ROOT = Path(__file__).resolve().parent


def shared_genes(n):
    """The genes that move with age in more than one tissue, biggest change first."""
    frame = pd.read_csv(ROOT / "results" / "age-genes-shared.csv")
    frame = frame.rename(columns={"Description": "gene"})
    frame = frame[frame["same_direction"]]
    frame["size"] = frame["mean_change_per_decade_pct"].abs()
    frame = frame.sort_values(["tissues", "size"], ascending=False)
    # Named genes only: an antisense or clone ID has no drug or trial to find.
    real = frame[~frame["gene"].str.contains(r"-AS\d|^LINC|^AC\d|^AL\d|\.\d+$", regex=True, na=False)]
    return real.head(n)[["gene", "tissues", "mean_change_per_decade_pct"]]


def look_up(symbol, patient=0.4):
    """Everything the public databases say about one gene, in one row."""
    row = {"gene": symbol, "disease_evidence": None, "top_disease": None, "gwas_traits": 0,
           "tractable_as": None, "drugs": 0, "example_drug": None, "max_phase": None,
           "trials": 0, "aging_evidence": None, "note": ""}
    try:
        target = db.target(symbol)
        if target:
            row["disease_evidence"] = target["disease_count"]
            row["top_disease"] = target["diseases"][0][0] if target["diseases"] else None
            row["tractable_as"] = ", ".join(target["tractable_as"]) or None
    except Exception as e:                                    # a dead API is not a result
        row["note"] += f"open-targets: {e}; "
    time.sleep(patient)

    try:
        gwas = db.gwas_associations(symbol, size=50)
        row["gwas_traits"] = 0 if gwas.empty else gwas["trait"].nunique()
    except Exception as e:
        row["note"] += f"gwas: {e}; "
    time.sleep(patient)

    try:
        record, mechanisms = db.chembl_target(symbol)
        if record is not None and not mechanisms.empty:
            row["drugs"] = len(mechanisms)
            row["example_drug"] = mechanisms.iloc[0]["mechanism"]
            row["max_phase"] = mechanisms["phase"].max()
    except Exception as e:
        row["note"] += f"chembl: {e}; "
    time.sleep(patient)

    if not row["drugs"]:
        try:
            drugs = db.drugs_for_gene(symbol)
            row["drugs"] = len(drugs)
            if len(drugs):
                row["example_drug"] = drugs.iloc[0]["drug"]
        except Exception as e:
            row["note"] += f"dgidb: {e}; "
        time.sleep(patient)

    if row["top_disease"]:
        try:
            row["trials"] = len(db.trials(row["top_disease"], size=50))
        except Exception as e:
            row["note"] += f"trials: {e}; "
        time.sleep(patient)

    try:
        aging = db.aging_evidence(symbol)
        if aging:
            row["aging_evidence"] = ", ".join(aging.get("aging_mechanisms") or []) or "listed"
    except Exception as e:
        row["note"] += f"open-genes: {e}; "
    return row


def verdict(row):
    """Which of the three questions this gene answers yes to."""
    genetics = bool(row["gwas_traits"]) or (row["disease_evidence"] or 0) > 100
    reachable = bool(row["drugs"]) or bool(row["tractable_as"])
    tried = bool(row["trials"])
    if genetics and reachable and tried:
        return "someone got there first"
    if genetics and reachable:
        return "reachable, not yet tried here"
    if genetics:
        return "genetics only, nothing to act with"
    if reachable:
        return "something acts on it, no genetic case"
    return "age change only"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", type=int, default=40, help="how many shared age genes to check")
    ap.add_argument("--symbols", nargs="*", help="check these genes instead")
    ap.add_argument("--out", default="results/evidence.csv")
    args = ap.parse_args()

    if args.symbols:
        wanted = pd.DataFrame({"gene": args.symbols, "tissues": None, "mean_change_per_decade_pct": None})
    else:
        wanted = shared_genes(args.genes)

    rows = []
    for i, g in enumerate(wanted.itertuples(), 1):
        print(f"[{i}/{len(wanted)}] {g.gene}", flush=True)
        row = look_up(g.gene)
        row["tissues"] = g.tissues
        row["change_per_decade_pct"] = (round(g.mean_change_per_decade_pct, 1)
                                        if g.mean_change_per_decade_pct == g.mean_change_per_decade_pct else None)
        rows.append(row)

    frame = pd.DataFrame(rows)
    frame["verdict"] = frame.apply(verdict, axis=1)
    cols = ["gene", "tissues", "change_per_decade_pct", "verdict", "disease_evidence", "top_disease",
            "gwas_traits", "tractable_as", "drugs", "example_drug", "max_phase", "trials",
            "aging_evidence", "note"]
    frame = frame[cols]
    out = ROOT / args.out
    out.parent.mkdir(exist_ok=True)
    frame.to_csv(out, index=False)

    print(f"\nwrote {out}")
    print(frame["verdict"].value_counts().to_string())
    interesting = frame[frame["verdict"] == "reachable, not yet tried here"]
    if len(interesting):
        print("\nreachable but not yet tried for its top disease:")
        print(interesting[["gene", "top_disease", "example_drug", "change_per_decade_pct"]].to_string(index=False))
    print("\nEvery line above is a pointer to read, not a finding. None of it is causal.")


if __name__ == "__main__":
    main()
