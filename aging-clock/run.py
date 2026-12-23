"""Run the whole thing: load, train a clock per tissue, test it on the others, find age genes.

  python3 run.py                      # the three default tissues
  python3 run.py --tissues liver      # one, which takes about a minute
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
import clock, gtex, signature  # noqa: E402

TISSUES = {"liver": "Liver", "artery_tibial": "Artery - Tibial", "muscle_skeletal": "Muscle - Skeletal"}
OUT = Path(__file__).resolve().parent / "results"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tissues", nargs="+", default=list(TISSUES), choices=list(TISSUES))
    p.add_argument("--genes", type=int, default=2000, help="most variable genes given to the clock")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--pcs", type=int, default=5, help="expression components used as covariates (0 to switch off)")
    a = p.parse_args(argv)
    OUT.mkdir(exist_ok=True)

    data, clocks, genes, raw_counts = {}, {}, {}, {}
    for t in a.tissues:
        print(f"loading {t}", flush=True)
        data[t] = gtex.load(t, TISSUES[t])
        expr, s = data[t]
        print(f"  {expr.shape[0]:,} genes x {len(s)} samples, ages {s['age'].min():.0f}-{s['age'].max():.0f}", flush=True)
        clocks[t] = clock.fit(expr, s, n_genes=a.genes, seed=a.seed)
        c = clocks[t]
        print(f"  clock: MAE {c['mae']:.1f} years vs {c['baseline_mae']:.1f} for guessing the mean, r={c['r']:.2f}", flush=True)
        raw = signature.age_genes(expr, s, n_pcs=0)
        genes[t] = signature.age_genes(expr, s, n_pcs=a.pcs) if a.pcs else raw
        print(f"  age-associated genes at FDR 5%: {(genes[t]['fdr'] < 0.05).sum():,}"
              f" (without expression components: {(raw['fdr'] < 0.05).sum():,})", flush=True)
        raw_counts[t] = int((raw["fdr"] < 0.05).sum())
        genes[t].to_csv(OUT / f"age-genes-{t}.csv")
        c["weights"].head(50).to_csv(OUT / f"clock-weights-{t}.csv", header=["weight"])

    across = {t: {u: clock.apply_to(clocks[t], *data[u]) for u in a.tissues if u != t} for t in a.tissues}
    sig = signature.shared(genes)
    sig.to_csv(OUT / "age-genes-shared.csv")

    summary = {
        "tissues": {t: {"samples": len(data[t][1]), "donors": int(data[t][1]["donor"].nunique()),
                        "genes_tested": int(data[t][0].shape[0]), "clock_mae": clocks[t]["mae"],
                        "baseline_mae": clocks[t]["baseline_mae"], "r": clocks[t]["r"],
                        "alpha": clocks[t]["alpha"], "n_train": clocks[t]["n_train"], "n_test": clocks[t]["n_test"],
                        "age_genes_fdr05": int((genes[t]["fdr"] < 0.05).sum()),
                        "age_genes_fdr05_no_pcs": raw_counts[t]} for t in a.tissues},
        "across_tissues": {t: {u: {"mae": v["mae"], "r": v["r"]} for u, v in d.items()} for t, d in across.items()},
        "shared_age_genes": int(len(sig)),
        "settings": {"genes": a.genes, "seed": a.seed, "pcs": a.pcs},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\n" + json.dumps(summary["across_tissues"], indent=2))
    print(sig.head(15).to_string())
    return summary


if __name__ == "__main__":
    main()
