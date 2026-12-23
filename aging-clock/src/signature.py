"""Genes whose expression changes with age, with the usual confounders held constant.

One least-squares fit per gene, all genes at once: the design matrix is shared, so the
coefficients come from a single solve. Then Benjamini-Hochberg across genes.
"""
import numpy as np
import pandas as pd
from scipy import stats


def expression_pcs(expr, n=5, max_r_with_age=0.3, age=None):
    """Top principal components of expression, as stand-ins for batch and tissue make-up.

    A component that tracks age is dropped, otherwise it would absorb the effect we are
    looking for. Yang et al. (Scientific Reports, 2015) correct GTEx aging models the same way.
    """
    x = expr.to_numpy(float).T
    x = x - x.mean(axis=0)
    _, _, vt = np.linalg.svd(x, full_matrices=False)
    pcs = pd.DataFrame(x @ vt[:n].T, index=expr.columns, columns=[f"pc{i + 1}" for i in range(n)])
    if age is not None:
        keep = [c for c in pcs if abs(np.corrcoef(pcs[c], age)[0, 1]) < max_r_with_age]
        pcs = pcs[keep]
    return pcs


def design(s, covariates=("female", "SMTSISCH", "SMRIN")):
    """Intercept, age, then each covariate. Hardy score becomes one column per category."""
    cols = {"intercept": np.ones(len(s)), "age": s["age"].to_numpy(float)}
    for c in covariates:
        v = pd.to_numeric(s[c], errors="coerce")
        cols[c] = v.fillna(v.median()).to_numpy(float)
    if "hardy" in s:
        for level in sorted(set(s["hardy"]))[1:]:  # first level is the reference
            cols[f"hardy_{level}"] = (s["hardy"] == level).astype(float).to_numpy()
    x = pd.DataFrame(cols, index=s.index)
    # Drop a covariate that never varies, but always keep the intercept: without it the age
    # term has to carry the average expression level, and then every gene looks age-related.
    keep = [c for c in x.columns if c == "intercept" or x[c].std() > 0]
    return x[keep]


def bh(p):
    """Benjamini-Hochberg false discovery rate."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


def age_genes(expr, s, covariates=("female", "SMTSISCH", "SMRIN"), n_pcs=0):
    """Age slope per gene in log2 units a year, with p value and FDR.

    With n_pcs above zero, expression components unrelated to age are added as covariates.
    Expect far fewer significant genes: much of a raw age signal is shared technical variation.
    """
    x = design(s, covariates)
    if n_pcs:
        x = x.join(expression_pcs(expr, n_pcs, age=s["age"].to_numpy(float)))
    y = expr.to_numpy(float).T                      # samples x genes
    beta, *_ = np.linalg.lstsq(x.to_numpy(), y, rcond=None)
    resid = y - x.to_numpy() @ beta
    dof = len(x) - x.shape[1]
    sigma2 = (resid ** 2).sum(axis=0) / dof
    xtx_inv = np.linalg.pinv(x.to_numpy().T @ x.to_numpy())
    i = list(x.columns).index("age")
    se_age = np.sqrt(sigma2 * xtx_inv[i, i])
    t = beta[i] / se_age
    p = 2 * stats.t.sf(np.abs(t), dof)
    out = pd.DataFrame({"slope_per_year": beta[i], "se": se_age, "t": t, "p": p}, index=expr.index)
    out["fdr"] = bh(out["p"])
    out["change_per_decade_pct"] = (2 ** (out["slope_per_year"] * 10) - 1) * 100
    return out.sort_values("p")


def shared(tables, fdr=0.05):
    """Genes significant in more than one tissue, with the direction in each."""
    frames = []
    for tissue, t in tables.items():
        hit = t[t["fdr"] < fdr]
        frames.append(pd.DataFrame({"tissue": tissue, "direction": np.sign(hit["slope_per_year"]),
                                    "change_per_decade_pct": hit["change_per_decade_pct"]}, index=hit.index))
    if not frames:
        return pd.DataFrame()
    allhits = pd.concat(frames)
    g = allhits.groupby(level=0)
    out = pd.DataFrame({
        "tissues": g.size(),
        "same_direction": g["direction"].apply(lambda d: abs(d.sum()) == len(d)),
        "mean_change_per_decade_pct": g["change_per_decade_pct"].mean(),
        "where": g["tissue"].apply(lambda v: ", ".join(sorted(v))),
    })
    return out[out["tissues"] > 1].sort_values(["tissues", "mean_change_per_decade_pct"],
                                               key=lambda c: c if c.name != "tissues" else -c, ascending=[True, False])
