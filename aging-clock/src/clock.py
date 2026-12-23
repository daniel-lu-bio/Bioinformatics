"""An aging clock: predict a donor's age from gene expression in one tissue.

Ridge regression on the most variable genes. Donors are split, not samples, and the
strength of the penalty is chosen inside the training half only, so the test half is
untouched until the end.
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold


def split_donors(s, test_fraction=0.3, seed=0):
    d = np.array(sorted(set(s["donor"])))
    rng = np.random.default_rng(seed)
    rng.shuffle(d)
    cut = int(len(d) * (1 - test_fraction))
    train = set(d[:cut])
    return s["donor"].isin(train).to_numpy()


def top_variable(expr, n=2000):
    return expr.loc[expr.var(axis=1).nlargest(min(n, len(expr))).index]


def standardize(train, other):
    mu, sd = train.mean(axis=0), train.std(axis=0).replace(0, 1)
    return (train - mu) / sd, (other - mu) / sd


def fit(expr, s, n_genes=2000, alphas=(1e2, 1e3, 1e4, 1e5), seed=0, folds=5):
    """Train on one half of the donors and score on the other."""
    genes = top_variable(expr, n_genes).index
    x_all = expr.loc[genes].T
    in_train = split_donors(s, seed=seed)
    xtr, xte = standardize(x_all[in_train], x_all[~in_train])
    ytr, yte = s["age"][in_train], s["age"][~in_train]
    groups = s["donor"][in_train]

    scores = {}
    k = min(folds, len(set(groups)))
    for a in alphas:
        err = []
        for i, j in GroupKFold(n_splits=k).split(xtr, ytr, groups):
            m = Ridge(alpha=a).fit(xtr.iloc[i], ytr.iloc[i])
            err.append(np.abs(m.predict(xtr.iloc[j]) - ytr.iloc[j]).mean())
        scores[a] = float(np.mean(err))
    alpha = min(scores, key=scores.get)

    model = Ridge(alpha=alpha).fit(xtr, ytr)
    pred = pd.Series(model.predict(xte), index=xte.index)
    weights = pd.Series(model.coef_, index=genes).sort_values(key=np.abs, ascending=False)
    return {
        "alpha": alpha, "cv_mae": scores, "genes": list(genes), "weights": weights,
        "n_train": int(in_train.sum()), "n_test": int((~in_train).sum()),
        "predicted": pred, "actual": yte,
        "mae": float(np.abs(pred - yte).mean()),
        "baseline_mae": float(np.abs(ytr.mean() - yte).mean()),
        "r": float(np.corrcoef(pred, yte)[0, 1]) if len(set(yte)) > 1 else float("nan"),
        "model": model, "mu": x_all[in_train].mean(axis=0), "sd": x_all[in_train].std(axis=0).replace(0, 1),
    }


def apply_to(trained, expr, s):
    """Use a clock trained on one tissue on another tissue, to see whether it carries over."""
    genes = [g for g in trained["genes"] if g in expr.index]
    missing = [g for g in trained["genes"] if g not in expr.index]
    x = expr.loc[genes].T.reindex(columns=trained["genes"]).fillna(0.0)
    x = (x - trained["mu"]) / trained["sd"]
    pred = pd.Series(trained["model"].predict(x), index=x.index)
    return {"predicted": pred, "actual": s["age"], "missing_genes": len(missing),
            "mae": float(np.abs(pred - s["age"]).mean()),
            "r": float(np.corrcoef(pred, s["age"])[0, 1]) if len(set(s["age"])) > 1 else float("nan")}
