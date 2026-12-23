"""Load GTEx v10 bulk RNA-seq counts and donor data from the public bucket.

Files land in data/ and are reused. Nothing here is private: GTEx publishes donor sex,
an age bracket, and death circumstances, never a date of birth.
"""
from pathlib import Path
import gzip
import urllib.request

import numpy as np
import pandas as pd

BUCKET = "https://storage.googleapis.com/adult-gtex"
COUNTS = BUCKET + "/bulk-gex/v10/rna-seq/counts-by-tissue/gene_reads_v10_{tissue}.gct.gz"
SUBJECTS = BUCKET + "/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt"
SAMPLES = BUCKET + "/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"
DATA = Path(__file__).resolve().parent.parent / "data"

# GTEx reports age in ten-year brackets. The midpoint is what we predict, so a perfect
# model still shows about 2.9 years of error from the bracket alone (see results/).
AGE_MID = {"20-29": 24.5, "30-39": 34.5, "40-49": 44.5, "50-59": 54.5, "60-69": 64.5, "70-79": 74.5}


def fetch(url, name):
    path = DATA / name
    if not path.exists():
        DATA.mkdir(exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(path)
    return path


def donors():
    """One row per donor: age midpoint, sex, and how they died (Hardy scale)."""
    df = pd.read_csv(fetch(SUBJECTS, "subjects.txt"), sep="\t").set_index("SUBJID")
    df["age"] = df["AGE"].map(AGE_MID)
    df["female"] = (df["SEX"] == 2).astype(int)
    df["hardy"] = df["DTHHRDY"].fillna(-1).astype(int)
    return df[["age", "female", "hardy", "AGE"]].dropna(subset=["age"])


def samples(tissue_label=None):
    """Sample table. SMTSISCH is ischemic time in minutes, SMRIN is RNA quality."""
    cols = ["SAMPID", "SMTSD", "SMTSISCH", "SMRIN", "SMAFRZE"]
    df = pd.read_csv(fetch(SAMPLES, "samples.txt"), sep="\t", usecols=cols, low_memory=False)
    df = df[df["SMAFRZE"] == "RNASEQ"]
    if tissue_label:
        df = df[df["SMTSD"] == tissue_label]
    df["donor"] = df["SAMPID"].str.split("-").str[:2].str.join("-")
    return df.set_index("SAMPID")


def counts(tissue):
    """Gene x sample counts for one tissue, indexed by gene symbol."""
    path = fetch(COUNTS.format(tissue=tissue), f"{tissue}.gct.gz")
    with gzip.open(path, "rt") as f:
        f.readline(), f.readline()  # .gct version line and shape line
        df = pd.read_csv(f, sep="\t")
    df = df.drop(columns=[c for c in ("id", "Name") if c in df])
    return df.groupby("Description").sum()  # a few symbols appear twice


def load(tissue, tissue_label, min_cpm=1.0, min_fraction=0.2):
    """Counts and donor data for one tissue, lined up and filtered.

    Returns log2 counts per million (genes x samples) and a table with one row per sample.
    A gene is kept when it reaches min_cpm in at least min_fraction of samples.
    """
    x = counts(tissue)
    s = samples(tissue_label).join(donors(), on="donor")
    s = s[s["age"].notna() & s.index.isin(x.columns)]
    s = s[~s.index.duplicated()].sort_index()
    x = x[s.index]
    cpm = x / x.sum() * 1e6
    keep = (cpm >= min_cpm).mean(axis=1) >= min_fraction
    expr = np.log2(cpm[keep] + 1)
    return expr, s
