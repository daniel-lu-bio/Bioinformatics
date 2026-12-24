# What changes as we age

Aging clocks and age-related gene expression.

Bioinformatics and computational biology on public human data. Two questions:

1. **Can you tell a person's age from gene expression in one tissue?** Yes in some tissues, no in others.
2. **Which genes change with age in more than one tissue?** 1,787 of them move the same way in at least two tissues, and the ones that fall are mitochondrial.

Everything here runs on [GTEx v10](https://gtexportal.org), which is open data from deceased donors. No private or patient data is involved.

## Results

Ridge regression on the 2,000 most variable genes. Donors are split into halves, the penalty is chosen inside the training half, and the held-out half is scored once.

| Tissue | Samples | Age error (years) | Guessing the average age | Correlation |
|---|---|---|---|---|
| Artery (tibial) | 691 | **5.6** | 10.6 | 0.82 |
| Skeletal muscle | 818 | **6.3** | 10.2 | 0.81 |
| Liver | 262 | 8.0 | 8.5 | 0.48 |

**The liver clock barely works.** It is a little better than guessing, and the honest reading is that 262 samples are too few for 15,720 genes, or that liver expression carries less age signal. Reporting it is the point: a portfolio of only the tissues that worked would be misleading.

**A clock does not travel.** Using the artery clock on liver samples gives a 44-year error. The best any clock did on another tissue was 9.7 years, which is worse than guessing the average age within that tissue. Whatever these models learn, it is tissue-specific.

| Clock trained on | Artery | Muscle | Liver |
|---|---|---|---|
| Artery | 5.6 | 21.7 | 44.2 |
| Muscle | 9.7 | 6.3 | 9.7 |
| Liver | 17.3 | 21.7 | 8.0 |

### Genes that change with age

Each gene gets a least-squares fit against age, holding sex, ischemic time, RNA quality, cause of death, and five expression components constant. Then Benjamini-Hochberg across genes.

- Significant at a 5% false discovery rate: 7,543 genes in artery, 6,128 in muscle, 23 in liver.
- 1,787 genes are significant in at least two tissues and move in the same direction. Only four do so in all three, which is set by liver's low power.
- **Falling with age:** mitochondrial respiration, strongly. Of 400 genes, 47 are in mitochondrion organization (p = 4e-23) and 41 in aerobic respiration (p = 1e-21). This matches published cross-tissue work on GTEx ([Yamamoto et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9530233/)).
- **Rising with age:** inflammation and tissue remodeling. The largest single change is SAA1, a serum amyloid gene, at about 30% more per decade.

Numbers above come from `results/`, written by `run.py`. The enrichment comes from [g:Profiler](https://biit.cs.ut.ee/gprofiler).

## Figures

![Genes that rise and fall most with age in all three tissues](results/figures/shared-genes.png)

![Age-associated genes found in each tissue](results/figures/gene-counts.png)

Both are drawn from the CSVs in `results/` by `python figures.py`, which computes
nothing of its own. Liver is the honest outlier: 23 genes clear FDR 0.05 there
against thousands in artery and muscle, which is what a smaller sample and a noisier
tissue look like, not evidence that the liver ages less.

## What I checked

- **A bug the tests caught.** The first version dropped the intercept from the design matrix, because it filtered out columns that never vary. The age term then had to carry the average expression level, and 95% of all genes came out "age-associated". A test on made-up data with ten planted age genes failed, which is how it was found. The fix is one line, and the comment in `src/signature.py` says why.
- **Made-up data with a known answer.** Ten genes are given a real age effect and five are given a batch effect. The pipeline finds at least eight of the ten and few of the rest.
- **Shuffled ages.** Scrambling the ages makes the clock worse, as it must.
- **Donors, not samples, are split,** so the same person cannot be in both halves.
- **The age brackets set a floor.** GTEx gives age in ten-year brackets and this predicts the midpoint, so about 2.9 years of the error is the bracket itself, not the model.

## Run it

```bash
pip install -r requirements.txt
python3 run.py --tissues liver        # about a minute, downloads 13 MB
python3 run.py                        # all three, about four minutes
python3 -m unittest discover tests    # no network needed
```

```bash
python3 src/databases.py CDKN2A
```

## Files

| File | What it does |
|---|---|
| `run.py` | Runs everything and writes `results/` |
| `src/gtex.py` | Downloads and lines up GTEx counts and donor data |
| `src/clock.py` | Trains the clock, scores it, applies it to another tissue |
| `src/signature.py` | Age-associated genes, false discovery rate, shared genes |
| `src/databases.py` | Ten public databases, listed in `ROADMAP.md` |
| `tests/` | Tests on made-up data, plus optional live database checks |
| `ROADMAP.md` | What to build next on the same data |

## Limits

Bulk RNA-seq is a mix of cell types, so a change with age can be a change in which cells are present rather than in any one cell. GTEx samples come from deceased donors, and death circumstances are held constant but not removed. Significance is not importance: with 700 samples a 1% change per decade is significant, so the results are ranked by effect size. Nothing here is a biomarker you could use on a person.

Built with help from Claude.

## Where the data comes from

[DATABASES.md](DATABASES.md) maps the public resources for gene, disease, drug and outcome questions, and marks the ones this project already connects to.

## From an age gene to what has already been tried

`evidence.py` walks the genes that change with age in more than one tissue through
three questions: does human genetics tie this gene to a disease, is there anything
that acts on it, and has that been tried in people.

```bash
python3 evidence.py --genes 25
```

On the top 25 shared age genes, 21 came back "someone got there first", which is the
cheapest possible way to learn that a gene is not a new idea. Three came back
reachable but not tried for their top disease. None of this is causal evidence: it is
a reading list, ordered.

Results in `results/evidence.csv`.
