# What to build next

One theme: **computational measures of biological aging**, and what might slow it down. Each project below reuses the code here and adds one new skill.

## 1. Single-cell senescence atlas

**Question:** which cells in an aging tissue look senescent, and how many are there?

Bulk RNA-seq cannot answer this, because a tissue's average hides a small population. Public single-cell datasets can: score each cell against a senescence gene set, then compare the fraction of high-scoring cells between young and old donors.

**New skills:** single-cell analysis (Scanpy), cell-type annotation, gene-set scoring per cell.
**Data:** CZI CELLxGENE (`databases.single_cell_collections`), GEO (`databases.geo_datasets`).
**The honest part:** senescence has no clean marker set. Report how much the answer moves when the gene set changes.

## 2. Target shortlist from the aging signature

**Question:** of the genes that change with age in several tissues, which could a drug actually reach?

Start from `results/age-genes-shared.csv`, keep the genes with a real effect size, then ask Open Targets what is known about each: disease links, whether it looks druggable, and whether a drug already exists. Finish with a one-page shortlist that says why each gene is on it.

**New skills:** target assessment, joining several databases, writing up a recommendation.
**Data:** Open Targets (`databases.target`), STRING, Human Protein Atlas, ClinicalTrials.gov, all in `src/databases.py`.
**The honest part:** a gene that changes with age may be a result of aging rather than a cause. Say so for each one.

## 3. Reversal signatures

**Question:** which treatments push gene expression in the opposite direction to aging?

Take the aging signature from this project, then compare it with public before-and-after expression data for drugs and interventions. A treatment whose signature is the reverse of aging is a candidate worth reading about.

**New skills:** signature comparison, handling many datasets at once, control for the obvious confounders.
**Data:** GEO (`databases.geo_datasets`), and public perturbation datasets.
**The honest part:** opposite expression is not a therapy. Many reversal hits are toxic.

## Not in this repo

A clinic operations project, turning messy intake such as referral faxes into structured tasks, belongs in its own repository. It is a different story to tell: taking admin work off healthcare staff, rather than measuring biology.

## Databases already wired up

`src/databases.py` reads all of these, with no key needed.

| Source | What it gives |
|---|---|
| GTEx v10 | Bulk RNA-seq in 50+ human tissues, with donor age bracket, sex and death circumstances |
| MyGene.info | Gene identifiers, names, aliases |
| Ensembl REST | Gene position, biotype, stable IDs |
| g:Profiler | Pathway enrichment for a gene list |
| STRING | Protein interaction networks |
| Human Protein Atlas | RNA and protein levels across normal tissues |
| Open Targets | Disease links, druggability, known drugs |
| ClinicalTrials.gov | Trials already running for a condition or drug |
| NCBI GEO | Public expression datasets to reuse |
| CZI CELLxGENE | Public single-cell datasets |
