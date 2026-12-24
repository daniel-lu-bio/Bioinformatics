# Bioinformatics

Computational biology on public human data, by Daniel Lu (B.S. and M.S. Bioengineering, UCLA).

## [aging-clock](aging-clock/) — what changes as we age

Can you tell a person's age from gene expression, and which genes change with age in more than one tissue? Built on [GTEx v10](https://gtexportal.org), 1,771 samples across three tissues.

- Predicts age within **5.6 years** in artery and **6.3 years** in skeletal muscle, against about 10 years for guessing the average age.
- The liver clock barely beats guessing, and no clock works on a tissue it was not trained on. Both are reported rather than hidden.
- **1,787 genes** change with age in more than one tissue. Those that fall are mitochondrial, those that rise are inflammatory.
- Ridge regression with the donors split, the penalty chosen inside the training half only, and the held-out half scored once.
- Tested on made-up data with planted age genes, which is how a missing intercept in the first version was caught.
- Reads ten public databases: GTEx, Open Targets, g:Profiler, STRING, Human Protein Atlas, Ensembl, MyGene.info, GEO, CELLxGENE and ClinicalTrials.gov.

Databases it can reach, and the wider map for gene, disease and drug questions: [aging-clock/DATABASES.md](aging-clock/DATABASES.md).

Full write-up, including what it cannot do: [aging-clock/README.md](aging-clock/README.md). What comes next: [aging-clock/ROADMAP.md](aging-clock/ROADMAP.md).

## [archive](archive/)

Earlier coursework, kept for the record.
