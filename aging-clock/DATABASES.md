# Databases for gene, disease, drug and outcome questions

A map of the public resources worth using, grouped by the question they answer.
Marked **[wired]** where `src/databases.py` already connects to them.

## 1. Which genes are tied to which disease (GDA)

| Resource | What it gives | Notes |
|---|---|---|
| [Open Targets Platform](https://platform.opentargets.org) **[wired]** | Target-disease associations scored across genetics, expression, pathways, drugs and text mining | The practical default. Platform data is CC0, API is GraphQL |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) | Curated published GWAS associations, with summary statistics | Free. The primary evidence behind most GDA scores |
| [FinnGen](https://www.finngen.fi/en/access_results) | GWAS over a national biobank, ~500 k people, thousands of endpoints | Free summary stats. Strong for disease endpoints |
| [Pan-UK Biobank](https://pan.ukbb.broadinstitute.org) | GWAS across ~7 k traits and several ancestries | Free summary stats |
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | Variant-level clinical significance | Free, NCBI |
| [ClinGen](https://clinicalgenome.org) | Expert-curated gene-disease validity calls | Free. The strictest evidence tier |
| [OMIM](https://omim.org) | Mendelian gene-disease catalog | Free to browse, license for bulk download |
| [Orphanet](https://www.orpha.net) | Rare disease gene and phenotype catalog | Free |
| [Monarch Initiative](https://monarchinitiative.org) | Gene, phenotype and disease knowledge graph across species | Free, good API |
| [Human Phenotype Ontology](https://hpo.jax.org) | Phenotype vocabulary used by everything above | Free |
| [DISGENET](https://www.disgenet.com) | Aggregated GDAs, long the academic standard | Licensing changed: academic application, paid programmatic access |

## 2. Which genes relate to which genes

| Resource | What it gives |
|---|---|
| [STRING](https://string-db.org) **[wired]** | Functional association network, confidence scored |
| [BioGRID](https://thebiogrid.org) | Curated physical and genetic interactions |
| [IntAct](https://www.ebi.ac.uk/intact/) | Molecular interaction evidence, EBI |
| [Reactome](https://reactome.org) | Curated pathways |
| [g:Profiler](https://biit.cs.ut.ee/gprofiler/) **[wired]** | Enrichment over GO, Reactome, KEGG, TF and miRNA sets |
| [GeneMANIA](https://genemania.org) | Co-expression and co-localization networks |
| [HumanBase](https://hb.flatironinstitute.org) | Tissue-specific functional networks |
| [ARCHS4](https://maayanlab.cloud/archs4/) | Co-expression across ~1 M public RNA-seq samples |
| [DepMap](https://depmap.org) | Co-essentiality across cancer cell lines, a strong functional link |
| [GTEx](https://gtexportal.org) **[wired]** | Expression and eQTLs by tissue |

## 3. Genes to drugs

| Resource | What it gives | Notes |
|---|---|---|
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | Bioactivity, targets, clinical phase | Free |
| [DGIdb](https://dgidb.org) | Drug-gene interaction aggregator | Free, fast lookup |
| [Open Targets](https://platform.opentargets.org) **[wired]** | Known drugs per target, with trial phase | Free |
| [PharmGKB](https://www.pharmgkb.org) | Pharmacogenomics, variant to drug response | Free, CC BY-SA |
| [DrugBank](https://go.drugbank.com) | Drug annotation | Academic free, commercial license |
| [LINCS / CMap](https://clue.io) | What a drug or knockdown does to expression, signature matching | Free tier |
| [Therapeutic Target Database](https://db.idrblab.net/ttd/) | Targets with development status |

## 4. Drugs and genes to outcomes

| Resource | What it gives |
|---|---|
| [ClinicalTrials.gov](https://clinicaltrials.gov) **[wired]** | Trials, phases, outcomes, API v2 |
| [UK Biobank](https://www.ukbiobank.ac.uk) | Deep phenotype plus follow-up; application required |
| [All of Us](https://allofus.nih.gov) | US cohort, diverse; registered access |
| [openFDA FAERS](https://open.fda.gov/data/faers/) | Reported adverse events |
| [Mendelian randomization: OpenGWAS / MR-Base](https://gwas.mrcieu.ac.uk) | Genetic evidence that a target moves an outcome |

## 5. Aging specifically

| Resource | What it gives |
|---|---|
| [Human Ageing Genomic Resources](https://genomics.senescence.info) | GenAge, CellAge (senescence), DrugAge (lifespan compounds) |
| [Open Genes](https://open-genes.com) | Curated aging gene evidence with confidence levels |
| [Aging Atlas](https://ngdc.cncb.ac.cn/aging/) | Multi-omics aging datasets |
| [Tabula Sapiens / Tabula Muris Senis](https://tabula-sapiens.sf.czbiohub.org) | Single-cell atlases across tissue and age |
| [CZI CELLxGENE](https://cellxgene.cziscience.com) **[wired]** | Single-cell data with a query API |
| [Human Protein Atlas](https://www.proteinatlas.org) **[wired]** | Protein expression by tissue and cell type |

## 6. Plumbing

| Resource | What it gives |
|---|---|
| [MyGene.info / MyVariant / MyDisease / MyChem](https://biothings.io) **[wired]** | ID translation across every namespace above |
| [Ensembl REST](https://rest.ensembl.org) **[wired]** | Genome coordinates, orthologs, regulatory features |
| [GEO](https://www.ncbi.nlm.nih.gov/geo/) **[wired]** | Raw public expression datasets |
| [recount3](https://rna.recount.bio) | Uniformly processed RNA-seq counts |
| [Bioregistry](https://bioregistry.io) | Registry of identifier prefixes, for clean joins |

## If you only use four

Open Targets for the association, GWAS Catalog or FinnGen for the primary genetic
evidence, ChEMBL or DGIdb for what is druggable, and ClinicalTrials.gov for what
has already been tried. Check each source's licence before anything commercial.
