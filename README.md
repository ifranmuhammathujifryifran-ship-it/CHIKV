# CHIKV host-dependency factors are constitutively expressed chokepoints

Reproducible R pipeline for the manuscript:
*"CHIKV host-dependency factors are constitutively expressed chokepoints, not interferon-induced co-factors."*

## What it does

Takes the published genome-wide host-factor screens of chikungunya virus (CHIKV) — Meertens 2019 (CRISPR, n = 12) and Karlas 2016 (siRNA, n = 118) — and asks a single question: are these factors transcriptionally induced by CHIKV infection, or are they already expressed at baseline?

The pipeline:
1. Downloads and re-analyses four independent CHIKV bulk RNA-seq datasets (GSE193977, GSE152782, GSE99992) and one RA synovium atlas (GSE89408).
2. Scores each host factor for CHIKV-driven induction (log2FC) and baseline expression (TPM).
3. Classifies each gene as Class I (ISG-induced co-factor) or Class II (constitutive chokepoint).
4. Cross-validates the classification across the two screens.
5. Annotates each chokepoint with DepMap essentiality, OpenTargets tractability and DGIdb drug data.
6. Runs a pan-alphavirus co-mention analysis in EuropePMC.
7. Produces Figures 1–7, Tables 1–2 and Supplementary Tables S1–S4.

## Main finding

115 of 130 CHIKV host-dependency factors (88%) are Class II Constitutive. **B3GAT3** and **PAPSS1** are nominated as untapped druggable chokepoints with structural data and acceptable safety profiles.

## Repository layout

```
.
├── Whole_Project_Code.R    # the full pipeline (19 numbered steps)
├── data/                   # downloaded raw inputs (auto-created)
├── results/                # figures, tables and intermediates             
└── README.md
```

## Requirements

- R ≥ 4.4
- Bioconductor ≥ 3.19
- Packages: `DESeq2`, `ashr`, `GEOquery`, `dplyr`, `tidyr`, `purrr`, `ggplot2`, `httr`, `jsonlite`, `Matrix`, `AnnotationDbi`, `org.Hs.eg.db`
- Internet access (downloads from GEO, OpenTargets GraphQL, DGIdb GraphQL, EuropePMC REST)
- ~8 GB disk, ~16 GB RAM

Install dependencies:

```r
install.packages(c("BiocManager", "ashr", "dplyr", "tidyr", "purrr",
                   "ggplot2", "httr", "jsonlite", "Matrix"))
BiocManager::install(c("DESeq2", "GEOquery", "AnnotationDbi", "org.Hs.eg.db"))
```

## How to run

```bash
Rscript Whole_Project_Code.R
```

The script is idempotent: downloads are guarded by `file.exists()`, so reruns only redo the steps whose outputs are missing. Expect ~45 min on a laptop for a clean run.

Run a single step interactively in RStudio by opening `Whole_Project_Code.R` and executing the block under its numbered `## Step N` header.

## Outputs

- `results/Figure[1-7].pdf` — manuscript figures
- `results/Table[1-2].csv` — manuscript tables
- `results/Supp_S[1-4].csv` — supplementary tables
- `results/meertens_classification.csv` — per-gene Class I/II calls
- `results/chokepoint_annotations.csv` — DepMap + OpenTargets + DGIdb merge

## Data availability

All primary data are public:
- GEO: GSE193977, GSE152782, GSE99992, GSE89408
- DepMap: via OpenTargets GraphQL (`https://api.platform.opentargets.org/api/v4/graphql`)
- Drug data: DGIdb v5 GraphQL (`https://dgidb.org/api/graphql`)
- Literature: EuropePMC REST (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`)

No local credentials required.

## Citation

> MI. Chikungunya virus exploits constitutive host chokepoints rather than interferon-induced cofactors: a computational target-prioritization study.  (in prep, 2026).


## License

Code: MIT. Manuscript text and figures: CC-BY 4.0.

## Contact
Will update the email soon.
