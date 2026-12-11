# DS_code64 reproducibility package

Analysis scripts and small summary tables for the DS_code64 study. Raw reads, per-position codon count tables, RNAplfold caches, and reference genomes are not included because of their size; they must be regenerated from public GEO/SRA data and the frozen reference annotations described in `docs/DS2_reference_freeze.md`.

## Contents

- `scripts/DS2/`: reference preparation, read download, preprocessing, alignment, P-site offset estimation, codon counts, expression quantification, and QC scripts.
- `scripts/DS3/`: full CDS zero-count expansion, RNAplfold structure covariates, pretest, main analysis, and negative-control scripts.
- `results/`: small summary tables only (pretest, main analysis, nonzero sensitivity analysis, negative controls, sparsity QC, P-site offsets).
- `docs/`: preregistered design, reference freeze record, and software environment report.

## Running the scripts

Scripts use the environment variable `DS_CODE64_ROOT` to locate the project root; no absolute local paths are hard-coded. Set it once before running, for example:

```bash
export DS_CODE64_ROOT=/path/to/DS_code64
```

The directory structure expected by the scripts is `DS2/scripts/`, `DS2/raw/`, `DS2/clean/`, `DS2/alignment/`, `DS2/psite/`, `DS2/counts/`, `DS3/scripts/`, `DS3/results/` under that root.

## Reproducibility notes

- The preregistered design is `docs/DS1_preregistration_design.md`.
- The main analysis uses all CDS positions with `log(x + 0.5)` pseudocount; do not substitute a nonzero-only filter for the preregistered analysis.
- `DS3_main_results_nonzero.csv` is a sensitivity analysis, not the primary result.
- Negative control C is excluded from the valid null distribution because its null distribution is degenerate.
- Summary tables are frozen outputs; no result in this repository should be interpreted as demonstrating a cross-species universal effect or a molecular mechanism.

## Data availability

Sequencing data are from public GEO/SRA repositories. Accession identifiers are recorded in the project's dataset discovery documentation. This repository does not redistribute raw sequencing reads or third-party reference genomes.

## AI use

Large language models were used as an auxiliary tool for code drafting and debugging. The authors take full responsibility for the study design, analyses, interpretation, and final content.
