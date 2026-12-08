# field-multiomics-sample-identity

Code for the manuscript **"Genotype fingerprints from tea transcriptomes reveal library-to-tree conflicts and their effects on exploratory expression results"** (manuscript submitted to *GigaScience*).

The repository contains two parts:

| Directory | Content |
|---|---|
| `rnafp/` | **rnafp v0.1.1**, a small command-line tool that checks sample identity in field multi-omics studies from the genotype fingerprint carried by RNA-seq reads (README, LICENSE, CITATION.cff, CHANGELOG, synthetic example and tests included). |
| `analysis_code/` | The analysis scripts behind the results and figures of the manuscript. `MANIFEST_results_to_scripts.tsv` maps manuscript sections and figures to scripts; `NUMBER_PROVENANCE.tsv` traces reported numbers to result files and verification commands; `FROZEN_FILES_SHA256.tsv` lists size and SHA-256 of the files that were frozen before the corresponding results were read (these files are not part of this repository and are available from the corresponding author on request). See `analysis_code/README.md`. |
| `FILE_INVENTORY.tsv` | Size and SHA-256 of every file in this release. |

Comments inside the analysis scripts are partly in Chinese; the logic, parameters, thresholds and random seeds are those used for the manuscript.

## Requirements

- **rnafp**: Linux, bash, Python >= 3.8, bcftools >= 1.15 (1.21 was used in this study; with `bgzip`/`tabix`), samtools. R is needed only to regenerate the synthetic demo.
- **analysis_code**: R (>= 4.4; packages loaded by each script, e.g. ggplot2, patchwork, ggrepel, jsonlite, edgeR, limma, variancePartition, sommer, data.table), Python 3 (numpy; PyMuPDF for `scripts/figs/qc_figs.py`), bash, and the bioinformatics tools named in the scripts (bcftools, samtools, HISAT2, featureCounts, somalier 0.3.7, NGSCheckMate 1.0.1). `analysis_code/env/` records the versions used.

## Configuration

No script contains site-specific absolute paths. All data locations are resolved from environment variables:

| Variable | Meaning |
|---|---|
| `DATA_DIR` | Root of the data tree (default `.`; set it to an absolute path). Scripts read and write below it, using the sub-directories `project/`, `analysis/`, `data_hub/`, `metadata/`, `sample_ids/`, `raw_data/`, `wgs_delivery/`, `mag_delivery/`, `cold_storage/` and `scratch/` exactly as written in each script. |
| `WGS_ENV`, `RNASEQ_ENV` | Optional prefixes of software environments; `$WGS_ENV/bin` (and `$WGS_ENV/lib`) or `$RNASEQ_ENV/bin` are put in front of `PATH`. If unset, tools are taken from `PATH`. |
| `BCF`, `SAMTOOLS`, `BIN`, `SOMALIER`, `NCM_HOME`, `PYTHON`, `CONDA_PYTHON` | Individual tool locations (defaults: `bcftools`, `samtools`, the directory of `bcftools` on `PATH`, `somalier`, required, `python3`, none). |
| `R_LIBS_EXTRA` | Optional extra R library directory searched first (used to pin lme4 in `scripts/r5_typeI/s4_dream4way.R`). |
| `TOOLS_DIR`, `DOWNLOAD_GUARD` | Install directory for `scripts/tool_comparison/dl_tools_v4_bioconda.sh`; optional site download-policy script (no-op if unset). |

Figure scripts (`analysis_code/scripts/figs/`, `fig6_design_requirements.R`, `graphical_abstract/`) additionally read:

| Variable | Meaning |
|---|---|
| `TEA_FROZEN`, `TEA_GTCHECK`, `TEA_FPQC`, `TEA_ALIGN`, `TEA_COUNTS`, `TEA_BRIDGE`, `TEA_PA` | Input files of Figures 1–4 (sample table, pairwise genotype concordance, per-sample fingerprint QC, alignment summary, read counts, vendor-ID bridge table, same-plant test result). Alternatively set `TEA_INPUT_ROOT` to a directory holding them under the canonical names, or use `figure_inputs.conf` (template `figure_inputs.conf.example`). See `scripts/figs/INPUT_CONTRACT.md`. |
| `TEA_FIG_OUT` | Output directory of Figures 1–4. `TEA_SKIP_INPUT_CHECK=1` skips the input check. |
| `TEA_FIG5_OUT`, `TEA_FIG5_PERM`, `TEA_FIG5_BLANK` | Output and permutation-result directories of Figure 5; `TEA_FIG5_BLANK=1` draws a text-free version for layout checks. |
| `FIG6_OUT`, `FIG6_SRC` | Output and simulation-result directories of Figure 6. |
| `GA_OUT`, `GA_DATA` | Output and data directories of the graphical abstract. |

Figures are drawn 170 mm wide with text >= 7 pt; `python3 scripts/figs/qc_figs.py <pdf...>` checks page size, font size, text overlap, font embedding and file size.

## Quick start: rnafp synthetic example

```bash
cd rnafp/example
Rscript make_synthetic_demo.R
../bin/rnafp check --out demo_synth --meta demo_synth/meta.csv --id-col sample --unit-col unit
# expected: the two planted samples are called SWAP and the other 10 OK;
# outputs are identical to example/expected_output/
python3 ../tests/test_check_validation.py   # 8 tests
```

`analysis_code/scripts/figs/run_figs_SYNTHETIC_example.sh` runs the figure scripts on the synthetic inputs in `analysis_code/example_data_SYNTHETIC/` (synthetic values only; not for any scientific conclusion).

## Data availability

Sequencing data and processed data of this study: CNSA **CNP0007360**; GSA **CRA054305** (BioProject **PRJCA078093**); OMIX **OMIX023514**. Third-party public data used: reference genome NGDC GWH **GWHBQCB**; replication dataset NCBI BioProject **PRJNA562973**.

## Licence and citation

MIT licence (see `LICENSE`; `rnafp/` carries its own MIT licence). Please cite the manuscript (submitted to *GigaScience*); citation metadata are in `CITATION.cff`.
