# Analysis code

Scripts that produce the results of the manuscript. `MANIFEST_results_to_scripts.tsv` maps manuscript sections and figures to scripts, and `NUMBER_PROVENANCE.tsv` lists reported values with the file and the command that verify each of them. `INVENTORY.tsv` lists every file with its size and SHA-256 checksum.

| Directory | Content |
|---|---|
| `scripts/fp/` | fingerprint panel construction, joint genotyping and identity analysis |
| `scripts/A1/` | differential expression under three label versions, robustness, injection experiments, null calibration |
| `scripts/tool_comparison/` | comparison with somalier and NGSCheckMate on the same libraries and sites |
| `scripts/truth_evaluation/` | evaluation against known identities in revisit DNA libraries |
| `scripts/r8_public/` | replication in an independent public dataset |
| `scripts/p3_p4/`, `scripts/perm/`, `scripts/design_sim/`, `scripts/host_genotype_rebuild/` | host-genotype analyses, permutation control and design simulations |
| `scripts/figs/` | figure scripts; `example_data_SYNTHETIC/` lets them run without the primary data |
| `env/` | versions of interpreters, R packages and tools |

The criterion file and frozen output of the same-plant test (`scripts/prereg/`) and the scripts and specification of the multi-project screen (`scripts/r8_public/e1_chain/`) were frozen before the corresponding results were read. These files are not included in this repository. `FROZEN_FILES_SHA256.tsv` lists the size and SHA-256 checksum of each of them, and the files are available from the corresponding author on request. In the scripts, data locations are resolved from the environment variable `DATA_DIR` (and the tool variables listed in the top-level `README.md`); set them before running. Comments in the scripts are partly in Chinese.
