# rnafp — verify sample identity in field multi-omics from the genotype fingerprint carried by RNA-seq

*Release copy (v0.1.1) accompanying "Genotype fingerprints from tea transcriptomes reveal library-to-tree conflicts and their effects on exploratory expression results". Code comments, messages and reports are in English; the decision logic is identical to the authors' working version (see `EQUIVALENCE.md`).*

## The problem it addresses

Field multi-omics studies routinely assume that **sample labels are correct**.

Samples pass through collection, labelling, transport, storage, library preparation, sequencing and delivery, and a mislabelling can occur at any step. A mislabelled sample need not stand out in routine QC: in our cohort, the flagged samples had normal mapping rate, depth and PCA position. By the analysis stage it has already been merged into the wrong biological unit.

The key point is that **RNA-seq reads carry the donor's genotype**. Calling genotypes at transcribed sites gives each sample a fingerprint; samples from the same plant (or the same clone) must share it, and a sample that does not is a candidate mislabelling. No additional experiment or sequencing is needed.

The tool implements this as three commands.

## Dependencies

`bcftools >= 1.15`, `samtools`, `bgzip`/`tabix`, `python3 >= 3.8`. Nothing else; R is not required (R is used only to generate the synthetic demo).

## Usage

```bash
# 1) Build the SNP site panel
#    With matched WGS/resequencing VCF (best resolution):
rnafp panel --out RUN --ref genome.fa --from-vcf wgs.vcf.gz --regions exons.bed

#    Without any DNA data (the situation of most field studies) -- discover sites from the RNA BAMs themselves:
rnafp panel --out RUN --ref genome.fa --bams bams.txt --regions exons.bed

# 2) Joint genotype calling of all samples on the fixed panel
rnafp geno --out RUN --ref genome.fa --bams bams.txt

# 3) Concordance -> identity check -> conflict report
rnafp check --out RUN --meta meta.csv --id-col sample --unit-col plant_id
```

`bams.txt` lists one BAM path per line. `meta.csv` needs at least two columns: the sample ID and the **claimed identity unit** (samples within one unit should come from the same plant or clone, e.g. repeated sampling of one tree, or biological replicates of one cultivar).

## Choosing the panel mode

| Mode | When | Trade-off |
|---|---|---|
| `--from-vcf` | matched WGS/resequencing exists | more reliable sites, higher resolution |
| `--denovo` | **no DNA data at all** | sites come from the RNA itself and depend on expression, but suffice to separate individuals |

`--denovo` is what makes the tool general: most field transcriptome studies have no matched WGS.

**An exon BED for `--regions` is strongly advised**: RNA covers exons only, so intronic or intergenic sites are wasted.

## Deliberate design choices

Each of these was adopted after a failure; think twice before changing them:

1. **All samples share fixed REF/ALT alleles** (`bcftools call -C alleles -T panel`). If each batch discovers its own alleles, genotypes are not comparable across batches, which manufactures batch-specific "identity differences".
2. **Low-depth genotypes are set missing, never merged as 0/0.** Treating unobserved sites as homozygous reference is the easiest way to manufacture false concordance: two low-depth samples look concordant because they share many spurious 0/0 calls.
3. **A call requires a minimum number of shared sites** (default 1000). Otherwise a spurious best match can be "100% concordant" on two sites.
4. **The tool reports evidence and classes; it never edits data.** Any identity correction must be reviewed by a person and recorded in the frozen sample table.

## Outputs

| File | Content |
|---|---|
| `RUN/geno/final.vcf.gz` | genotype matrix on the fixed panel (archivable, recomputable) |
| `RUN/geno/gtcheck.txt` | all-against-all concordance, raw output |
| `RUN/per_sample_qc.tsv` | per sample: call-rate, maximum shared sites, best / second match, margin, class |
| `RUN/conflicts.tsv` | only the samples needing manual review |
| `RUN/report.md` | human-readable summary |

### The primary criterion is cluster-level, not the per-sample best match

An earlier version classified each sample by the unit of its best match. That produced **cascading false positives**: if sample X is mislabelled, a correctly labelled sample Y from the same plant can have X as its nearest neighbour and be flagged too.

The current logic first finds each claimed unit's **main cluster** (the fingerprint cluster holding most of its samples) and then classifies each sample:

| Class | Meaning | Action |
|---|---|---|
| `OK` | in its unit's main cluster (**even if its best match is a mislabelled sample, that is not this sample's problem**) | none |
| `SWAP` | in another cluster, and that cluster's majority unit has a sample in this unit's main cluster (reciprocal exchange; **strongest evidence**) | usually corrected by exchanging labels, after review |
| `MISMATCH` | in another cluster, not reciprocal | check sampling and library records |
| `ORPHAN` | no qualifying match | a genuinely distinct individual, or a foreign sample |
| `LOWQC` | call-rate or shared sites insufficient | **no call is made**; never guessed |
| `NOID` | no claimed identity in the metadata (0.1.1) | **not judged**; listed in a warning |

The first table in `report.md` lists **claimed units spanning clusters**: samples of one unit should fall in one fingerprint cluster, so a unit spanning clusters needs manual review. Read this table first.

## Known limitations

- Only **genetically distinct** individuals can be separated. Plants of one clone share a genotype; the tool can then test membership of the clone but cannot identify the individual plant.
- With a `--denovo` panel, sites in weakly expressed regions are missing, so the number of comparable sites varies with the expression profile; `max_shared_sites` in `per_sample_qc.tsv` is the first indicator of how far a call can be trusted.
- The concordance threshold (default 0.88) must be tuned to the species' heterozygosity and the sequencing depth; inspect the within-unit concordance distribution before fixing it.

## Data availability and the worked examples

**This package contains no unpublished sample data.** The evaluation on the study's real data (tea leaf transcriptomes) is reported in the accompanying manuscript; its data will be released with the sequencing data.

A **fully synthetic** demo is included (`example/make_synthetic_demo.R`). It builds 12 samples in 4 units from scratch and **plants one reciprocal swap**, so the decision logic of `check` can be tested without any real data:

```bash
cd example
Rscript make_synthetic_demo.R
../bin/rnafp check --out demo_synth --meta demo_synth/meta.csv --id-col sample --unit-col unit
```

Expected: the two planted samples are called `SWAP` and the other 10 `OK` (no cascading false positives). The expected outputs are shipped in `example/expected_output/` for comparison.

## Citation

If the tool helps your work, please cite (manuscript submitted to GigaScience):

> Zhao J., Zhao F., Li Y., Zhao W., Yang L., Zhao F. Genotype fingerprints from tea transcriptomes reveal library-to-tree conflicts and their effects on exploratory expression results. Manuscript submitted to GigaScience.

Licence: MIT
