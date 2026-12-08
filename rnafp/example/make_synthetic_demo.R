#!/usr/bin/env Rscript
# ============================================================================
# Generates FULLY SYNTHETIC demo data to test the decision logic of rnafp check without touching any real data.
# Why: the real worked example uses unpublished sample IDs and field-tree assignments, which are not public before publication.
# This script builds 12 samples / 4 "units" (3 replicates each) from scratch and PLANTS ONE RECIPROCAL SWAP,
# to test that check (1) calls the two swapped samples SWAP and (2) leaves the others OK (no cascading false positives).
# Usage: Rscript make_synthetic_demo.R && ../bin/rnafp check --out demo_synth \
#         --meta demo_synth/meta.csv --id-col sample --unit-col unit
# ============================================================================
set.seed(42)
D <- "demo_synth"; dir.create(file.path(D,"geno"), recursive=TRUE, showWarnings=FALSE)
units <- paste0("unit", 1:4)
samples <- unlist(lapply(units, function(u) paste0(u, "_r", 1:3)))
truth <- setNames(rep(units, each=3), samples)      # true assignment
claim <- truth
# planted swap: the CLAIMED units of unit1_r3 and unit2_r3 are exchanged -> check should call SWAP
claim["unit1_r3"] <- "unit2"; claim["unit2_r3"] <- "unit1"

write.csv(data.frame(sample=samples, unit=unname(claim)),
          file.path(D,"meta.csv"), row.names=FALSE, quote=FALSE)

# synthetic gtcheck: samples of the same TRUE unit concord highly (~0.98), different units low (~0.66)
lines <- c("# synthetic data, not real sequencing results")
for(i in 1:(length(samples)-1)) for(j in (i+1):length(samples)){
  a <- samples[i]; b <- samples[j]
  same <- truth[a] == truth[b]
  n <- 3000L
  conc <- if(same) runif(1,.975,.985) else runif(1,.650,.680)
  lines <- c(lines, sprintf("DCv2\t%s\t%s\t%.4e\t0\t%d\t%d", a, b, (1-conc)*n, n, round(conc*n)))
}
writeLines(lines, file.path(D,"geno","gtcheck.txt"))
# synthetic per-sample stats (PSC lines: call-rate used for the LOWQC decision)
ps <- c("# PSC\t[2]id\t[3]sample\t[4]nRefHom\t[5]nNonRefHom\t[6]nHets\t[7..]\t...\t[14]nMissing")
for(s in samples) ps <- c(ps, sprintf("PSC\t0\t%s\t1500\t900\t600\t0\t0\t0\t0\t0\t0\t0\t30", s))
writeLines(ps, file.path(D,"geno","per_sample_stats.txt"))

cat("synthetic demo data written to", D, "\n")
cat("planted swap: unit1_r3 <-> unit2_r3\n")
cat("expected: these two samples called SWAP, the other 10 OK (no cascading false positives)\n")
cat("run: ../bin/rnafp check --out", D, "--meta", file.path(D,"meta.csv"), "--id-col sample --unit-col unit\n")
