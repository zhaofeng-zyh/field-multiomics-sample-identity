#!/usr/bin/env python3
"""Negative and positive tests for `rnafp check` input validation (added in 0.1.1).
Builds a minimal synthetic gtcheck/per-sample-stats set (two units x three samples, one planted swap) in a
temporary directory and asserts exit codes and verdicts. Run: python3 tests/test_check_validation.py"""
import csv, itertools, os, subprocess, sys, tempfile
CHECK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin", "rnafp_check.py")
UNITS = {"a1": "u1", "a2": "u1", "a3": "u1", "b1": "u2", "b2": "u2", "b3": "u2"}
GENO = {"a1": 1, "a2": 1, "a3": 2, "b1": 2, "b2": 2, "b3": 1}          # a3 <-> b3 swapped
def build(d, meta_rows, header=("sample", "unit"), stats=True, stats_skip=(), extra_geno=None):
    geno = dict(GENO, **(extra_geno or {}))
    g = os.path.join(d, "geno"); os.makedirs(g, exist_ok=True)
    with open(os.path.join(g, "gtcheck.txt"), "w") as fh:
        for x, y in itertools.combinations(sorted(geno), 2):
            comp = 2000; match = 1990 if geno[x] == geno[y] else 1000
            fh.write(f"DCv2\t{x}\t{y}\t0\t0\t{comp}\t{match}\n")
    if stats:
        with open(os.path.join(g, "per_sample_stats.txt"), "w") as fh:
            for s in sorted(geno):
                if s in stats_skip: continue
                fh.write("\t".join(["PSC", "0", s, "800", "600", "500", "0", "0", "0", "0", "0", "0", "0", "100"]) + "\n")
    with open(os.path.join(d, "meta.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header); w.writerows(meta_rows)
def run(d):
    p = subprocess.run([sys.executable, CHECK, "--out", d, "--meta", os.path.join(d, "meta.csv"),
                        "--id-col", "sample", "--unit-col", "unit"], capture_output=True, text=True)
    v = {}
    q = os.path.join(d, "per_sample_qc.tsv")
    if p.returncode == 0 and os.path.exists(q):
        v = {r["sample"]: r["verdict"] for r in csv.DictReader(open(q), delimiter="\t")}
    return p.returncode, v
fails = []
def case(name, cond):
    print(("PASS " if cond else "FAIL ") + name); (None if cond else fails.append(name))
full = sorted(UNITS.items())
with tempfile.TemporaryDirectory() as d:
    build(d, full); rc, v = run(d)
    case("valid input: planted pair SWAP, others OK", rc == 0 and v.get("a3") == v.get("b3") == "SWAP"
         and all(v[s] == "OK" for s in ("a1", "a2", "b1", "b2")))
with tempfile.TemporaryDirectory() as d:
    build(d, full, header=("sample", "tree")); rc, v = run(d)
    case("missing --unit-col column -> non-zero exit", rc != 0)
with tempfile.TemporaryDirectory() as d:
    build(d, [r for r in full if r[0] != "a3"]); rc, v = run(d)
    case("sample absent from metadata -> NOID, never OK", rc == 0 and v.get("a3") == "NOID")
with tempfile.TemporaryDirectory() as d:
    build(d, [(s, "" if s == "b3" else u) for s, u in full]); rc, v = run(d)
    case("empty claimed unit -> NOID, never OK", rc == 0 and v.get("b3") == "NOID")
with tempfile.TemporaryDirectory() as d:
    build(d, full + [("a1", "u1")]); rc, v = run(d)
    case("duplicate sample ID -> non-zero exit", rc != 0)
with tempfile.TemporaryDirectory() as d:
    build(d, full, stats=False); rc, v = run(d)
    case("missing per_sample_stats.txt -> non-zero exit", rc != 0)
with tempfile.TemporaryDirectory() as d:
    build(d, full, stats_skip=("b1",)); rc, v = run(d)
    case("sample absent from call-rate stats -> LOWQC, never judged", rc == 0 and v.get("b1") == "LOWQC")
with tempfile.TemporaryDirectory() as d:
    # two QC-failing samples registered to u1 but carrying u2's genotype must not move u1's main cluster
    build(d, full + [("z1", "u1"), ("z2", "u1")], stats_skip=("z1", "z2"), extra_geno={"z1": 2, "z2": 2}); rc, v = run(d)
    case("QC-failing samples cannot change valid samples' verdicts", rc == 0 and v.get("z1") == v.get("z2") == "LOWQC"
         and v.get("a3") == v.get("b3") == "SWAP" and all(v[s] == "OK" for s in ("a1", "a2", "b1", "b2")))
print(f"{8 - len(fails)}/8 passed"); sys.exit(1 if fails else 0)
