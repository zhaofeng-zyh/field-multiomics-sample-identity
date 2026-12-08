#!/usr/bin/env bash
# 2026-11-14 阶段 23（混杂 + 根际方差分量）单独重提：首次因 task31 里对旧登记值的断言而中止。
R="${DATA_DIR:-.}/project/_analysis/76_host_genetics_full_swap_20261114"; M="$R/mirror/_analysis"; L="$R/log"
PY=${PYTHON:-python3}; RS=/usr/bin/Rscript; B23="$M/23_P3_3.1_3.2_20260902"
step(){ name="$1"; shift; echo "[$(date +%T)] START $name" >> "$L/_steps23.txt"; ( "$@" ) > "$L/$name.log" 2>&1; rc=$?; echo "[$(date +%T)] END $name rc=$rc" >> "$L/_steps23.txt"; return $rc; }
cd "$B23" || exit 1
step 23_task31 $PY scripts/task31_gate34_multimetric.py && step 23_task32_build $PY scripts/task32_build_features.py && step 23_task32_varcomp_MAIN $RS scripts/task32_varcomp.R 40 500 MAIN && step 23_task32b $RS scripts/task32b_directREML.R 32 500 && step 23_task32c $RS scripts/task32c_sensK_drop.R && step 23_task32d $PY scripts/task32d_merge_final.py
echo "STAGE23 rc=$?" >> "$L/_steps23.txt"
