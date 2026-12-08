#!/usr/bin/env bash
# 2026-11-14 阶段 23（混杂 + 根际方差分量）单独重提：首次因 task31 里对旧登记值的断言而中止。
# 备用节点版：镜像副本在 ${DATA_DIR:-.}/scratch（该节点上原数据目录只读）；核数参数 40、32 改为 16（该机 24 线程，已有 10 核被其他作业预留）。随机种子按特征序号设定，与核数无关。
R="${DATA_DIR:-.}/scratch/tea_multiomics/76_stage23"; M="$R/mirror/_analysis"; L="$R/log"
PY=${PYTHON:-python3}; RS=/usr/bin/Rscript; B23="$M/23_P3_3.1_3.2_20260902"
step(){ name="$1"; shift; echo "[$(date +%T)] START $name" >> "$L/_steps23.txt"; ( "$@" ) > "$L/$name.log" 2>&1; rc=$?; echo "[$(date +%T)] END $name rc=$rc" >> "$L/_steps23.txt"; return $rc; }
cd "$B23" || exit 1
step 23_task31 $PY scripts/task31_gate34_multimetric.py && step 23_task32_build $PY scripts/task32_build_features.py && step 23_task32_varcomp_MAIN $RS scripts/task32_varcomp.R 16 500 MAIN && step 23_task32b $RS scripts/task32b_directREML.R 16 500 && step 23_task32c $RS scripts/task32c_sensK_drop.R && step 23_task32d $PY scripts/task32d_merge_final.py
echo "STAGE23 rc=$?" >> "$L/_steps23.txt"
