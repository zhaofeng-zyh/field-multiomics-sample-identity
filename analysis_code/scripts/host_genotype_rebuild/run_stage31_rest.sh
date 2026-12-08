#!/usr/bin/env bash
# 2026-11-14 阶段 31 其余步骤与 E2 P3 重提。s1 的基线门在原始运行中同样判 FAIL（原 out/ 下有 STOP_BASELINE_FAIL 标记），其后各步当时照常运行，这里照此继续。
R="${DATA_DIR:-.}/project/_analysis/76_host_genetics_full_swap_20261114"; M="$R/mirror/_analysis"; L="$R/log"; RS=/usr/bin/Rscript
step(){ name="$1"; shift; echo "[$(date +%T)] START $name" >> "$L/_steps31.txt"; ( "$@" ) > "$L/$name.log" 2>&1; rc=$?; echo "[$(date +%T)] END $name rc=$rc" >> "$L/_steps31.txt"; return $rc; }
# v2：P3 检验是单核任务，放到后台与设计模拟并行（首版串行时它占住了整个作业，已终止重提）
( cd "$M/40_E2_test_20260904" && step 40_e2_p3 env P3_REPS=100 $RS e2_p3_test.R ) &
cd "$M/31_design_requirement_sim_20260904" || exit 1
step 31_s1b $RS scripts/s1b_arm_diagnosis.R 32 500; step 31_s2 $RS scripts/s2_q1_gardens.R 16 500 500; step 31_s3 $RS scripts/s3_q2_shared.R 24 500 500; step 31_s4 $RS scripts/s4_q3_power.R 40 300; step 31_s5 $RS scripts/s5_figure_data.R
wait
echo STAGE31_DONE >> "$L/_steps31.txt"
