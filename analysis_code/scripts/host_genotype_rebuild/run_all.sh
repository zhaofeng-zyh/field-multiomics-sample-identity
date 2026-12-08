#!/usr/bin/env bash
# 2026-11-14 宿主遗传四节按三处更正重跑（在镜像目录内；原分析目录不动）。调用命令与参数取自各步上次的作业记录。
R="${DATA_DIR:-.}/project/_analysis/76_host_genetics_full_swap_20261114"; M="$R/mirror/_analysis"; L="$R/log"; mkdir -p "$L"
PY=${PYTHON:-python3}; RS=/usr/bin/Rscript
B23="$M/23_P3_3.1_3.2_20260902"; B24="$M/24_P4_4.1_4.2_20260902"; B26="$M/26_permutation_extension_20260903"; B31="$M/31_design_requirement_sim_20260904"; B40="$M/40_E2_test_20260904"
step(){ name="$1"; shift; echo "[$(date +%T)] START $name" >> "$L/_steps.txt"; ( "$@" ) > "$L/$name.log" 2>&1; rc=$?; echo "[$(date +%T)] END $name rc=$rc" >> "$L/_steps.txt"; return $rc; }
stage23(){ cd "$B23" || return 1
  step 23_task31 $PY scripts/task31_gate34_multimetric.py || return 1
  step 23_task32_build $PY scripts/task32_build_features.py || return 1
  step 23_task32_varcomp $RS scripts/task32_varcomp.R 40 500 || return 1
  step 23_task32_varcomp_MAIN $RS scripts/task32_varcomp.R 40 500 MAIN || return 1
  step 23_task32b $RS scripts/task32b_directREML.R 32 500 || return 1
  step 23_task32c $RS scripts/task32c_sensK_drop.R || return 1
  step 23_task32d $PY scripts/task32d_merge_final.py || return 1; }
stage24(){ cd "$M" || return 1; B=24_P4_4.1_4.2_20260902
  step 24_p41_prep $PY $B24/scripts/p41_prep.py || return 1
  step 24_p41_cv $RS $B24/scripts/p41_cv.R 8 main28,bl12_29,dropN23,pseudo28 12000 2000 || return 1
  step 24_p41_e1 $RS $B24/scripts/p41_e1_commonfolds.R main28,bl12_29,dropN23,pseudo28 || return 1
  step 24_p42_build bash -c "set -e; S=$B24/scripts/p42_build_features.py; $PY \$S --zero pc --dist aitchison --dropn 0 --tag A2_pc; $PY \$S --zero mr --dist bc --dropn 0 --tag A3_bc; $PY \$S --zero mr --dist aitchison --dropn 1 --tag A4_dropN_mr; $PY \$S --zero pc --dist aitchison --dropn 1 --tag A5_dropN_pc; $PY \$S --zero mr --dist bc --dropn 1 --tag A6_dropN_bc" || return 1
  step 24_p42_varcomp_MAINCHECK $RS $B24/scripts/p42_varcomp.R $B23/out/features_90.tsv $B23/out/features_meta.tsv $B23/out/design90_with_batch.tsv $B24/out/p42/varcomp_MAINCHECK.tsv 31000000 8 10 || return 1
  step 24_p42_varcomp_tags bash -c "set -e; for t in A2_pc:32000000 A3_bc:33000000 A4_dropN_mr:34000000 A5_dropN_pc:35000000 A6_dropN_bc:36000000; do tag=\${t%%:*}; off=\${t##*:}; $RS $B24/scripts/p42_varcomp.R $B24/out/p42/features_\$tag.tsv $B24/out/p42/features_meta_\$tag.tsv $B24/out/p42/design_\$tag.tsv $B24/out/p42/varcomp_\$tag.tsv \$off 24 500; done" || return 1
  step 24_p42_summary $PY $B24/scripts/p42_summary.py || return 1; }
stage26(){ cd "$B26" || return 1; mkdir -p "$M/32_MG2_v05_closure_20260904/out/perm200_C3_rerun"
  step 26_perm200 env PERM200_OUT="$M/32_MG2_v05_closure_20260904/out/perm200_C3_rerun" $RS perm200.R || return 1; }
stage31(){ cd "$B31" || return 1
  step 31_s1 $RS scripts/s1_baseline.R 24 500 500 || return 1
  step 31_s1b $RS scripts/s1b_arm_diagnosis.R 32 500 || return 1
  step 31_s2 $RS scripts/s2_q1_gardens.R 16 500 500 || return 1
  step 31_s3 $RS scripts/s3_q2_shared.R 24 500 500 || return 1
  step 31_s4 $RS scripts/s4_q3_power.R 40 300 || return 1
  step 31_s5 $RS scripts/s5_figure_data.R || return 1; }
stage40(){ cd "$B40" || return 1
  step 40_e2_p1 $RS e2_p1_test.R
  step 40_e2_p3 env P3_REPS=100 $RS e2_p3_test.R; }
for s in stage23 stage24 stage26 stage31 stage40; do $s; echo "[$(date +%T)] STAGE $s rc=$?" >> "$L/_steps.txt"; done
echo ALL_DONE >> "$L/_steps.txt"
