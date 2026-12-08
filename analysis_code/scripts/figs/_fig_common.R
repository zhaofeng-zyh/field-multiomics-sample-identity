#!/usr/bin/env Rscript
# =============================================================================
# M1 稿件 Fig.1-4 共用装载与配色 (English figure labels)
#   - 原则：只用真实数据: 本文件不生成任何模拟数据; 所有数值现算。
#       随包的 example_data_SYNTHETIC/ 是【合成算例】, 只用于证明代码可端到端运行,
#       其任何输出都不得用于任何科学结论 (见 INPUT_CONTRACT.md 第五节)。
#   - 原则：发表级作图: 矢量 PDF + 300dpi PNG, R 专业工具
#   - 原则：产物写入持久目录, 不写系统临时目录
#   - POLICY_QUOTE_ONLY / DO_NOT_RENDER (措辞上限):
#       禁止在稿件正文、图题、表注、输出文本中使用该表述 —— "DNA confirmed" / "DNA-arbitrated"。
#       本行仅为引述禁令条文, 不是主张; 扫描应列为 policy quote in source comments, 不计入违规命中。
#
# 【2026-09-02 修改说明 (T-2)】本文件原先把 7 个输入写成原始机器上的绝对路径,
#   外部复现者拿到包后第一次读文件即 "cannot open file"。现改为可配置解析:
#       ① 逐项环境变量 (TEA_FROZEN / TEA_GTCHECK / ...)
#       ② 同目录 figure_inputs.conf 的 key=path 行
#       ③ 输入根目录 TEA_INPUT_ROOT (或 conf 里的 input_root) + 规范文件名
#       ④ 内置默认: 包内 example_data_SYNTHETIC/ 合成算例
#   除路径解析与输入体检外, 本文件的装载逻辑、配色、theme、函数体全部逐字未改;
#   已用真实输入 A/B 复跑验证四张图 PNG 逐字节一致 (证据见 receipt)。
#   输入字段契约见同目录 INPUT_CONTRACT.md。
# =============================================================================
suppressMessages({library(ggplot2)})
## ---- 2026-09-23 终版重出：真 Arial，经 fontconfig，禁 showtext ----
FONT <- "Arial"
local({ fm <- system2("fc-match", "Arial", stdout = TRUE)
  if (!any(grepl("Arial", fm, fixed = TRUE))) stop("fontconfig 未解析到真 Arial: ", fm) })
NC_MAX_W_MM <- 170; NC_MAX_H_MM <- 225   # 2026-12-08 GigaScience: 整栏 170 mm、高 <=225 mm、文字 >=7 pt
TXT <- 7 / ggplot2::.pt   # geom_text/annotate 的 7 pt（mm 单位）

## ---- 本文件所在目录 (被 source 时 HERE 已由调用脚本定义; 否则自解析) ----
.fig_dir <- local({
  if (exists("HERE", inherits = TRUE) && nzchar(get("HERE", inherits = TRUE))) return(get("HERE", inherits = TRUE))
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], mustWork = FALSE)) else getwd()
})
.pkg_dir <- normalizePath(file.path(.fig_dir, "..", ".."), mustWork = FALSE)

## ---- 输入解析 (唯一事实来源) --------------------------------------------
## 规范文件名: 与 INPUT_CONTRACT.md 第二列一一对应, 用于「输入根 + 文件名」模式。
.FNAME <- c(frozen  = "frozen_map.csv",
            gtcheck = "gtcheck.txt",
            fpqc    = "per_sample_QC.csv",
            align   = "align_summary.tsv",
            counts  = "counts_all_leaf_and_root.txt",
            bridge  = "vendor_id_bridge.csv",
            pa      = "pa_result.json")
.ENVV  <- c(frozen = "TEA_FROZEN", gtcheck = "TEA_GTCHECK", fpqc = "TEA_FPQC",
            align  = "TEA_ALIGN",  counts  = "TEA_COUNTS",  bridge = "TEA_BRIDGE",
            pa     = "TEA_PA")

.conf <- local({
  f <- file.path(.fig_dir, "figure_inputs.conf")
  if (!file.exists(f)) return(list())
  ln <- readLines(f, warn = FALSE)
  ln <- trimws(ln[nzchar(trimws(ln)) & !grepl("^\\s*#", ln)])
  kv <- regmatches(ln, regexpr("^[A-Za-z_][A-Za-z0-9_]*\\s*=", ln))
  if (!length(kv)) return(list())
  keys <- trimws(sub("=$", "", kv))
  vals <- trimws(sub("^[A-Za-z_][A-Za-z0-9_]*\\s*=", "", ln[nzchar(kv)]))
  setNames(as.list(vals), keys)
})

.input_root <- local({
  v <- Sys.getenv("TEA_INPUT_ROOT", unset = "")
  if (!nzchar(v) && !is.null(.conf$input_root)) v <- .conf$input_root
  if (!nzchar(v)) v <- file.path(.pkg_dir, "example_data_SYNTHETIC")
  v
})

.resolve <- function(key) {
  v <- Sys.getenv(.ENVV[[key]], unset = "")
  if (nzchar(v)) return(v)
  if (!is.null(.conf[[key]]) && nzchar(.conf[[key]])) return(.conf[[key]])
  file.path(.input_root, .FNAME[[key]])
}

P <- list(frozen  = .resolve("frozen"),
          gtcheck = .resolve("gtcheck"),
          fpqc    = .resolve("fpqc"),
          align   = .resolve("align"),
          counts  = .resolve("counts"),
          bridge  = .resolve("bridge"),
          pa      = .resolve("pa"))

## ---- 合成算例标识 (2026-09-02 W-6 修复: 检测扩到全部七个输入之并集) ----
## 原实现只看 dirname(P$frozen): 若用户把 TEA_FROZEN 指向真实文件而其余输入落回合成默认,
## 会得到「非合成模式」标签下的混合输入输出。现改为: 任一输入所在目录含标记文件即判定合成
## (fail-safe 方向: 混入任何合成输入的运行都必须带合成标签)。
SYNTHETIC_MODE <- any(vapply(P, function(pp)
  file.exists(file.path(dirname(pp), ".SYNTHETIC_EXAMPLE")), logical(1)))

## ---- 输入体检: 缺文件时一次性报全, 不要等第一次 read 才 cannot open file ----
if (!nzchar(Sys.getenv("TEA_SKIP_INPUT_CHECK", unset = ""))) {
  miss <- names(P)[!vapply(P, file.exists, logical(1))]
  if (length(miss)) {
    stop(sprintf(paste0(
      "\n[输入缺失] 下列 %d 个输入不存在, 无法出图:\n%s\n",
      "  已解析到的输入根: %s\n",
      "  请按以下任一方式提供 (优先级由高到低):\n",
      "    1) 逐项环境变量: %s\n",
      "    2) 在 %s 写 key=path\n",
      "    3) 设 TEA_INPUT_ROOT 指向含规范文件名的目录\n",
      "    4) 不设任何变量时默认使用包内合成算例 example_data_SYNTHETIC/\n",
      "  字段与格式契约见 %s\n",
      "  (如确认某输入本次不需要, 可设 TEA_SKIP_INPUT_CHECK=1 跳过本体检)"),
      length(miss),
      paste(sprintf("    - %-8s %s -> %s", miss, .ENVV[miss], unlist(P[miss])), collapse = "\n"),
      .input_root,
      paste(.ENVV[miss], collapse = ", "),
      file.path(.fig_dir, "figure_inputs.conf"),
      file.path(.fig_dir, "INPUT_CONTRACT.md")), call. = FALSE)
  }
}

## ---- 输出目录 ----
OUT <- local({
  v <- Sys.getenv("TEA_FIG_OUT", unset = "")
  if (!nzchar(v) && !is.null(.conf$out)) v <- .conf$out
  if (!nzchar(v)) v <- file.path(.pkg_dir, if (SYNTHETIC_MODE) "figs_out_SYNTHETIC" else "figs_out")
  v
})
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

if (SYNTHETIC_MODE) {
  msg <- paste0(
    "==========================================================================\n",
    "  合成算例模式 / SYNTHETIC EXAMPLE MODE\n",
    "  输入来自 example_data_SYNTHETIC/, 这些数值是随机生成的, 不是实测数据。\n",
    "  Inputs are SYNTHETIC. The figures produced here are NOT the paper's\n",
    "  figures and MUST NOT be used for any scientific claim.\n",
    "  It only demonstrates that the code runs end to end.\n",
    "  输出目录 / output dir: ", OUT, "\n",
    "==========================================================================\n")
  cat(msg)
  writeLines(c(msg, "生成时间 / generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
             file.path(OUT, "_SYNTHETIC_OUTPUT_请勿用于任何科学结论.txt"))
}
## ---- 统一配色 (全 4 图共用) ----
PAL_TYPE   <- c(`Ancient-tree` = "#1B7837", `Cultivated` = "#762A83")
PAL_GARDEN <- c(Bangwai   = "#1B7837", Kunlushan = "#5AAE61", Jingmai   = "#A6DBA0",
                Zuxiang   = "#762A83", Niuluohe  = "#9970AB", `Tea Expo`= "#C2A5CF")
PAL_STATE  <- c(Concordant = "#4393C3", Discordant = "#B2182B", Undecided = "#F4A582")
COL_HL     <- "#B2182B"   # 高亮 (身份冲突样本)
COL_GREY   <- "#9AA5B1"
COL_ACC    <- "#2166AC"   # 强调 (统计量/观测值)
COL_MUTED  <- "grey35"

GARDEN_EN <- c(邦崴 = "Bangwai", 困鹿山 = "Kunlushan", 景迈 = "Jingmai",
               祖祥 = "Zuxiang", 牛洛河 = "Niuluohe", 茶博园 = "Tea Expo")
TYPE_EN   <- c(古树 = "Ancient-tree", 栽培型 = "Cultivated")
GARDEN_ORD <- c("Bangwai", "Kunlushan", "Jingmai", "Zuxiang", "Niuluohe", "Tea Expo")

## ---- 统一 theme ----
theme_pub <- function(base_size = 7) {   # 2026-09-23: 正文字号 5–7 pt（原 base 8、标题 9.5 pt 超上限）
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size, hjust = 0,
                                   margin = margin(b = 2)),
      plot.subtitle = element_text(size = base_size, colour = COL_MUTED,
                                   margin = margin(b = 4), lineheight = 1.1),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size, colour = "grey20"),
      legend.title  = element_text(size = base_size),
      legend.text   = element_text(size = base_size),
      legend.key.size = unit(8, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      strip.background  = element_rect(fill = "grey95", colour = NA),
      strip.text    = element_text(face = "bold", size = base_size),
      plot.margin   = margin(5, 6, 4, 5)
    )
}

## ---- 冻结表 -> 90 叶样本身份 ----
load_meta90 <- function() {
  m <- read.csv(P$frozen, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  leaf <- m[m$组学 == "转录组" & m$组织 == "叶", ]
  stopifnot("叶转录组样本应为 91" = nrow(leaf) == 91)
  d <- data.frame(
    sample  = leaf$原始样本ID,
    garden  = unname(GARDEN_EN[leaf$园]),
    type    = unname(TYPE_EN[leaf$类型]),
    tree_registered = leaf$第一手田间树_20260716,
    tree_revised    = ifelse(nzchar(leaf$修正树号_DNA_20260718),
                             sub("\\(.*$", "", leaf$修正树号_DNA_20260718),
                             leaf$第一手田间树_20260716),
    included = leaf$纳排状态 == "纳入",
    stringsAsFactors = FALSE
  )
  d$garden <- factor(d$garden, levels = GARDEN_ORD)
  stopifnot("纳入叶样本应为 90" = sum(d$included) == 90)
  stopifnot("被排除的应恰为 BL12" = identical(d$sample[!d$included], "BL12"))
  d
}

## ---- 华大交付名 -> 采样编号 (景迈 R2306 桥接; gtcheck/counts 中 7 个叶样用交付名) ----
bridge_map <- function() {
  brg <- read.csv(P$bridge, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  setNames(brg$原始采样编号, brg$华大交付名)
}

## ---- gtcheck -> 逐对 discordance = 1 - nMatch / nSitesCompared ----
load_gtcheck <- function() {
  g  <- readLines(P$gtcheck, warn = FALSE)
  g  <- g[startsWith(g, "DCv2\t")]
  pp <- do.call(rbind, strsplit(g, "\t", fixed = TRUE))
  r2m <- bridge_map()
  rn  <- function(v) ifelse(v %in% names(r2m), r2m[v], v)
  data.frame(
    a      = rn(pp[, 2]), b = rn(pp[, 3]),
    nsites = as.numeric(pp[, 6]),
    nmatch = as.numeric(pp[, 7]),
    disc   = 1 - as.numeric(pp[, 7]) / as.numeric(pp[, 6]),
    stringsAsFactors = FALSE
  )
}

## ---- 对称距离矩阵 ----
disc_matrix <- function(gt, ids) {
  M <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  diag(M) <- 0
  idx <- match(gt$a, ids); jdx <- match(gt$b, ids)
  ok  <- !is.na(idx) & !is.na(jdx)
  M[cbind(idx[ok], jdx[ok])] <- gt$disc[ok]
  M[cbind(jdx[ok], idx[ok])] <- gt$disc[ok]
  M
}

## ---- 最小共享位点矩阵 (有效性门槛核查) ----
nsite_matrix <- function(gt, ids) {
  M <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  diag(M) <- Inf
  idx <- match(gt$a, ids); jdx <- match(gt$b, ids)
  ok  <- !is.na(idx) & !is.na(jdx)
  M[cbind(idx[ok], jdx[ok])] <- gt$nsites[ok]
  M[cbind(jdx[ok], idx[ok])] <- gt$nsites[ok]
  M
}

## ---- 出图落盘 + 自检 ----
save_fig <- function(plot, stem, width, height) {
  pdf_f <- file.path(OUT, paste0(stem, ".pdf"))
  png_f <- file.path(OUT, paste0(stem, ".png"))
  stopifnot("宽度超 GigaScience 整栏 170 mm" = width * 25.4 <= NC_MAX_W_MM + 1e-6,
            "高度超 GigaScience 上限 225 mm" = height * 25.4 <= NC_MAX_H_MM + 1e-6)
  ggplot2::ggsave(pdf_f, plot, width = width, height = height, device = cairo_pdf, family = FONT)
  ggplot2::ggsave(png_f, plot, width = width, height = height, dpi = 600, device = function(filename, width, height, ...) grDevices::png(filename, width = width, height = height, units = "in", res = 600, type = "cairo", family = FONT))
  cat(sprintf("[saved] %s  %.0f KB\n", pdf_f, file.size(pdf_f) / 1024))
  cat(sprintf("[saved] %s  %.0f KB  (%.0f x %.0f px @600dpi)\n",
              png_f, file.size(png_f) / 1024, width * 600, height * 600))
  invisible(c(pdf_f, png_f))
}
