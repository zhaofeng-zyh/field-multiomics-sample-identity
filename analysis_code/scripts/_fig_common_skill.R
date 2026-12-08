# ── 图件重出 · 共用底座 ──
# 要点：配色 · 构图 · 期刊规格 · 真 Arial · 可复现性
suppressMessages({library(ggplot2); library(patchwork)})
set.seed(20260915)                                   # §4.1 固定 RNG

## §21 真 Arial（共享字体，经 fontconfig 注册）
FONT <- "Arial"
stopifnot(nrow(subset(systemfonts::system_fonts(), family == "Arial")) > 0)

## §13 Okabe-Ito（唯一能撑到 8 类的色盲安全色板）
PAL <- unname(grDevices::palette.colors(8, "Okabe-Ito"))   # §26.5：n 不取 9
PAL_SEQ  <- "cividis"                                       # 连续型，禁 jet/rainbow
PAL_DIV  <- "RdBu"                                          # §26.3 发散最优

## §16/§23 Nature 规格（mm）
W1 <- 85; W15 <- 136; W2 <- 170; HMAX <- 225   # 2026-12-08 GigaScience 规格
TXT <- 7 / ggplot2::.pt                # 宽/建议高上限
mm <- function(x) x/25.4

## §14.3 字号：正文 5–7 pt，panel 标签 8 pt（门禁对标签有例外但需人工确认）
th <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.text  = element_text(size = base, colour = "black"),
          axis.title = element_text(size = base),
          legend.text = element_text(size = base),
          legend.title = element_text(size = base),
          legend.key.size = unit(3, "mm"),
          legend.position = "bottom",                       # §14.2 单栏图例放底部
          plot.title = element_text(size = base, face = "bold"),
          plot.tag   = element_text(size = 8, face = "bold"),
          plot.margin = ggplot2::margin(1.8, 1.8, 1.8, 1.8, "mm"))   # §14.5 1.5–2 mm
}

## 统一落盘：矢量 PDF + 600 dpi PNG，宽度强制不超刊限
save_fig <- function(p, name, w = W2, h = 120, outdir) {
  stopifnot(w <= W2, h <= HMAX)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  probe <- file.path(outdir, paste0(".w", Sys.getpid()))
  if (!file.create(probe)) stop("FATAL 输出目录不可写: ", outdir); file.remove(probe)
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = mm(w), height = mm(h),
         units = "in", device = cairo_pdf)
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = mm(w), height = mm(h),
         units = "in", dpi = 600)
  cat(sprintf("[saved] %s  %.1f x %.1f mm\n", name, w, h))
}
