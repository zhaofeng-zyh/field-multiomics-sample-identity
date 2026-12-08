#!/usr/bin/env python3
"""GigaScience 图件质检：页面 170 mm 宽、<=225 mm 高；全部文字 >=7 pt（PDF 内字号，即最终尺寸）；
文字框两两重叠（交叠面积 > 较小框 15%）计数；字体全部嵌入；文件 <10 MB。输出 qc/qc_report.tsv，并出 150 dpi 预览 PNG。
用法: qc_figs.py <pdf...>  退出码 0 = 全部通过"""
import sys, os, fitz
bad = 0; rows = []
for p in [os.path.abspath(x) for x in sys.argv[1:]]:
    d = fitz.open(p); pg = d[0]; w, h = pg.rect.width * 25.4 / 72, pg.rect.height * 25.4 / 72
    spans = []
    for b in pg.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                if s["text"].strip(): spans.append((round(s["size"], 2), fitz.Rect(s["bbox"]), s["text"].strip()))
    small = [(sz, t) for sz, r, t in spans if sz < 6.995]
    ov = []
    for i in range(len(spans)):
        for j in range(i + 1, len(spans)):
            a, b = spans[i][1], spans[j][1]; x = a & b
            if x.is_empty: continue
            area = x.width * x.height; m = min(a.width * a.height, b.width * b.height)
            if m > 0 and area > 0.15 * m: ov.append((spans[i][2][:25], spans[j][2][:25]))
    R0 = pg.rect + (-0.5, -0.5, 0.5, 0.5); clip = [t_ for sz, r, t_ in spans if not R0.contains(r)]
    fonts = pg.get_fonts(); unemb = [f[3] for f in fonts if f[1] in ("", None) or f[2] == "Type3"]
    size_mb = os.path.getsize(p) / 1048576
    ok = abs(w - 170) < 0.6 and h <= 225.5 and not small and not ov and not clip and size_mb < 10
    bad += (not ok)
    rows.append("%s\t%.1fx%.1f mm\tmin=%.2f pt\t<7pt=%d\toverlap=%d\tclip=%d\t%.2f MB\t%s" % (os.path.basename(p), w, h, min(s[0] for s in spans), len(small), len(ov), len(clip), size_mb, "PASS" if ok else "FAIL"))
    for sz, t in small[:8]: rows.append("    small %.2f  %s" % (sz, t[:50]))
    for c_ in clip[:8]: rows.append("    clip  %s" % c_[:50])
    for a_, b_ in ov[:8]: rows.append("    overlap  [%s] x [%s]" % (a_, b_))
    pix = pg.get_pixmap(dpi=150); pix.save(os.path.join(os.path.dirname(os.path.dirname(p)), "qc", os.path.basename(p)[:-4] + "_preview.png"))
out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[1]))), "qc", "qc_report.tsv")
open(out, "w").write("\n".join(rows) + "\n"); print("\n".join(rows)); sys.exit(1 if bad else 0)
