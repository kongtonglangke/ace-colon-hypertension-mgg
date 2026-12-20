# -*- coding: utf-8 -*-
"""MGG-compliant redraw of the ACE v27 figure set.

Removes every in-figure title, subtitle and caption-style footnote (MGG forbids
titles/legends inside artwork). Necessary interpretation is folded into axis
labels and legends. Data, scales, colours and layout are otherwise identical to
the audited original ACE_v27_figures.py.

Outputs per figure: vector EPS + PDF (matplotlib) or PDF (reportlab), plus a
600-dpi PNG/TIFF rasterised from the vector PDF with PyMuPDF.
"""
from pathlib import Path
import csv
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import pymupdf as fitz
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
TABLES = HERE / "tables"
HIST = HERE / "historical_controls" / "AGT_REN_internal_controls.csv"
RAW = HERE / "raw"          # full-size vector PDF + 600-dpi PNG/TIFF
EMBED = HERE / "embed"      # compact PNG for docx embedding
for d in (RAW, EMBED):
    d.mkdir(parents=True, exist_ok=True)

NAVY = "#163449"
MUTED = "#536977"
TEAL = "#007A73"
RUST = "#B8491A"
BLUE = "#36579C"
PALE = "#EAF1F3"
GRID = "#D6E1E6"
MISSING = "#F1F3F4"
LINE = "#98A8B0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.labelsize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 160,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def rasterize(pdf_path, stem, dpi=600):
    doc = fitz.open(str(pdf_path))
    pix = doc[0].get_pixmap(dpi=dpi)
    pix.save(str(RAW / f"{stem}.png"))
    # TIFF (RGB) for halftone/combination submission
    from PIL import Image
    im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    im.save(str(RAW / f"{stem}.tif"), dpi=(dpi, dpi))
    doc.close()
    return pix.width, pix.height


def save_mpl(fig, stem, embed_width_cm=15.8, embed_dpi=200):
    fig.savefig(RAW / f"{stem}.eps", bbox_inches="tight", facecolor="white")
    fig.savefig(RAW / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    w, h = rasterize(RAW / f"{stem}.pdf", stem, dpi=600)
    # compact embedding raster
    doc = fitz.open(str(RAW / f"{stem}.pdf"))
    zoom = embed_dpi / 72.0
    pix = doc[0].get_pixmap(matrix=fitz.Matrix(zoom, zoom))
    pix.save(str(EMBED / f"{stem}.png"))
    doc.close()
    print(f"[mpl] {stem}: raw {w}x{h}px @600dpi, eps+pdf+tif+png, embed {pix.width}x{pix.height}")


# ----------------------------------------------------------------------------
# ReportLab figures: Figure 1 and Figure 4 (titles/subtitles/captions removed,
# content shifted up; axis labels and legends retained).
# ----------------------------------------------------------------------------
def reportlab_figures():
    rows = list(csv.DictReader(open(TABLES / "matched_variants.csv", encoding="utf-8-sig")))
    audit = list(csv.DictReader(open(TABLES / "variant_coverage_audit.csv", encoding="utf-8-sig")))
    navy, muted, teal, rust, grey, violet = "#163449", "#536977", "#006F69", "#B8491A", "#D6E1E6", "#36579C"
    SHIFT = 48  # remove the ~56pt title block, keep a small top margin

    def new(name, w, h):
        c = rl_canvas.Canvas(str(RAW / (name + ".pdf")), pagesize=(w, h))
        c.setTitle(name.replace("_", " "))
        return c, h

    def label(c, H, x, y, s, z=10, col=navy, bold=False, align="left"):
        c.setFillColor(HexColor(col))
        c.setFont("Helvetica-Bold" if bold else "Helvetica", z)
        {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[align](x, H - y, s)

    def ln(c, H, x, y, a, b, col=grey, w=0.65):
        c.setStrokeColor(HexColor(col)); c.setLineWidth(w); c.line(x, H - y, a, H - b)

    def dot(c, H, x, y, col, r):
        c.setFillColor(HexColor(col)); c.circle(x, H - y, r, fill=1, stroke=0)

    # ---------------- Figure 1 ----------------
    c, H = new("Fig1", 604, 492 - SHIFT)
    X = lambda v: 154 + (float(v) - 63400000) * 425 / 150000
    for key, desc, sub, m, k in [("Colon_Transverse", "GTEx", "Transverse colon", 25, 0),
                                 ("BarcUVa", "BarcUVa-Seq", "Colonic mucosa", 140, 1),
                                 ("FinnGen", "FinnGen R12", "Hypertension", 15, 2),
                                 ("UKB_HTN", "Pan-UK Biobank", "Essential hypertension", 11, 3)]:
        top = 70 + 91 * k - SHIFT; floor = top + 74
        ln(c, H, 154, floor, 579, floor); ln(c, H, 154, top, 154, floor)
        label(c, H, 17, top + 29, desc, 10.9, navy, True); label(c, H, 17, top + 43, sub, 9.5, muted)
        for val in [0, m / 2, m]:
            y = floor - val / m * 74
            if val: ln(c, H, 154, y, 579, y, grey, .4)
            label(c, H, 147, y + 3, str("%g" % val), 8.4, muted, False, "right")
        for i in [63400000, 63450000, 63500000, 63550000]:
            x = X(i); ln(c, H, x, floor, x, floor + 3, muted)
            if k == 3: label(c, H, x, floor + 15, "%.2f" % (i / 1e6), 9, muted, False, "center")
        c.setDash([2, 2]); ln(c, H, X(63476980), top, X(63476980), floor, "#006F69", .65); c.setDash([])
        for r in sorted(rows, key=lambda v: v["rsid"] in ["rs4292", "rs4298"]):
            val = -math.log10(float(r[key + "_p"]))
            assert val < m
            dot(c, H, X(r["pos"]), floor - 74 * val / m, {"rs4292": "#006F69", "rs4298": rust}.get(r["rsid"], "#869FAD"),
                3.05 if r["rsid"] in ["rs4292", "rs4298"] else 1.55)
    # axis label carries the scale definition (was a caption footnote)
    label(c, H, 364, 453 - SHIFT, "Position (Mb, GRCh38); vertical axes show -log10(reported P)", 9.6, navy, False, "center")
    dot(c, H, 22, 474 - SHIFT, "#006F69", 3); label(c, H, 30, 477 - SHIFT, "rs4292", 9.5)
    dot(c, H, 101, 474 - SHIFT, rust, 3); label(c, H, 109, 477 - SHIFT, "rs4298", 9.5)
    c.showPage(); c.save()

    # ---------------- Figure 4 ----------------
    c, H = new("Fig4", 604, 335 - SHIFT)
    groups = [("UKB_HTN", "Hypertension", "#006F69"), ("UKB_SBP", "Systolic pressure", violet), ("UKB_DBP", "Diastolic pressure", rust)]
    for j, (v, t, color) in enumerate(groups):
        x = 23 + j * 158
        dot(c, H, x, 64 - SHIFT, color, 3.6); label(c, H, x + 9, 67 - SHIFT, t, 9.7, color, True)
    X = lambda v: 215 + v * 341
    for u in [0, .2, .4, .6, .8, 1]:
        x = X(u); ln(c, H, x, 85 - SHIFT, x, 266 - SHIFT); label(c, H, x, 281 - SHIFT, "%.1f" % u, 9, muted, False, "center")
    panels = [("full", "All 226 matched variants", "Available for this comparison"),
              ("remove_top", "Remove rs77003065", "225 variants retained"),
              ("remove_top5", "Remove five leading DBP variants", "221 variants retained"),
              ("core", "Restrict to the common panel", "165 variants across all sources"),
              ("core_plus_top5", "Restore the five variants", "170 variants in this sensitivity test")]
    for k, (panel, title, sub) in enumerate(panels):
        y = 101 + 37 * k - SHIFT
        label(c, H, 17, y - 2, title, 10, navy, True); label(c, H, 17, y + 10, sub, 8.7, muted)
        ln(c, H, X(0), y, X(1), y, grey, .5)
        for j, (v, t, color) in enumerate(groups):
            a = float(next(r["PP4"] for r in audit if r["outcome"] == v and r["panel"] == panel))
            x = X(a); dy = (-9 if j == 0 else 2 if j == 1 else 11)
            dot(c, H, x, y + dy, color, 3); label(c, H, x + 6, y + dy + 2.65, "%.3f" % a, 8.4, color, True)
    label(c, H, 385, 299 - SHIFT, "Posterior probability of a shared variant (PP4)", 10, navy, False, "center")
    c.showPage(); c.save()

    for stem in ["Fig1", "Fig4"]:
        w, h = rasterize(RAW / f"{stem}.pdf", stem, dpi=600)
        doc = fitz.open(str(RAW / f"{stem}.pdf"))
        pix = doc[0].get_pixmap(matrix=fitz.Matrix(200/72.0, 200/72.0))
        pix.save(str(EMBED / f"{stem}.png")); doc.close()
        print(f"[rl] {stem}: raw {w}x{h}px @600dpi, pdf+tif+png, embed {pix.width}x{pix.height}")


# ----------------------------------------------------------------------------
# Matplotlib figures (titles/subtitles/captions removed)
# ----------------------------------------------------------------------------
def fig2_heatmap():
    abf = pd.read_csv(TABLES / "ACE_ABF.csv")
    tissues = [
        ("Colon_Transverse", "GTEx transverse colon"),
        ("Colon_Sigmoid", "GTEx sigmoid colon"),
        ("Small_Intestine_Terminal_Ileum", "GTEx terminal ileum"),
        ("Kidney_Cortex", "GTEx kidney cortex"),
        ("Adrenal_Gland", "GTEx adrenal gland"),
        ("Artery_Aorta", "GTEx aorta"),
        ("BarcUVa", "BarcUVa-Seq colonic mucosa"),
    ]
    columns = [
        ("FinnGen", "FinnGen HTN"),
        ("UKB_HTN", "Pan-UKB HTN"),
        ("UKB_SBP", "Pan-UKB SBP"),
        ("UKB_DBP", "Pan-UKB DBP"),
        ("BarcUVa_expression", "GTEx–BarcUVa expression"),
    ]

    def get(tissue, outcome, panel="overlap"):
        q = abf[(abf.tissue == tissue) & (abf.outcome == outcome) & (abf.panel == panel)]
        return np.nan if q.empty else float(q.iloc[0].PP4)

    mat = np.full((len(tissues), len(columns)), np.nan)
    for i, (t, _) in enumerate(tissues):
        for j, (o, _) in enumerate(columns):
            mat[i, j] = get(t, o, "common_cross_eQTL" if o == "BarcUVa_expression" else "overlap")
    cmap = LinearSegmentedColormap.from_list("pp4", ["#F4F7F8", "#B9D9D6", TEAL])
    cmap.set_bad(MISSING)
    fig, ax = plt.subplots(figsize=(10.2, 5.3))
    im = ax.imshow(np.ma.masked_invalid(mat), vmin=0, vmax=1, cmap=cmap, aspect="auto")
    ax.set_xticks(range(len(columns)), [x[1] for x in columns], rotation=25, ha="right", color=NAVY)
    ax.set_yticks(range(len(tissues)), [x[1] for x in tissues], color=NAVY)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isnan(mat[i, j]):
                ax.text(j, i, "—", ha="center", va="center", color="#6F7F88", fontsize=13)
            else:
                rgba = cmap(float(mat[i, j]))
                lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
                col = "white" if lum < 0.50 else NAVY
                ax.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center", color=col, fontsize=9, fontweight="bold")
    ax.set_xticks(np.arange(-.5, mat.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-.5, mat.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_xlabel("Outcome or independent expression cohort", color=NAVY, labelpad=10)
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, label="ABF PP4 (shared variant)")
    fig.tight_layout()
    save_mpl(fig, "Fig2")


def fig3_susie():
    ss = pd.read_csv(TABLES / "ACE_SuSiE.csv")
    ss = ss[(ss.panel == "overlap") & (ss.status == "paired")].copy()
    keep = [("Colon_Transverse", "FinnGen"), ("BarcUVa", "FinnGen"), ("Colon_Transverse", "UKB_HTN"), ("BarcUVa", "UKB_HTN")]
    ss = ss[ss.apply(lambda r: (r.tissue, r.outcome) in keep, axis=1)].copy()
    labels = {
        ("Colon_Transverse", "FinnGen"): "GTEx colon × FinnGen HTN",
        ("BarcUVa", "FinnGen"): "BarcUVa × FinnGen HTN",
        ("Colon_Transverse", "UKB_HTN"): "GTEx colon × Pan-UKB HTN",
        ("BarcUVa", "UKB_HTN"): "BarcUVa × Pan-UKB HTN",
    }
    ss["label"] = ss.apply(lambda r: labels[(r.tissue, r.outcome)], axis=1)
    order = list(labels.values())
    gap = 1.7
    ypos = {v: i * gap for i, v in enumerate(order)}
    fig, ax = plt.subplots(figsize=(10.2, 5.6))
    for label, grp in ss.groupby("label", sort=False):
        grp = grp.sort_values("PP4").reset_index(drop=True)
        offsets = np.linspace(-0.42, 0.42, len(grp)) if len(grp) > 1 else [0]
        for k, r in grp.iterrows():
            y = ypos[r.label] + offsets[k]
            shared = float(r.PP4) >= 0.5
            color = TEAL if shared else RUST
            ax.scatter(r.PP4, y, s=85, color=color, edgecolor="white", linewidth=0.8, zorder=3)
            xlab = float(r.PP4) + 0.022 if float(r.PP4) < 0.90 else float(r.PP4) - 0.022
            ha = "left" if float(r.PP4) < 0.90 else "right"
            lab = f"{r.hit2}  PP4 < 0.001" if float(r.PP4) < 0.001 else f"{r.hit2}  PP4 = {float(r.PP4):.3f}"
            ax.text(xlab, y, lab, ha=ha, va="center", color=color, fontsize=8.5, fontweight="bold", zorder=4)
    ax.axvline(0.5, color=LINE, linestyle="--", linewidth=1.1)
    ax.set_xlim(-0.01, 1.05)
    ax.set_ylim(-0.85, ypos[order[-1]] + 0.85)
    ax.set_yticks([ypos[v] for v in order], order, color=NAVY)
    ax.invert_yaxis()
    ax.set_xlabel("SuSiE posterior probability of a shared signal (PP4)", color=NAVY)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    fig.tight_layout()
    save_mpl(fig, "Fig3")


def supp_s1_flow():
    fig, ax = plt.subplots(figsize=(11, 5.6))
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    boxes = [
        (0.03, 0.57, 0.20, 0.23, "Expression cohorts\nGTEx v8 transverse colon\nn = 368\nBarcUVa-Seq mucosa\nn = 445", TEAL),
        (0.29, 0.57, 0.20, 0.23, "Outcome cohorts\nFinnGen HTN\n154,630 / 345,634\nPan-UKB HTN, SBP, DBP", BLUE),
        (0.55, 0.57, 0.20, 0.23, "Harmonization\nACE locus\nGRCh37/GRCh38 matching\nallele and variant audit", RUST),
        (0.81, 0.57, 0.16, 0.23, "Primary outputs\nABF PP4\nSuSiE signals\ncoverage sensitivity", "#6B4C9A"),
    ]
    for x, y, w, h, txt, color in boxes:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", facecolor="white", edgecolor=color, linewidth=2))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", color=NAVY, fontsize=9.3, linespacing=1.35)
    for x1, x2 in [(0.235, 0.29), (0.495, 0.55), (0.755, 0.81)]:
        ax.add_patch(FancyArrowPatch((x1, 0.685), (x2, 0.685), arrowstyle="-|>", mutation_scale=16, linewidth=1.7, color=MUTED))
    ax.text(0.03, 0.46, "Nested panels used for the post hoc coverage check (Pan-UK Biobank diastolic pressure)", color=NAVY, fontsize=11.5, fontweight="bold")
    panels = [
        ("Full pairwise overlap\n(Pan-UKB DBP panel)", "226 variants", TEAL),
        ("Remove five leading\nDBP variants", "221 variants", RUST),
        ("165-variant\ncommon panel", "all sources", BLUE),
        ("Restore five\nvariants", "170 variants", "#6B4C9A"),
    ]
    for i, (title, sub, color) in enumerate(panels):
        x = 0.04 + i * 0.235
        ax.add_patch(FancyBboxPatch((x, 0.20), 0.20, 0.16, boxstyle="round,pad=0.008,rounding_size=0.015", facecolor=PALE, edgecolor=color, linewidth=1.4))
        ax.text(x + 0.10, 0.298, title, ha="center", va="center", color=NAVY, fontsize=8.4, fontweight="bold", linespacing=1.25)
        ax.text(x + 0.10, 0.228, sub, ha="center", va="center", color=MUTED, fontsize=8.2)
    save_mpl(fig, "FigS1")


def supp_s2_dbp_pair():
    ss = pd.read_csv(TABLES / "ACE_SuSiE.csv")
    r = ss[(ss.tissue == "Colon_Transverse") & (ss.outcome == "UKB_DBP") & (ss.panel == "overlap") & (ss.status == "paired")].iloc[0]
    pp3, pp4, hit = float(r.PP3), float(r.PP4), str(r.hit2)
    fig, ax = plt.subplots(figsize=(7.6, 2.7))
    labels = ["PP3 (two distinct signals)", "PP4 (one shared signal)"]
    vals = [pp3, pp4]
    cols = [RUST, TEAL]
    y = np.arange(2)
    bars = ax.barh(y, vals, color=cols, height=0.46)
    for b, v in zip(bars, vals):
        ax.text(min(v + 0.02, 0.97), b.get_y() + b.get_height() / 2, f"{v:.3f}", va="center", ha="left", color=NAVY, fontsize=9.5, fontweight="bold")
    ax.set_yticks(y, labels, color=NAVY)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.03)
    ax.set_xlabel(f"Pair-level posterior probability (single paired credible set; outcome lead {hit}; p12 = 5 × 10⁻⁶)", color=NAVY, fontsize=9.2)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_mpl(fig, "FigS2")


def supp_s3_coverage():
    cov = pd.read_csv(TABLES / "GWAS_coverage.csv")
    cov = cov[cov.outcome.isin(["FinnGen", "UKB_HTN", "UKB_SBP", "UKB_DBP"])].copy()
    cov["variant"] = cov.rsid.astype(str)
    variants = list(cov.sort_values(["outcome", "reported_p"]).groupby("outcome", sort=False).head(5).variant.unique())
    outcomes = ["FinnGen", "UKB_HTN", "UKB_SBP", "UKB_DBP"]
    labels = {"FinnGen": "FinnGen HTN", "UKB_HTN": "Pan-UKB HTN", "UKB_SBP": "Pan-UKB SBP", "UKB_DBP": "Pan-UKB DBP"}
    mat = np.full((len(outcomes), len(variants)), np.nan)
    for i, o in enumerate(outcomes):
        for j, v in enumerate(variants):
            q = cov[(cov.outcome == o) & (cov.variant == v)]
            if not q.empty:
                mat[i, j] = 1 if bool(q.iloc[0].in_BarcUVa_ACE) else 0
    fig, ax = plt.subplots(figsize=(12, 3.9))
    cmap = LinearSegmentedColormap.from_list("coverage", ["#E9B7A4", "#F1F3F4", "#B9D9D6"])
    ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(variants)), variants, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(range(len(outcomes)), [labels[x] for x in outcomes], color=NAVY)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if not np.isnan(mat[i, j]):
                ax.text(j, i, "present" if mat[i, j] == 1 else "absent", ha="center", va="center", fontsize=7.0, color=NAVY)
    ax.set_xlabel("Leading outcome-associated variants (union of top five per outcome); green = present, red = absent in BarcUVa-Seq ACE", color=NAVY, labelpad=10, fontsize=9)
    ax.set_xticks(np.arange(-.5, len(variants), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(outcomes), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    fig.tight_layout()
    save_mpl(fig, "FigS3")


def supp_s4_controls():
    dat = pd.read_csv(HIST)
    color_map = {"ACE": "#7A8790", "AGT": RUST, "REN": BLUE}
    dat["plot_pp4"] = dat["pp4_numeric"].fillna(0.01).clip(lower=0.01)
    order = list(dat["label"])
    y = np.arange(len(order))
    fig, ax = plt.subplots(figsize=(10.8, 5.9))
    for i, row in dat.iterrows():
        color = color_map.get(row["gene"], MUTED)
        label = str(row["pp4_display"])
        if row["gene"] == "AGT" and label == "<1e-17":
            label = "<1 × 10⁻¹⁷"
        elif row["gene"] == "AGT" and label == "0.000":
            label = "<0.001"
        if label and label.lower() not in {"nan", "none"}:
            ax.scatter(row["plot_pp4"], i, s=95, color=color, edgecolor="white", linewidth=0.9, zorder=3)
            x = row["plot_pp4"] + 0.018 if row["plot_pp4"] < 0.90 else row["plot_pp4"] - 0.018
            ha = "left" if row["plot_pp4"] < 0.90 else "right"
            ax.text(x, i, label, color=color, fontsize=8.5, va="center", ha=ha, fontweight="bold")
        else:
            ax.text(0.02, i, "not estimable", color=MUTED, fontsize=8.5, va="center", ha="left", fontweight="bold")
    ax.axvline(0.5, color=LINE, linestyle="--", linewidth=1.0)
    ax.set_xlim(0, 1.08)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_yticks(y, order, color=NAVY)
    ax.invert_yaxis()
    ax.set_xlabel("ABF posterior probability of a shared causal variant (PP4)", color=NAVY)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    fig.tight_layout()
    save_mpl(fig, "FigS4")


if __name__ == "__main__":
    reportlab_figures()
    fig2_heatmap()
    fig3_susie()
    supp_s1_flow()
    supp_s2_dbp_pair()
    supp_s3_coverage()
    supp_s4_controls()
    print("DONE. Raw figures in", RAW, "; embedding rasters in", EMBED)
