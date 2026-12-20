"""Generate the ACE v27 figure set (4 main figures + 4 supplementary figures).

Fixes relative to v26:
- Renumbers figures to first-citation order: 1 locus, 2 heatmap, 3 SuSiE, 4 coverage.
- Removes the opaque mask that covered the whole heatmap and makes label colour
  adapt to cell luminance.
- Shows <0.001 instead of 0.000 for very small posterior probabilities.
- Fixes the S1 panel-label collision and clarifies the 226-variant panel scope.
- Redraws S2 as the single incremental DBP pair (avoids repeating Fig 3 points).
- Corrects the S4 footnote for AGT colon values.
Outputs PDF and PNG to figures_v27/.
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
SRC = HERE.parents[2] / "output" / "ACE独立复分析_20261216"


def _default_tables():
    local = HERE / "tables"
    return local if local.exists() else SRC / "tables"


def _default_hist():
    local = HERE / "historical_controls" / "AGT_REN_internal_controls.csv"
    return local if local.exists() else SRC / "tables_historical_controls" / "AGT_REN_internal_controls.csv"


import argparse
_ap = argparse.ArgumentParser(description="Regenerate ACE v27 figures from the derived tables.")
_ap.add_argument("--tables", default=str(_default_tables()), help="folder with ACE_ABF.csv and the other derived tables")
_ap.add_argument("--historical", default=str(_default_hist()), help="AGT_REN_internal_controls.csv")
_ap.add_argument("--out", default=str(HERE / "figures_v27"), help="output folder")
_args, _ = _ap.parse_known_args()
TABLES = Path(_args.tables)
HIST = Path(_args.historical)
OUT = Path(_args.out)
OUT.mkdir(parents=True, exist_ok=True)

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
    "axes.titlesize": 15.5,
    "axes.labelsize": 11,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 160,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def save(fig, stem):
    fig.savefig(OUT / f"{stem}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def pdf_to_png(pdf_path, png_path, dpi=220):
    doc = fitz.open(str(pdf_path))
    pix = doc[0].get_pixmap(dpi=dpi)
    pix.save(str(png_path))
    doc.close()


# ----------------------------------------------------------------------------
# ReportLab figures: new Figure 1 (unchanged content) and new Figure 4 (old 2)
# ----------------------------------------------------------------------------
def reportlab_figures():
    rows = list(csv.DictReader(open(TABLES / "matched_variants.csv", encoding="utf-8-sig")))
    audit = list(csv.DictReader(open(TABLES / "variant_coverage_audit.csv", encoding="utf-8-sig")))
    navy, muted, teal, rust, grey, violet = "#163449", "#536977", "#006F69", "#B8491A", "#D6E1E6", "#36579C"

    def new(name, w, h):
        c = rl_canvas.Canvas(str(OUT / (name + ".pdf")), pagesize=(w, h))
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
    c, H = new("Figure_1_ACE_locus", 604, 492)
    label(c, H, 17, 24, "Figure 1. ACE expression and hypertension associations", 16, navy, True)
    label(c, H, 17, 42, "165 shared variants on chromosome 17. Each track has a separate vertical scale.", 10, muted)
    X = lambda v: 154 + (float(v) - 63400000) * 425 / 150000
    for key, desc, sub, m, k in [("Colon_Transverse", "GTEx", "Transverse colon", 25, 0),
                                 ("BarcUVa", "BarcUVa-Seq", "Colonic mucosa", 140, 1),
                                 ("FinnGen", "FinnGen R12", "Hypertension", 15, 2),
                                 ("UKB_HTN", "Pan-UK Biobank", "Essential hypertension", 11, 3)]:
        top = 70 + 91 * k; floor = top + 74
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
    label(c, H, 364, 453, "Position (Mb, GRCh38)", 10, navy, False, "center")
    dot(c, H, 22, 474, "#006F69", 3); label(c, H, 30, 477, "rs4292", 9.5)
    dot(c, H, 101, 474, rust, 3); label(c, H, 109, 477, "rs4298", 9.5)
    label(c, H, 580, 477, "Vertical axes show -log10(reported P).", 9.4, muted, False, "right")
    c.showPage(); c.save()

    # ---------------- Figure 4 (old Figure 2) ----------------
    c, H = new("Figure_4_variant_coverage", 604, 335)
    label(c, H, 17, 24, "Figure 4. Variant coverage alters colocalization for blood pressure", 14, navy, True)
    label(c, H, 17, 42, "GTEx transverse colon ACE and Pan-UK Biobank traits. Single-signal PP4.", 10, muted)
    groups = [("UKB_HTN", "Hypertension", "#006F69"), ("UKB_SBP", "Systolic pressure", violet), ("UKB_DBP", "Diastolic pressure", rust)]
    for j, (v, t, color) in enumerate(groups):
        x = 23 + j * 158
        dot(c, H, x, 64, color, 3.6); label(c, H, x + 9, 67, t, 9.7, color, True)
    X = lambda v: 215 + v * 341
    for u in [0, .2, .4, .6, .8, 1]:
        x = X(u); ln(c, H, x, 85, x, 266); label(c, H, x, 281, "%.1f" % u, 9, muted, False, "center")
    panels = [("full", "All 226 matched variants", "Available for this comparison"),
              ("remove_top", "Remove rs77003065", "225 variants retained"),
              ("remove_top5", "Remove five leading DBP variants", "221 variants retained"),
              ("core", "Restrict to the common panel", "165 variants across all sources"),
              ("core_plus_top5", "Restore the five variants", "170 variants in this sensitivity test")]
    for k, (panel, title, sub) in enumerate(panels):
        y = 101 + 37 * k
        label(c, H, 17, y - 2, title, 10, navy, True); label(c, H, 17, y + 10, sub, 8.7, muted)
        ln(c, H, X(0), y, X(1), y, grey, .5)
        for j, (v, t, color) in enumerate(groups):
            a = float(next(r["PP4"] for r in audit if r["outcome"] == v and r["panel"] == panel))
            x = X(a); dy = (-9 if j == 0 else 2 if j == 1 else 11)
            dot(c, H, x, y + dy, color, 3); label(c, H, x + 6, y + dy + 2.65, "%.3f" % a, 8.4, color, True)
    label(c, H, 385, 299, "Posterior probability of a shared variant (PP4)", 10, navy, False, "center")
    label(c, H, 17, 320, "The five variants were selected by diastolic pressure (DBP) association in the full panel. This is a post hoc coverage check.", 8.9, muted)
    c.showPage(); c.save()

    pdf_to_png(OUT / "Figure_1_ACE_locus.pdf", OUT / "Figure_1_ACE_locus.png")
    pdf_to_png(OUT / "Figure_4_variant_coverage.pdf", OUT / "Figure_4_variant_coverage.png")


# ----------------------------------------------------------------------------
# Matplotlib figures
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
    ax.set_title("Figure 2. Expression cohort and outcome comparison at the ACE locus", loc="left", color=NAVY, fontweight="bold", pad=16)
    ax.text(0, 1.03, "ABF posterior probability of a shared variant (PP4)", transform=ax.transAxes, color=MUTED, fontsize=10)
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
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, label="PP4")
    fig.text(0.01, 0.01, "Pairwise overlap is used for phenotype comparisons. The cross-expression column uses the 165-variant common panel.", color=MUTED, fontsize=8.5)
    fig.tight_layout(rect=[0, 0.04, 1, 0.98])
    save(fig, "Figure_2_cohort_comparison")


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
    ax.set_title("Figure 3. Signal-level fine-mapping separates shared and distinct outcome signals", loc="left", color=NAVY, fontweight="bold", pad=16, fontsize=13.5)
    ax.text(0, 1.02, "FinnGen contains three outcome signals, whereas Pan-UK Biobank hypertension resolves one signal in this region.", transform=ax.transAxes, color=MUTED, fontsize=9)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    fig.tight_layout()
    save(fig, "Figure_3_susie_signal_structure")


def supp_s1_flow():
    fig, ax = plt.subplots(figsize=(11, 5.6))
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.02, 0.95, "Supplementary Figure S1. Analysis flow and variant accounting", color=NAVY, fontsize=16, fontweight="bold", va="top")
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
    ax.text(0.03, 0.40, "Nested panels used for the post hoc coverage check (Pan-UK Biobank diastolic pressure)", color=NAVY, fontsize=11.5, fontweight="bold")
    panels = [
        ("Full pairwise overlap\n(Pan-UKB DBP panel)", "226 variants", TEAL),
        ("Remove five leading\nDBP variants", "221 variants", RUST),
        ("165-variant\ncommon panel", "all sources", BLUE),
        ("Restore five\nvariants", "170 variants", "#6B4C9A"),
    ]
    for i, (title, sub, color) in enumerate(panels):
        x = 0.04 + i * 0.235
        ax.add_patch(FancyBboxPatch((x, 0.15), 0.20, 0.16, boxstyle="round,pad=0.008,rounding_size=0.015", facecolor=PALE, edgecolor=color, linewidth=1.4))
        ax.text(x + 0.10, 0.248, title, ha="center", va="center", color=NAVY, fontsize=8.4, fontweight="bold", linespacing=1.25)
        ax.text(x + 0.10, 0.178, sub, ha="center", va="center", color=MUTED, fontsize=8.2)
    ax.text(0.03, 0.095, "All analyses use public summary statistics. Missing expression statistics were retained as missing and were not imputed.", color=MUTED, fontsize=8.8)
    ax.text(0.03, 0.045, "The 226-variant full overlap and the 170-variant restored panel are specific to Pan-UK Biobank diastolic pressure; they are not the primary hypertension panels.", color=MUTED, fontsize=8.4)
    save(fig, "Supplementary_Figure_S1_analysis_flow")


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
    ax.set_title("Supplementary Figure S2. GTEx transverse colon and Pan-UK Biobank diastolic-pressure pair", loc="left", color=NAVY, fontweight="bold", fontsize=11, pad=12)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "Supplementary_Figure_S2_dbp_pair")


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
    ax.set_title("Supplementary Figure S3. Outcome-lead variant availability in BarcUVa-Seq", loc="left", color=NAVY, fontweight="bold", pad=16, fontsize=14)
    ax.text(0, 1.05, "Green = present in the BarcUVa-Seq ACE file; red = absent. Blank = variant not among the audited leading variants for that outcome.", transform=ax.transAxes, color=MUTED, fontsize=8.6)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if not np.isnan(mat[i, j]):
                ax.text(j, i, "present" if mat[i, j] == 1 else "absent", ha="center", va="center", fontsize=7.0, color=NAVY)
    ax.set_xlabel("Leading outcome-associated variants (union of top five per outcome)", color=NAVY, labelpad=10)
    ax.set_xticks(np.arange(-.5, len(variants), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(outcomes), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    fig.tight_layout()
    save(fig, "Supplementary_Figure_S3_variant_coverage")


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
    ax.set_title("Supplementary Figure S4. Historical AGT and REN internal controls", loc="left", color=NAVY, fontweight="bold", pad=16, fontsize=14)
    ax.text(0, 1.02, "AGT shows strong but distinct signals; REN is weak and therefore uninformative. ACE rows are historical positive benchmarks.", transform=ax.transAxes, color=MUTED, fontsize=9)
    ax.grid(axis="x", color=GRID, linewidth=0.7)
    ax.text(0.01, -0.17, "AGT adrenal PP4 < 1 × 10⁻¹⁷; transverse and sigmoid colon PP4 < 0.001 (raw 1 × 10⁻⁸). The provenance-labeled historical table was not rerun by the current ACE-only script.", transform=ax.transAxes, color=MUTED, fontsize=8.0)
    fig.tight_layout(rect=[0, 0.06, 1, 0.98])
    save(fig, "Supplementary_Figure_S4_AGT_REN_controls")


if __name__ == "__main__":
    reportlab_figures()
    fig2_heatmap()
    fig3_susie()
    supp_s1_flow()
    supp_s2_dbp_pair()
    supp_s3_coverage()
    supp_s4_controls()
    print("Wrote figures to", OUT)
