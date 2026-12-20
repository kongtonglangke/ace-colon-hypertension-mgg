# Supplementary Data 1 - ACE v27

This package is self-contained for the analysis and figure scripts: all 14 archived inputs (13 region-level data files and the Pan-UK Biobank phenotype manifest) are included. Figure files themselves are distributed separately (figures_v27/ in the manuscript package).

Contents
- tables/ACE_ABF.csv: approximate Bayes factor posteriors for all tested expression-outcome panels (primary = panel `overlap`).
- tables/ACE_SuSiE.csv: pair-level coloc.susie posteriors (panels `overlap`, `retain_outcome_leads`, `cross_eQTL`).
- tables/SuSiE_diagnostics.csv: per-trait SuSiE run diagnostics (number of variants, rss, convergence, number of credible sets, warnings).
- tables/variant_coverage_audit.csv: nested-panel ABF coverage audit for every outcome.
- tables/GWAS_coverage.csv: top outcome variants and availability in the BarcUVa-Seq ACE file.
- tables/marker_r2.csv: 1000 Genomes European r^2 among highlighted variants.
- tables/matched_variants.csv: source of Figure 1 (165 common-panel variants).
- tables/rs4292.csv: per-resource association of rs4292 and lead-variant audit.
- tables/sessionInfo.txt: R session record from the archived rerun (locale-only difference).
- historical_controls/AGT_REN_internal_controls.csv: provenance-labeled historical AGT/REN table (same content as Supplementary Table S5, including expanded source paths; not recomputed by ACE_validation.R).
- data/: 12 region-level data files plus panukb_manifest.tsv.bgz (provenance/sample-size reference; not read by ACE_validation.R); public/BarcUVa_ACE.tsv below is the 13th region-level data file, giving 14 archived inputs in total.
- public/BarcUVa_ACE.tsv: the BarcUVa-Seq ACE subset (CC BY-SA; 2,761 records).
- ACE_validation.R: R script that regenerates the eight result tables from the input data.
- ACE_v27_figures.py: Python script that regenerates Figures 1-4 and Supplementary Figures S1-S4 from tables/ and historical_controls/.
- input_hashes.csv: original source path, size and SHA-256 of the 14 archived input files.
- requirements-figures.txt: Python packages used to test the figure script (pandas, numpy, matplotlib, reportlab, PyMuPDF).
- SHA256SUMS.txt: SHA-256 of every file in this package except SHA256SUMS.txt itself.
- rerun_verification_20261219.txt: clean-folder rerun record and hash comparison.

How to rerun the analysis
1. Keep ACE_validation.R, public/BarcUVa_ACE.tsv and data/ in the same folder as extracted from this ZIP.
2. Run: Rscript --vanilla ACE_validation.R data out
   The script writes the eight result tables plus sessionInfo.txt to `out/`. It requires R 4.3.3 with coloc 5.2.3 and susieR 0.14.2.
3. Optional: python ACE_v27_figures.py --out figures_v27
   (from the extracted folder; it reads tables/ and historical_controls/ next to the script by default; requires pandas, numpy,
   matplotlib, reportlab and PyMuPDF — see requirements-figures.txt; tested with pandas 3.1.2, numpy 2.5.5, matplotlib 3.11.2,
   reportlab 5.1.3 and PyMuPDF 2.3). Output: 8 figures as PNG and PDF (16 files).

Reproducibility notes
- No imputation was applied to missing expression statistics; absent variants were handled by the coverage audit.
- A fresh rerun on 2026-12-19 from an extracted copy of this package completed with exit status 0 and reproduced all eight result tables
  byte-for-byte (SHA-256 match); the recorded session information differed only in locale settings. The figure script also ran from the
  extracted folder (exit status 0) and regenerated all eight figures (8 PDF + 8 PNG).
- The historical AGT/REN table (Supplementary Table S5) keeps the archived display value 0.000 for colon; the corresponding raw
  value is 1 x 10^-8 and Figure S4 displays it as <0.001. These historical values were not recomputed by ACE_validation.R.
