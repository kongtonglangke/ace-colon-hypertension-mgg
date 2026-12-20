# Replication of a colonic ACE regulatory signal and its colocalization with hypertension diagnosis

Code, archived inputs and derived tables for the manuscript:

> **Replication of a colonic ACE regulatory signal and its colocalization with hypertension diagnosis**
> Yan Wang, Jing Bai. Prepared for submission to *Molecular Genetics and Genomics*.

This repository contains the analysis scripts, the 14 archived inputs and the
derived tables behind every number in the paper, together with the figure files
and the manuscript source. No individual-level or identifiable data are
included; all inputs are public summary statistics (see **Data sources**).

The 31 analysis files at the repository root and in `data/`, `public/`,
`tables/` and `historical_controls/` are byte-identical to Online Resource 2
(ESM_2.zip) of the journal submission. This repository additionally provides
the figure files, the journal-formatted supplementary tables, the manuscript
source, and `ACE_v27_figures_MGG.py`, the figure script that produces the
MGG-compliant artwork (no titles inside figures).

---

## What is here

```
ACE_validation.R              R script: regenerates the eight result tables
ACE_v27_figures.py            original figure script (as archived in ESM_2.zip)
ACE_v27_figures_MGG.py        MGG figure script (in-figure titles removed);
                              identical data, scales, colours and layout
README_data_dictionary.md     file-by-file dictionary of the archived package
requirements-figures.txt      Python packages for the figure scripts
input_hashes.csv              source path, size and SHA-256 of the 14 inputs
SHA256SUMS.txt                SHA-256 of the 30 archived ESM files
rerun_verification_20261219.txt  clean-folder rerun record (byte-for-byte match)
data/                         12 region-level input files (+ gtex_full/, 6 tissues)
public/BarcUVa_ACE.tsv        BarcUVa-Seq ACE subset (13th region-level input; CC BY-SA)
tables/                       eight derived result tables + sessionInfo.txt
historical_controls/          provenance-labeled historical AGT/REN table (Table S5)
figures/                      Figures 1-4 and Supplementary Figures S1-S4 (PDF + PNG)
supplementary_tables/         journal-formatted Supplementary Tables S1-S6 (CSV)
manuscript/                   manuscript source (Markdown) and preview (PDF)
```

## Data sources

| Input | Version / endpoint | Access |
|---|---|---|
| GTEx v8 cis-eQTL (via eQTL Catalogue) | imported/GTEx_V8/ge, files dated 28 April 2020 | https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/ |
| BarcUVa-Seq colonic mucosa | ENSG00000159640 subset, 2,761 records (CC BY-SA) | https://hdl.handle.net/2445/172697 |
| FinnGen hypertension | R12, endpoint I9_HYPTENS | https://r12.finngen.fi |
| Pan-UK Biobank | phecode 401.1; SBP field 4080; DBP field 4079 | https://pan.ukbb.broadinstitute.org |
| 1000 Genomes phase 3 European reference | 503 individuals, GRCh38 | https://www.internationalgenome.org |

ACE region: GRCh38 chr17:63,400,000-63,550,000. Release identifiers, sample
sizes and SHA-256 hashes of every input are listed in
`supplementary_tables/Supplementary_Table_S1_Data_sources_and_hashes.csv`.

## Requirements

- R 4.3.3 with `coloc` 5.2.3 and `susieR` 0.14.2 (random seed fixed at 20261216)
- Python 3 with `pandas`, `numpy`, `matplotlib`, `reportlab`, `PyMuPDF`
  (see `requirements-figures.txt`; tested versions are recorded in
  `README_data_dictionary.md`)

## Reproducing

From the repository root:

```bash
# 1 regenerate the eight result tables (writes out/)
Rscript --vanilla ACE_validation.R data out

# 2 regenerate the MGG figure set (writes raw/ and embed/, both git-ignored)
python ACE_v27_figures_MGG.py

# optional: the original ESM figure script (writes figures_v27/)
python ACE_v27_figures.py --out figures_v27
```

A clean-folder rerun on 2026-12-19 reproduced all eight result tables
byte-for-byte (SHA-256 match); the recorded session information differed only
in locale settings (`rerun_verification_20261219.txt`).

## Outputs that map to the paper

| File | Feeds |
|---|---|
| `tables/ACE_ABF.csv` | Table 1, Figure 2, Supplementary Table S2 |
| `tables/ACE_SuSiE.csv` | Table 2, Figure 3, Supplementary Figure S2, Supplementary Table S3b |
| `tables/SuSiE_diagnostics.csv` | Supplementary Table S3a |
| `tables/variant_coverage_audit.csv` | Figure 4, Supplementary Table S4a |
| `tables/GWAS_coverage.csv` | Supplementary Figure S3, Supplementary Table S4b |
| `tables/matched_variants.csv` | Figure 1 (165-variant common panel) |
| `tables/marker_r2.csv` | r² between highlighted variants (Introduction) |
| `tables/rs4292.csv` | per-resource rs4292 association and lead-variant audit |
| `historical_controls/AGT_REN_internal_controls.csv` | Supplementary Table S5, Supplementary Figure S4 |
| `figures/Figure_1_ACE_locus.*` … `Figure_4_variant_coverage.*` | Figures 1-4 |
| `figures/Supplementary_Figure_S1_analysis_flow.*` … `S4_AGT_REN_controls.*` | Supplementary Figures S1-S4 |

Figure files in `figures/` carry the journal file names. Vector EPS and
600-dpi TIFF versions for journal upload are distributed with the submission
package, not committed here (file size).

## Integrity check

```bash
sha256sum -c SHA256SUMS.txt        # the 30 archived ESM files
sha256sum -c SHA256SUMS_repo.txt   # every file in this repository snapshot
```

`.gitattributes` disables line-ending conversion so hashes verify identically
on Windows, macOS and Linux.

## Notes

- The historical AGT/REN table keeps the archived display value 0.000 for
  colon; the raw value is 1 × 10⁻⁸ and Supplementary Figure S4 displays it as
  <0.001. These historical values were not recomputed by `ACE_validation.R`.
- No missing expression statistic was imputed; absent variants were handled
  by the coverage audit.

## Citation

If you use this code or these tables, please cite the manuscript above.
A machine-readable record is provided in `CITATION.cff`.

## Licence

Code: MIT (`LICENSE`). Derived tables and figures: CC BY 4.0 (`LICENSE-DATA`).
The BarcUVa-Seq subset remains CC BY-SA; the archived input extracts remain
subject to the terms of the originating resources listed above.
