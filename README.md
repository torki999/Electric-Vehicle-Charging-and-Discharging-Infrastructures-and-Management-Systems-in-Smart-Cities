# Supplementary Materials: energies-4562205

Supplementary materials:

> T. G. Alghamdi, "Electric Vehicle Charging and Discharging Infrastructures and Management Systems in Smart Cities: Bibliometric Analysis and Meta-Analysis," *Energies* (MDPI), manuscript energies-4562205.

Repository: <https://github.com/torki999/Electric-Vehicle-Charging-and-Discharging-Infrastructures-and-Management-Systems-in-Smart-Cities>

## Contents

| Item in the paper | Path | Description |
|---|---|---|
| File S1 | `File_S1_PRISMA_2020_checklist_completed.docx` | Completed PRISMA 2020 checklist |
| Dataset S1 | `Datasets/meta_charge_success.csv`, `meta_peak_reduction.csv`, `meta_v2g_degradation.csv`, `meta_cost_saving.csv` | Meta-analytic datasets for Outcomes A–D |
| Dataset S2 | `Datasets/corpus_years.csv`, `biblio_keywords.csv`, `biblio_links.csv` | Bibliometric extracts |
| Dataset S3 | `Datasets/rob_assessment.csv`, `certainty_grade.csv` | Risk-of-bias judgments with rationales; certainty assessment |
| Code S1 | `Code/matlab/` | MATLAB R2018a code that regenerates the primary statistics and figures |
| Code S2 | `Code/python/sensitivity_analysis.py`, `r2_analyses.py` | Sensitivity analyses (Table 8) and the analyses without within-study variances and service-oriented translation (Table 10) |

## Running the code

MATLAB (R2018a or later, no toolboxes):

```matlab
cd Code/matlab
ev_meta_main
```

Figures are written to `figures/` and the pooled statistics to `results/meta_results.txt`, both created next to `Datasets/`.

Python (3.9+, with numpy, scipy and pandas):

```bash
python Code/python/sensitivity_analysis.py Datasets
python Code/python/r2_analyses.py Datasets
```

## Supplementary Materials statement (as in the manuscript)

File S1: completed PRISMA 2020 checklist; Dataset S1: meta-analytic datasets for the four outcomes; Dataset S2: bibliometric extracts; Dataset S3: risk-of-bias judgments with their rationales and the certainty assessment; Code S1: MATLAB R2018a analysis code; Code S2: Python scripts for the sensitivity analyses and the second-round analyses.

## Notes

All datasets cite only studies that are in the reference list of the article.

The review protocol (with the dated record of its amendments), the search strings as ported to Web of Science, IEEE Xplore, ScienceDirect and the ACM Digital Library, and the data-extraction workbook are not included here; they are available from the author on request.
