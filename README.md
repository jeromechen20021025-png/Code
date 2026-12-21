# Longitudinal suicidal ideation prediction in psychiatric outpatients

Python analytical code accompanying the revised manuscript. This distribution contains code only; it does not contain the source clinical workbook, observation-level predictions, fitted models, generated figures, intermediate spreadsheets or patient-level data.

## Data and environment

The primary notebook starts from the study's **recoded** Excel workbook (`Suicide_2_recoded.xlsx`), not the original unprocessed clinical records. The Python workflow uses the recoded item and scale variables and recreates the cohort, timing variables, future outcomes and model development datasets. The recoding of the source clinical workbook itself is outside this code distribution. Use the approved study dataset only in a secure, authorised environment. The source data and model objects are not included in this repository. This code does not grant access to the data.

The original Python notebook reported Python 3.14.6 and the core package versions in `requirements.txt`. Ancillary package versions were not recorded in the original environment printout, so these dependencies are listed without version pins. The original run used Windows. It is computationally intensive and some plotting code expects Arial. Create a dedicated environment with the original Python version if available, then run from the extracted repository directory:

```bash
python -m venv .venv
# Activate .venv according to your operating system.
python -m pip install -r requirements.txt
python -m jupyterlab
```

Start Jupyter in the repository root; all notebooks expect that to be the working directory. Place the authorised recoded workbook in a local, untracked `data/` folder before running the primary notebook. Keep only one matching source workbook, since the original search is recursive. Do not add the workbook, model files or generated outputs to Git. Trust and load only local artefacts you generated in your authorised environment.

## Execution order

Run the primary notebook first. Then run the revision notebooks in numerical order, with each notebook executed top-to-bottom in one kernel. The separate no-demographics comparator is required before Revision 07 (see below). The notebook outputs were deliberately cleared before packaging.

| Notebook | Purpose |
|---|---|
| `01_Primary_Analysis.ipynb` | Cohort and data preparation; descriptive analyses; longitudinal models; primary participant-level grouped cross-validation and held-out prediction with all five algorithms; native SHAP, calibration and supplementary diagnostic plots. |
| `Revision_01_Selection_Bias.ipynb` | Cohort comparison, inclusion/exclusion and recorded missingness. |
| `Revision_02_Performance_CI.ipynb` | Participant-cluster bootstrap confidence intervals for held-out performance. |
| `Revision_03_Incremental_Validity.ipynb` | Benchmark models, incremental predictive value and calibration figure. |
| `Revision_04_Followup_Sensitivity.ipynb` | Follow-up timing/frequency, alternative maximum/mean/next-visit outcomes and paired bootstrap uncertainty. Requires Revision 03. |
| `Revision_05_SHAP_Stability.ipynb` | SSI item correlation/collinearity, repeated SHAP ranking, and SSI coding sensitivity. |
| `Revision_06_Longitudinal_Diagnostics.ipynb` | Within-person variability, residual diagnostics, two-part sensitivity models, FDR correction, robust sensitivity models, revised forest plot, nested Wald tests and ETI sensitivity. |
| `02_No_Demographics_Comparison.ipynb` | Separate historical no-demographics XGBoost refit and saved SHAP explanations. Run after the primary notebook and before Revision 07. |
| `Revision_07_SHAP_Distribution.ipynb` | Held-out score distributions; comparison of original and primary SHAP results; updated dependence figure with histograms using the primary, demographic-inclusive XGBoost model. |

Original stored path conventions are retained in the project folder structure: primary intermediate files are written beneath `Python_redevelopment/outputs/`; revision outputs beneath `Revision/outputs/`. These are private working directories and ignored by Git. Some output filenames retain historical figure/table numbering. Use the revision outputs and final manuscript labels, not older intermediate presentation figures.

### Optional notebooks

- `A01_Standalone_SHAP.ipynb`: independent standalone exploratory SHAP pipeline, preserved for provenance. It has its own split and matrix construction; do not use it as a substitute for the reported primary performance or the final dependence figure.
- `A02_Gain_Rank_Presentation.ipynb`: presentation-only gain-rank layout based on hard-coded ranks from the original notebook. The primary analysis calculates gain values independently; verify the display against the final table.

## Packaging and reproducibility notes

- Notebook computation, estimators, tuning grids, seeds, outcome definitions and numerical settings are retained from the supplied Python source cells. For portability, hard-coded project-root paths were replaced with paths relative to the repository working directory. The legacy automatic installation cell is retained as documentation rather than run automatically. The Revision 07 colour-bar display label for `smoke_3` was corrected to “Occasional smoking (0/1)” to match the revised figure; this does not change the SHAP values, models or visual encoding.
- The earlier R modelling scripts and historical R artifact recovery cells (18C1–18C3) were excluded; neither is needed to fit the final Python models. The retained Python SHAP audit optionally reads legacy exports if present; its historical-comparison validation may consequently report an unavailable or failed historical check when those exports are absent. This is distinct from the Python SHAP calculation.
- Superseded layout-only experiments from the main notebook were omitted. The updated forest plot is in Revision 06; the revised SHAP dependence figure is in Revision 07. The no-demographics comparison is retained separately because the comparison code requires those explanations, but the final dependence plot uses the primary model. Refer to the final manuscript for figure numbers and manually formatted tables.
- All cell outputs, execution counts, notebook attachments and editor metadata were removed from the release copies. No clinical data or model files are distributed. The source notebook files themselves were not modified.
- `SOURCE_CELL_MAP.json` records the source-to-release cell correspondence. This package was statically checked for notebook JSON structure and Python syntax, but was not rerun end-to-end on the confidential dataset. Before release, the authors should verify that the notebooks reproduce the final tables and figures using their authorised data, and confirm co-author/institutional approval for distributing the code.
- This repository documents research analyses. It is not a validated clinical decision tool.
