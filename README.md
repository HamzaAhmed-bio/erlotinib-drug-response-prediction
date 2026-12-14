# Predicting erlotinib response from gene expression

**Does pretreatment gene expression improve prediction beyond tissue of origin?**

On 141 held-out cancer cell lines, the random forest reduced root mean squared error (RMSE) by **16%** relative to tissue-only ridge regression, from 0.0499 to 0.0419. The target was the area under a laboratory dose-response curve. The model has no external or patient-level validation.

[Research summary](Research_Summary.md) · [Executed notebook](Erlotinib_Response_Study.ipynb) · [Test metrics](results/test_metrics.csv) · [Saved predictions](results/test_predictions.csv) · [Validation checks](results/validation_receipt.json)

## How the test set stayed separate

The study covered **701 cell lines from 26 tissues**. Model selection used five-fold grouped cross-validation on 560 development lines. Each fold selected 1,000 high-variance genes from its training data. The remaining 141 lines were reserved for final evaluation.

[Split manifest](results/split_manifest.csv) · [Cross-validation scores](results/cv_summary.csv) · [Model selection record](results/model_selection.json)

## Held-out results
| Model | Test RMSE | Test R-squared |
|---|---:|---:|
| Training mean | 0.0543 | -0.002 |
| Tissue-only ridge | 0.0499 | 0.153 |
| Elastic Net | 0.0443 | 0.334 |
| Random Forest | 0.0419 | 0.404 |

Random Forest was selected from development CV before test evaluation. Its paired RMSE difference versus tissue-only ridge was -0.0080 (95% conditional bootstrap interval -0.0119 to -0.0039). Lower RMSE is better. These are regression errors, not accuracy percentages. The model still missed some sensitive cell lines. The [prediction and error plot](results/figures/04_predictions_and_errors.png) shows where predictions diverged from observations.

![Held-out model comparison](results/figures/03_test_error.png)

## Design
- GDSC2 release 8.5 erlotinib responses joined to frozen Sanger/Broad FPKM expression and Cell Model Passports identities.
- 701 eligible cell lines; 560 development and 141 held-out test models.
- One concentration window: 0.002001–2 micromolar. Drug-response AUC is not classification ROC AUC.
- Four comparisons: training mean, tissue-only ridge, expression Elastic Net and expression Random Forest.
- Five-fold grouped development CV with train-only preprocessing. Model-family selection precedes test evaluation.
- Complete test predictions, paired bootstrap intervals, negative results and limitations retained.

See the [frozen analysis plan](docs/analysis_plan.md), [sources](docs/sources.md), and `results/` for exact metrics and audit records. This is internal validation on laboratory cell models, with no independent external or clinical validation.

## Files
| Path | Purpose |
|---|---|
| `Erlotinib_Response_Study.ipynb` | Executed companion notebook; optionally reruns analysis |
| `Research_Report.html` | Portable, readable notebook export with embedded figures |
| `Research_Summary.md` | Main results and their limits |
| `docs/` | Frozen methods, sources, and learning guide |
| `metadata/source_receipt.json` | Official source URLs and downloaded-file checksums |
| `results/` | Eligibility audit, frozen split, every tuning score, predictions, intervals and figures |
| `scripts/` | Reproducible download, preparation, modeling, validation and notebook creation |
| `requirements-lock.txt` | Exact environment dependency versions |
| `reproduce.ps1` | Windows reproduction entry point |

## Reproduce
Use **Python 3.12**. In PowerShell, run `./reproduce.ps1 -PythonExe 'path/to/python.exe'` from the project folder. The script creates `.venv`, installs pinned dependencies, downloads official inputs, and runs the complete workflow. The downloader retrieves only the FPKM member of the 866 MB source archive (approximately 52 MB compressed), checks the ZIP CRC, and retains a SHA-256 receipt. All required source transfers total approximately 75 MB, expanding to approximately 250 MB; allow at least 2 GB for environment, caches, models and results. Several GB of available RAM are useful. Model tuning can take several minutes or longer depending on hardware.

The shareable ZIP excludes `data/`, `.venv/` and `models/`; the downloader regenerates source data, and the model stage regenerates fitted model files. The project was executed using an adjacent existing Python environment, whose versions are recorded in `metadata/environment.json`.

Use a copy for reproduction: regenerated model and report outputs replace existing files, while a changed frozen split or source hash stops the workflow. Setting `DRUG_DATA_DIR` allows a different local data directory. `-SkipDownload` is only for a complete existing data directory. The default notebook independently verifies and plots saved outputs; switch its `RUN_FULL_ANALYSIS` variable to `True` to repeat model fitting.

## Attribution
Data originate from Sanger/GDSC and Broad/CCLE resources. See source URLs and reuse notes in [docs/sources.md](docs/sources.md). Code, analysis and documentation were prepared with AI assistance. This exploratory portfolio study uses existing cell-line data. See the [learning guide](docs/learning_guide.md) for a walkthrough.

## More research

[Hamza Ahmed](https://github.com/HamzaAhmed-bio) · [Single-cell lung cancer analysis](https://github.com/HamzaAhmed-bio/single-cell-lung-cancer) · [Lung adenocarcinoma and survival](https://github.com/HamzaAhmed-bio/tcga-luad-expression-survival)
