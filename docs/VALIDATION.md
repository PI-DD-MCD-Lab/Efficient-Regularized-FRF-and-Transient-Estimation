# Validation and release scope

Validated on 27 November 2026 using MATLAB R2025a on Windows. Initial restricted-environment startup failed; execution succeeded outside that sandbox with a writable MATLAB preferences directory.

## Checks performed

- All 64 retained implementation files match their original SHA-256 hashes. The implementation was not rewritten or reformatted; `.gitattributes` preserves MATLAB source bytes.
- All 58 packaged MAT files load successfully with a `DATA` structure, two-column finite input/output frequency data, matching frequency-vector length, and the required `omg_full`, `bandinfo`, and `noise_variance_freq` fields.
- SHA-256 hashes and sizes for packaged datasets are in `dataset_manifest.csv`.
- MATLAB `requiredFilesAndProducts` identified 62 dependencies across the retained estimation and data-generation entry points; every local source dependency resolves within the release. No HSS code is required by these entry points.
- MATLAB numerical comparisons of dense and HODLR empirical-Bayes calculations at fixed hyperparameters passed with relative errors below 1e-7. These checks exercise HODLR construction, factorization, solves, objective evaluation, and full-band transformations.

| Kernel | Frequency band | Relative objective error | Relative solution error |
| --- | --- | ---: | ---: |
| DT | Interested | 1.01619e-10 | 1.18742e-9 |
| DT | Full | 2.96700e-12 | 8.50274e-11 |
| CT | Interested | 5.56511e-11 | 9.52821e-10 |
| CT | Full | 9.76234e-12 | 1.15252e-10 |

The compact comparison is available as `examples/compare_fixed_hyperparameters.m`. Small matrices do not establish the paper's asymptotic speedup.

## Not established

Full hyperparameter-optimization runs, GML/GCV/SURE numerical agreement, data regeneration, and full Monte Carlo reproduction of the paper's figures and timing tables were not performed. The supplied development settings and datasets have not been mapped one-to-one to all published experiments. The CT estimator's impulse-response output convention should be reviewed before use, since it calls the existing `TF2imp_dt` helper.

The release excludes HSS, HODLR_LR, exploratory rank/block-count investigations, old tests, historical machine-specific drivers, backup files, and saved results. New portable example wrappers replace those drivers. Original files remain in the local development folder. No algorithmic core or dataset was modified.
