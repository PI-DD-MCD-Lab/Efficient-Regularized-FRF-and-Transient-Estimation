# Efficient regularized FRF and transient estimation

MATLAB implementation accompanying **An Efficient Implementation for Regularized Frequency Response Function and Transient Estimation**, Yu Xu, Xiaozhu Fang, Biqiang Mu, and Tianshi Chen, IFAC SYSID 2024, *IFAC-PapersOnLine* 58(15), 127–132. [Published paper](https://doi.org/10.1016/j.ifacol.2024.08.516).

This curated release contains the HODLR implementation and the dense reference method for regularized frequency response function (FRF) and transient estimation. It includes discrete-time (DT) and continuous-time (CT) DC kernels and the existing EB, GML, GCV, and SURE tuning routines. The supplied development code is not asserted to be an exact archival snapshot of every experiment in the published paper.

## Getting started

Start MATLAB in the repository root:

```matlab
setup
addpath('examples')
comparison = compare_fixed_hyperparameters();
```

This small example compares HODLR and dense calculations at fixed hyperparameters. It checks numerical agreement, rather than demonstrating a speed advantage at small matrix sizes.

To estimate an FRF and transient from a supplied dataset:

```matlab
EstInfo = run_estimation('Simu1', 1, 'HODLR', 'GML');
% Dense reference, with the same data and criterion:
EstInfoDense = run_estimation('Simu1', 1, 'REG', 'GML');
```

The estimation example uses the DT kernel, leaf size 128, and HODLR tolerance 1e-13. Hyperparameter grid initialization and optimization can be expensive. The examples return results without saving or overwriting files. `EstInfo.TFhat` and `EstInfo.Transthat` contain FRF and transient estimates; inspect the implementation for the other fields.

For direct use:

```matlab
loaded = load(fullfile('Databank','Simu1','data_repi=1.mat'));
DATA = loaded.DATA;
hpinfo = {'GML', DATA.noise_variance_freq};
EstInfo = rfrf_hodlr(DATA, 1e-13, 128, hpinfo, 'DT');
% EstInfo = rfrf_reg(DATA, hpinfo, 'DT');
```

`DATA.data` contains the complex input/output Fourier coefficients `[U,Y]`; `DATA.omg` is the selected frequency grid, `DATA.omg_full` is the evaluation grid, and `DATA.bandinfo` selects `Interested` or `Full`. The second element of `hpinfo` supplies the noise variance for SURE. For CT use, review the original output conventions: the estimator also calls the discrete-time impulse-response helper `TF2imp_dt`.

## Requirements and data

MATLAB with Optimization Toolbox is needed for `fmincon`. MATLAB's dependency analysis also identifies Control System Toolbox, System Identification Toolbox, Signal Processing Toolbox, and Global Optimization Toolbox across the retained entry points and data generators. Optional parallel MultiStart initialization may use Parallel Computing Toolbox. The fixed-hyperparameter comparison does not run the optimizers or data generators. See [validation notes](docs/VALIDATION.md) for the tested environment and limits.

`Databank/Simu1` contains 8 supplied datasets; `Databank/Simu2` contains 50. These are preserved historical inputs, not newly regenerated data. The original data-generation functions are included under `src/BasicFunctions/data_gen`; no new batch-generation script is needed to use the packaged data.

## Layout and cleanup

- `src/`: 64 retained MATLAB implementation and data-generation files, copied unchanged.
- `examples/`: portable entry points for a numerical comparison and estimation.
- `setup.m`: adds only the implementation tree to the MATLAB path.
- `Databank/`: 58 supplied MAT files.
- `docs/source_manifest.csv`: original paths, release paths, and SHA-256 hashes.
- `docs/excluded_files.csv`: excluded MATLAB files for traceability.

Excluded from this release: HSS code, the experimental HODLR_LR branch, off-diagonal rank and block-count investigations, exploratory tests, old machine-specific demo scripts, editor backups, saved results, and diagnostic figures. Required numerical helpers are retained even when their names refer to low-rank operations. The original development folder remains intact locally.

## Citation

If you use this code in your work, please cite:

> Yu Xu, Xiaozhu Fang, Biqiang Mu, and Tianshi Chen, “An Efficient Implementation for Regularized Frequency Response Function and Transient Estimation,” Proceedings of the 20th IFAC Symposium on System Identification (SYSID), Boston, United States, IFAC-PapersOnLine, vol. 58, no. 15, pp. 127–132, 2024. DOI: 10.1016/j.ifacol.2024.08.516.

```bibtex
@article{Xu2024EfficientFRF,
  author = {Xu, Yu and Fang, Xiaozhu and Mu, Biqiang and Chen, Tianshi},
  title = {An Efficient Implementation for Regularized Frequency Response Function and Transient Estimation},
  journal = {IFAC-PapersOnLine},
  volume = {58},
  number = {15},
  pages = {127--132},
  year = {2024},
  doi = {10.1016/j.ifacol.2024.08.516}
}
```

[CITATION.cff](CITATION.cff) configures GitHub's preferred paper citation.

## Licensing and attribution

The included MUMI signal-generation code has its original GPL license and attribution preserved. See [THIRD_PARTY.md](THIRD_PARTY.md). No new blanket license is asserted over this collection; the citation request does not alter applicable license terms.
