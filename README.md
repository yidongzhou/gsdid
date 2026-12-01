# Geodesic synthetic control: augmentation and difference-in-differences

Replication code for the paper by Daisuke Kurisu, Yidong Zhou, Taisuke Otsu, and Hans-Georg Müller.

The repository reproduces the Log-Euclidean symmetric positive-definite matrix simulations and the analysis of Russian period life-table age-at-death distributions. The simulations implement augmented geodesic synthetic control (AGSC), geodesic synthetic difference-in-differences (GSDID), and four comparison methods. The mortality application uses the Wasserstein geometry for univariate distributions.

## Setup

Clone the repository and run all commands from its root directory:

```sh
git clone https://github.com/yidongzhou/gsdid.git
cd gsdid
Rscript --vanilla code/install_dependencies.R
```

The code was checked with R 4.5.2 and the package versions in [DEPENDENCIES.csv](DEPENDENCIES.csv). The installation script installs missing packages from CRAN; it does not replace packages already installed. The simulations require `osqp` and `Matrix`. The mortality analysis additionally requires `frechet` and `fdadensity`; the figures require `ggplot2` and `patchwork`.

## Simulations

```sh
Rscript --vanilla code/check_simulation.R
Rscript --vanilla code/simulate_spd.R --nrep=500 --workers=2
Rscript --vanilla code/report_simulation.R
```

On Windows, use `--workers=1`. The paper uses 500 replications in each combination of four settings, 20 or 50 donors, and 20 or 100 pre-treatment periods: 8,000 panels and 48,000 method predictions. The default seed is 20261009. Each panel has a deterministic seed, so changing the worker count does not change its generated data. AGSC uses donor-only regression on the observed baseline covariate in the Log-Euclidean coordinates.

Results, checkpoints, and numerical summaries are written to `output/simulation/`; the reporting script writes `output/tables/simulation.tex`. The driver resumes matching runs and retains failed records. Use a new `--out` directory after changing the design or source files.

For a short execution check:

```sh
Rscript --vanilla code/simulate_spd.R --nrep=2 --J=20 --T0=20 --workers=1 --out=output/simulation-smoke
Rscript --vanilla code/report_simulation.R output/simulation-smoke output/tables/simulation-smoke.tex
```

## Mortality application

Obtain the annual female and male period life tables from the [Human Mortality Database](https://www.mortality.org/). Follow [DATA.md](DATA.md) for the required countries, file layout, and data provenance. The scripts read the files from an external directory:

```sh
export GSDID_HMD_DIR="/path/to/HMD"
Rscript --vanilla code/check_mortality_analysis.R
Rscript --vanilla code/check_mortality_annual.R
Rscript --vanilla code/audit_mortality_annual.R
Rscript --vanilla code/report_mortality_manuscript.R
```

In PowerShell, set the directory with `$env:GSDID_HMD_DIR = "C:/path/to/HMD"` before running the R commands.

The primary analysis compares Russia with 16 European controls, using 1970–1990 before treatment and 1992–1999 after treatment. The full driver also computes held-out pre-treatment comparisons, annual effects, alternative calendar windows and donor pools, an upper-age sensitivity analysis, donor omissions, and descriptive placebo ranks. It produces 136 fitted cases and 816 method predictions. The estimator retains the common-support quantile endpoints specified in the paper.

Fits and numerical summaries are saved in `output/mortality/`. The reporting script creates Figures 4–5 and Supplementary Figures S1–S4 in `output/figures/`, and Table 2 in `output/tables/mortality-validation.tex`. The simulation reporter creates Table 1. The three conceptual geometry diagrams are not simulation or data outputs.

## Reference results

The `reference/` directory contains the numerical summaries corresponding to the paper. The mortality input manifest records relative filenames, source headers, and checksums. Compare regenerated results with these files; HMD revisions and numerical-library versions can affect results. The reported mortality statistics should be compared at the precision used in the paper.

Generated files go into the ignored `output/` directory. The two table files contain `tabular` environments and use the LaTeX `booktabs` package. Figures and tables can be generated without the manuscript source.

## Citation

Please cite the associated paper when using these methods or replication materials:

Kurisu, D., Zhou, Y., Otsu, T., and Müller, H.-G. *Geodesic Synthetic Control: Augmentation and Difference-in-Differences*. Manuscript.

Repository citation metadata are provided in [CITATION.cff](CITATION.cff).
