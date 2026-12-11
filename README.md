# Empirical Bayesian Multilevel Single Case method

This repository contains the open-science materials associated with the article:

**Single case analysis in neuropsychology: an Empirical Bayesian perspective**

The repository includes the article source, simulation results, validation and sensitivity-analysis scripts, and templates for the Gaussian-based and KDE-based Empirical Bayesian Multilevel Single Case (EBMSC) methods.

## Overview

Single-case studies are central in neuropsychology and other fields where individual cases can provide theoretically and clinically relevant information. Statistical comparisons between a single case and a control group can be challenging when a design includes repeated observations, multiple factors, or dependency structures.

The EBMSC method provides an empirical-Bayesian and multilevel framework for comparing a single case with a control group. In brief, a Bayesian model is fitted to the control-group data, posterior distributions of its fixed-effect parameters are used to construct empirical priors, and these priors are used to analyse the single-case data. The repository includes Gaussian-based and KDE-based implementations.

## Repository structure

The repository contains the following files and folders:

```text
OPEN_MATERIALS/
├── Article/
│   ├── apa.csl
│   ├── article_v2.Rmd
│   ├── bibliography.bib
│   ├── simulation_GAUSS_gamma_data_1SD.RData
│   ├── simulation_GAUSS_gamma_data_2SD.RData
│   ├── simulation_GAUSS_gamma_data_halfSD.RData
│   ├── simulation_GAUSS_gaussian_data_1SD.RData
│   ├── simulation_GAUSS_gaussian_data_2SD.RData
│   ├── simulation_GAUSS_gaussian_data_halfSD.RData
│   ├── simulation_KDE_gamma_data_1SD.RData
│   ├── simulation_KDE_gamma_data_2SD.RData
│   ├── simulation_KDE_gamma_data_halfSD.RData
│   ├── simulation_KDE_gaussian_data_1SD.RData
│   └── simulation_KDE_gaussian_data_2SD.RData
│
├── Template/
│   ├── template_Gaussian.R
│   └── template_KDE.R
│
├── Validation/
│   ├── BSE.RData
│   ├── sensitivity.R
│   ├── validation_script_GAUSS_gamma_data_1SD.R
│   ├── validation_script_GAUSS_gamma_data_2SD.R
│   ├── validation_script_GAUSS_gamma_data_halfSD.R
│   ├── validation_script_GAUSS_gamma_data_halfSD2.R
│   ├── validation_script_GAUSS_gaussian_data_1SD.R
│   ├── validation_script_GAUSS_gaussian_data_2SD.R
│   ├── validation_script_GAUSS_gaussian_data_halfSD.R
│   ├── validation_script_KDE_gamma_data_1SD.R
│   ├── validation_script_KDE_gamma_data_2SD.R
│   ├── validation_script_KDE_gamma_data_halfSD.R
│   ├── validation_script_KDE_gaussian_data_1SD.R
│   ├── validation_script_KDE_gaussian_data_2SD.R
│   └── validation_script_KDE_gaussian_data_halfSD.R
│
├── full_table.html
├── full_table.Rmd
├── LICENSE
└── README.md
```

## Article

The `Article/` folder contains:

* `article_v2.Rmd`: R Markdown source for the article;
* `apa.csl` and `bibliography.bib`: citation style and bibliography files;
* the archived scenario-specific simulation results used by the article.

The article source loads the simulation results by filename. Set the working directory to `Article/` when rendering it, or update the file paths if rendering from another directory. The source also loads `sensitivity.RData`.

The files `full_table.Rmd` and `full_table.html` are at the repository root. The R Markdown file is the source for the rendered table.

## Validation and sensitivity analyses

The `Validation/` folder contains the control-group dataset `BSE.RData`, 12 scenario-specific validation scripts, and the sensitivity-analysis script (`sensitivity.R`). The validation scripts cover the Gaussian-based and KDE-based methods, Gaussian and Gamma outcomes, and the listed effect shifts.

The validation scripts save scenario-specific `.RData` outputs in the current working directory. The sensitivity script saves `sensitivity.RData`. Since the scripts load `BSE.RData` by filename, run them with `Validation/` as the working directory or adapt the data path.

For example, from the repository root in R:

```r
setwd("Validation")
source("validation_script_GAUSS_gaussian_data_1SD.R")
source("sensitivity.R")
```

Run the other validation scripts separately to generate their corresponding simulation outputs. To render `article_v2.Rmd`, place the generated result files where the article expects them or update its paths.

## Templates

The `Template/` folder contains two scripts:

* `template_Gaussian.R`: template for the Gaussian-based EBMSC;
* `template_KDE.R`: template for the KDE-based EBMSC.

These are templates, not ready-to-run analyses. Replace the placeholders and specify the dataset, outcome variable, fixed- and random-effect structures, empirical priors, residual scale, and parameters to be tested for the study design.

## Requirements and reproducibility

The code is written in R and uses Stan through `rstan` ver. 2.39.0.9000 and `brms` ver.  2.39.0.9000. The article and analysis scripts also use packages including `DiagrammeR` ver. 1.0.12, `knitr` ver. 1.52, and `tidyverse` ver. 2.0.0. A working C++ toolchain is required to compile Stan models.

Bayesian estimation uses Markov chain Monte Carlo sampling, so small numerical differences may occur across machines, R and package versions, operating systems, and Stan/C++ toolchains. For reproducibility, record the software versions, operating system, random seeds, number of chains, and iteration settings used.

<<<<<<< HEAD
The validation and sensitivity analyses fit Bayesian models repeatedly and may require substantial computation time and resources.
=======
### 1. Clone or download the repository

Clone the repository from GitHub:

```bash
git clone REMOVED FOR BLINDED REVIEW
```

Then open the repository folder in R or RStudio.

### 2. Install the required packages

In R, install the required packages:

```r
install.packages(c("rstan", "brms", "bayesplot", "ggplot2", "psycho"))
```

Additional Stan configuration may be required depending on the system.

### 3. Reproduce the article

Open the file:

```text
Article/article.Rmd
```

The article can be rendered using RStudio or the `rmarkdown` package.

The supporting files `apa.csl`, `bibliography.bib`, and `simulation_lm.RData` should remain in the `Article/` folder unless the paths in the R Markdown file are changed.

### 4. Run the validation analysis

The validation script is located in:

```text
Validation/validation_script.R
```

The file `BSE.RData` must be available in the same folder, or the file paths in the script must be adapted.

From the repository root, the validation script can be run with:

```r
source("Validation/validation_script.R")
```

If running the script from inside the `Validation/` folder, use:

```r
source("validation_script.R")
```

The script saves the simulation output as:

```text
simulation_lm.RData
```

This file stores the simulation results and allows interrupted simulations to be resumed.

### 5. Use the template

The template script is located in:

```text
Template/template.R
```

This script must be adapted before use.

At minimum, users need to define:

* the control-group dataset;
* the single-case dataset;
* the dependent variable;
* the fixed-effect structure;
* the random-effect structure, if needed;
* the parameters for which empirical priors should be extracted;
* the scale parameter used in the single-case model;
* the parameters for which Bayes Factors should be computed.

The template should be treated as a worked structure for adapting EBMSC to a new analysis, not as a ready-to-run script.

## Expected validation output

The validation script produces the file:

```text
simulation_lm.RData
```

This file contains:

* `outH0`: EBMSC results for simulations under the null hypothesis;
* `outH1`: EBMSC results for simulations under the alternative hypothesis;
* `frqH0`: Crawford's test results under the null hypothesis;
* `frqH1`: Crawford's test results under the alternative hypothesis;
* `i`: index of the last completed simulation.

These objects are used to compute summary indices reported in the article, including:

* the proportion of EBMSC analyses supporting the alternative hypothesis;
* the proportion of EBMSC analyses incorrectly supporting the alternative hypothesis under the null hypothesis;
* the proportion of EBMSC analyses supporting the null hypothesis;
* the power of Crawford's test;
* the Type I error rate of Crawford's test.
>>>>>>> 3ae507b1ce5eea75cd642c80c43ca8f74a07aef0

## GitHub and OSF

The GitHub repository contains the version-controlled code and documentation.

GitHub repository:

https://github.com/michelescandola/EBMSC

The OSF project provides the archived open-science record associated with the article:

https://osf.io/fxb6d/overview

## Citation

If you use these materials, please cite the associated article:

> Scandola, M., & Makhloufi, S. (2026, July 13). Empirical Bayesian Multilevel Single Case method. https://doi.org/10.17605/OSF.IO/FXB6D

```bibtex
@misc{scandola_makhloufi_2026,
    title={Empirical Bayesian Multilevel Single Case method},
    url={osf.io/fxb6d},
    DOI={10.17605/OSF.IO/FXB6D},
    publisher={OSF},
    author={Scandola, Michele and Makhloufi, Sylia},
    year={2026},
    month={Jul}
    }
```

## License and contact

This work is licensed under the MIT License. See `LICENSE` for details.

For questions, comments, or issues, contact:

[Michele Scandola](mailto:michele.scandola@univr.it)

Issues and suggestions can also be submitted through GitHub issues.
