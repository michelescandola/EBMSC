# Empirical Bayesian Multilevel Single Case method

This repository contains the open-science materials associated with the article:

**Single case analysis in neuropsychology: an Empirical Bayesian perspective**

The repository provides the reproducible article files, the validation code, and a template for applying the **Empirical Bayesian Multilevel Single Case method**.

The method is abbreviated as **EBMSC**.

## Overview

Single-case studies are central in neuropsychology and other fields where individual cases can provide theoretically and clinically relevant information. However, the statistical comparison between a single case and a control group can be difficult when the design includes repeated observations, multiple factors, or dependency structures.

The EBMSC method provides an empirical-Bayesian and multilevel framework for comparing a single case with a control group.

The method follows three main steps:

1. A Bayesian model is fitted to the control-group data.
2. The posterior distributions of the fixed-effect parameters are used to derive empirical prior distributions.
3. These empirical priors are used to analyse the single-case data, and Bayes Factors are computed to quantify evidence for deviation from the control-derived empirical prior.

In this framework, the inferential question is whether the single case is compatible with, or deviates from, the empirical distribution estimated from the control group.

## Repository structure

The repository is organised into three main folders.

```text
EBMSC/
├── Article/
│   ├── article.Rmd
│   ├── apa.csl
│   ├── bibliography.bib
│   └── simulation_lm.RData
│
├── Validation/
│   ├── BSE.RData
│   └── validation_script.R
│
├── Template/
│   └── template.R
│
├── LICENSE
├── README.md
└── .gitignore
```

### Article

The `Article/` folder contains the files required to reproduce the article.

Files included:

* `article.Rmd`: R Markdown source file of the article.
* `apa.csl`: citation style file used for reference formatting.
* `bibliography.bib`: bibliography file used by the article.
* `simulation_lm.RData`: saved simulation results loaded by the article.

The article can be rendered from `article.Rmd`, provided that the required R packages and supporting files are available.

### Validation

The `Validation/` folder contains the code and data used for the preliminary validation of the EBMSC method.

Files included:

* `validation_script.R`: R script used to run the validation analyses.
* `BSE.RData`: data file required by the validation script.

The validation script performs the following operations:

1. loads the control-group data;
2. fits a Bayesian multilevel model to the control group using `brms`;
3. extracts posterior distributions for the fixed-effect parameters;
4. derives empirical prior distributions using Gaussian kernel density estimation;
5. simulates single-case datasets under the null and alternative hypotheses;
6. fits the EBMSC model to the simulated single-case datasets;
7. computes Savage-Dickey Bayes Factors;
8. compares EBMSC results with Crawford's frequentist single-case tests;
9. saves the simulation results in `simulation_lm.RData`.

### Template

The `Template/` folder contains a general script showing how the EBMSC workflow can be adapted to new data.

Important: `template.R` is not a directly executable analysis script.

It contains placeholders that must be replaced by the user according to the specific dataset, model, outcome variable, fixed-effect structure, random-effect structure, and research question.

Examples of placeholders include:

* `fixed effects...`
* `random effects (if any)`
* `DATA`
* `FIRST PARAMETER`
* `N PARAMETER`
* `single_case_data`
* `sigma`
* `dens_prior`

The template is included to make the EBMSC workflow transparent and reusable, not to provide a one-size-fits-all analysis script.

## Prerequisites

The code is written in R.

The main required packages are:

```r
install.packages(c("rstan", "brms", "bayesplot", "ggplot2", "psycho"))
```

The Bayesian models are fitted using Stan through the `rstan` and `brms` packages. A working Stan installation is therefore required.

Depending on the operating system, users may also need to install and configure a C++ toolchain, such as RTools on Windows or the appropriate command-line tools on macOS or Linux.

## Reproducibility notes

Bayesian estimation is performed using Markov chain Monte Carlo sampling. For this reason, small numerical differences may occur across machines, R versions, package versions, operating systems, and Stan/C++ toolchains.

For transparent reporting, users should record:

* R version;
* package versions;
* operating system;
* Stan version;
* C++ toolchain;
* random seeds;
* number of chains and iterations.

The validation script is computationally demanding because it runs repeated simulations and fits Bayesian models with 10,000 iterations and 4 chains. Running the full validation may require substantial time and computational resources.

## Usage

### 1. Clone or download the repository

Clone the repository from GitHub:

```bash
git clone https://github.com/michelescandola/EBMSC.git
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

## GitHub and OSF

The GitHub repository contains the version-controlled code and documentation.

GitHub repository:

https://github.com/michelescandola/EBMSC

The OSF repository provides the archived open-science record associated with the article.

OSF project:

https://osf.io/fxb6d/

Users should refer to the OSF repository for the preserved open-science materials associated with the publication.

## Open science statement

This repository is provided to support transparency, reproducibility, and reuse.

It allows users to:

1. inspect the implementation of the EBMSC method;
2. reproduce the preliminary validation analyses;
3. review the code used in the article;
4. adapt the EBMSC workflow to new single-case datasets.

The template code is intentionally general and requires adaptation. Users applying the method to their own data should document all changes made to the template and report the statistical model, priors, software versions, and computational settings used in their analysis.

## Citation

If you use this repository, please cite the associated article:

> Scandola, M., & Makhloufi, S. (2026). *Single case analysis in neuropsychology: an Empirical Bayesian perspective.* https://osf.io/preprints/psyarxiv/c78py_v1

## License

This work is licensed under the MIT License.

See the `LICENSE` file for details.

## Contact

For questions, comments, or issues, contact:

Michele Scandola
Department of Human Sciences, University of Verona
[michele.scandola@univr.it](mailto:michele.scandola@univr.it)

Issues and suggestions can also be submitted through GitHub issues.
