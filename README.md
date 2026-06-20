# Empirical Bayesian Multilevel Single Case (EBMSC) method

Validation and example code for the Empirical Bayesian Multilevel Single Case (EBMSC) method.

## Introduction

This repository contains the code accompanying the article **"Single case analysis in neuropsychology: an Empirical Bayesian perspective"**.

The EBMSC method is designed to compare a single case with a control group within an empirical-Bayesian and multilevel framework. The method derives empirical prior distributions from the control group and then uses these priors to analyse the single-case data. The evidence for a deviation of the single case from the control-derived empirical priors is quantified using Bayes Factors.

The repository includes:

1. the code used to validate the EBMSC method;
2. a template script to apply the method to new data;
3. the RMarkdown files used to generate the article.

## Prerequisites

The code is written in **R** and requires the following packages:

```r
install.packages(c("rstan", "brms"))
````

The validation script also requires the dataset:

```r
BSE.RData
```

This file should be placed in the same folder as the validation script before running the code.

The Bayesian models are fitted using Stan through the `rstan` and `brms` packages. For this reason, a working Stan installation is required. Users should ensure that R, RTools or the appropriate C++ toolchain, `rstan`, and `brms` are correctly installed before running the scripts.

The validation script can be computationally demanding, because it runs 1,000 simulations and fits Bayesian models with 10,000 iterations and 4 chains. Running the full validation may require substantial time and computational resources.

## Contents

### Folder structure

The files are organized in three main folders:

1. `Validation`: contains the code used to validate the EBMSC method.
2. `Template`: contains a template code to apply the EBMSC method to new data.
3. `Article`: contains the RMarkdown code for the article, together with the necessary files.

### File formats

The repository includes the following file formats:

* `.R`: R scripts containing the validation code and template code.
* `.Rmd`: RMarkdown files used to generate the article.
* `.RData`: R data files required to run the validation analyses.
* `.md`: Markdown files, including this README file.

The `.R` files can be opened and executed in R or RStudio.
The `.Rmd` files can be opened and rendered using RStudio or the `rmarkdown` package.
The `.RData` files can be loaded in R using the `load()` function.

## Usage

### 1. Clone or download the repository

Clone the repository from GitHub or download it as a compressed folder.

```bash
git clone https://github.com/michelescandola/EBMSC.git
```

### 2. Install the required packages

Open R or RStudio and install the required packages:

```r
install.packages(c("rstan", "brms"))
```

Depending on the system, additional configuration may be required for Stan and `rstan`.

### 3. Run the validation analysis

Open the script contained in the `Validation` folder.

Before running the script, make sure that the file `BSE.RData` is available in the working directory.

The validation script performs the following steps:

1. loads the Body Sidedness Task dataset;
2. fits a Bayesian multilevel model to the control group;
3. extracts the posterior distributions of the fixed parameters;
4. estimates empirical prior distributions using Gaussian kernel density estimation;
5. simulates single-case data under the null and alternative hypotheses;
6. analyses the simulated single cases using the EBMSC method;
7. compares the EBMSC results with Crawford's t-test;
8. saves the simulation output in `simulation_lm.RData`.

The script can be run from R or RStudio with:

```r
source("Validation/validation_script.R")
```

Replace `validation_script.R` with the actual name of the validation file.

### 4. Expected output

The validation script produces an `.RData` file:

```r
simulation_lm.RData
```

This file contains the simulation results, including:

* `outH0`: EBMSC results for simulations under the null hypothesis;
* `outH1`: EBMSC results for simulations under the alternative hypothesis;
* `frqH0`: Crawford's t-test results under the null hypothesis;
* `frqH1`: Crawford's t-test results under the alternative hypothesis;
* `i`: the last completed simulation index.

The script also computes summary indexes, including:

```r
round(resBH1[4], 1) * 100
round(resFH1, 1) * 100

round(resBH0_error[4], 1) * 100
round(resFH0, 1) * 100

round(resBH0[4], 1) * 100
```

These values correspond to:

1. the proportion of EBMSC analyses supporting the alternative hypothesis for the key interaction;
2. the power of Crawford's t-test;
3. the proportion of EBMSC analyses incorrectly supporting the alternative hypothesis under the null hypothesis;
4. the Type I error rate of Crawford's t-test;
5. the proportion of EBMSC analyses supporting the null hypothesis for the key interaction.

### 5. Resume interrupted simulations

The validation script saves the simulation output at each iteration in `simulation_lm.RData`. If the script is interrupted, the object `i` can be used to restart the simulation from the last completed iteration, provided that the previous workspace is loaded.

## Open science statement

This repository is provided for transparency and reproducibility. It allows users to inspect the implementation of the EBMSC method, reproduce the validation analyses, and evaluate the comparison between the empirical-Bayesian single-case model and Crawford's t-test.

The repository is intended to be shared through GitHub and OSF together with the associated data and documentation.

## License

This work is licensed under the MIT License.

## Contact

For questions or comments, contact Michele Scandola at:

[michele.scandola@univr.it](mailto:michele.scandola@univr.it)

or use GitHub issues.
