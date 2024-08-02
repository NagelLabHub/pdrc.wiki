# Introduction to pdrc 
This package is a collection of tools for applying high-throughput DNA repair capacity measurements to population based studies. The tools include data processing and standardization, batch effect correction, regression model fitting, and visualization of results.

Data from two major types of high-throughput DNA repair measurements can be processed and analyzed:

1. FM-HCR (Fluorescence Multiplex Host Cell Reactivation), a powerful method to quantify multiple DNA repair pathways in living cells. [PNAS 2014](https://doi.org/10.1073/pnas.1401182111) [Nat Protoc 2021](https://doi.org/10.1038/s41596-021-00577-3)
2. CometChip, a high-throughput comet assay allowing parallel quantification of multiple DNA repair activities. [PNAS 2010](https://doi.org/10.1073/pnas.1004056107)

In the development version we provide functions to standardize data and apply batch correction on FM-HCR data. The batch correction is based on the [ComBat](https://doi.org/10.1093/biostatistics/kxj037) algorithm, which is a popular method for removing batch effects in high-throughput data.

For Comet data specifically, we include a collection of functions to fit biphasic exponential decay models through robust estimation. Available model fitting algorithms include Levenberg-Marquardt Nonlinear Least-Squares Algorithm from the [minpack.lm package](https://cran.r-project.org/package=minpack.lm/), and Bayesian Inference from the [brms package](https://github.com/paul-buerkner/brms/).

The model fitting process is automated with looping through an list of initial best guesses for the parameters. Our automatic flow also generates estimates of half-life for overall and separate phases through root-finding methods. The model fitting results are visualized with ggplot2, and the goodness of fit is evaluated with R-squared and RSE for nls based algorithm and LOOIC (leave-one-out cross-validation information criteria) for Bayesian algorithm.

# R package manual 
## Data standardization 
Data standardization of FM-HCR is achieved through natural logarithm transformation followed by z-scoring with mean 0 and standard deviation of 1. For reporters that are inversely related to repair capacity, there is an option to flip the sign of standardized data by specifying corresponding variable names. 

`list1 <- RE_to_zscore(dat1, c("var1", “var2”))`

`dat1`: dataset name that needs standardization, observations are row-wise and variables are column-wise, by default all columns will be converted.

`c("var1", “var2”)`: a vector of variable names that need sign inversion, can be skipped if none need inversion.

`list1`: a list of standardized data and scaling metrics for reverting to original scale including mean and standard deviation of each variable

## Batch correction
Batch effect correction is achieved through applying ComBat function from ‘sva’ package. The input dataset that needs batch correction should have the same row ordering with the phenotype dataset, and there are options to specify covariates to preserve variations and the batch indicator.

`dat2 <- batch_correction(dat1, pheno, covariate=c(“age”, “sex”), batch="batch")`

`dat1`: dataset name that needs batch effect correction, observations are row-wise and variables are column-wise, by default all columns will be batch corrected.

`pheno`: a separate dataset storing the batch indicator, the rows should correspond to the same observations in dat1.

`c(“age”, “sex”)`: a vector of covariate names that need to be adjusted for when correcting for batch effects. 

`“batch”`: name of the batch indicator column.

`dat2`: batch corrected data.

## Comet kinetics 
Comet kinetics model fitting is achieved through modeling the decay of repair by a biphasic exponential decay model.