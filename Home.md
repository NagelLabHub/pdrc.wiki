# Introduction to pdrc 
The pdrc package provides tools for analyzing DNA repair capacity in population studies. It streamlines common tasks such as data cleaning, standardization, batch correction, model fitting, and visualization.

Currently, pdrc supports two major types of high-throughput DNA repair data:

1. **FM-HCR (Fluorescence Multiplex Host Cell Reactivation)**, a powerful method to quantify multiple DNA repair pathways in living cells. [PNAS 2014](https://doi.org/10.1073/pnas.1401182111) [Nat Protoc 2021](https://doi.org/10.1038/s41596-021-00577-3)
2. **CometChip**, a high-throughput comet assay allowing parallel quantification of multiple DNA repair activities. [PNAS 2010](https://doi.org/10.1073/pnas.1004056107)

In the current version, pdrc provides: 
* Functions to standardize FM-HCR data and apply batch correction; 
* Tools to model DNA repair kinetics from CometChip data, including recent updates that allow both traditional and adaptive fitting strategies.

# R package manual 

## Data standardization 

FM-HCR data can be standardized using log-transformation followed by z-scoring (mean = 0, standard deviation = 1). For variables where higher values actually mean lower repair, you can flip the sign of the standardized data.

Example: 

`list1 <- RE_to_zscore(dat1, c("var1", “var2”))`

* `dat1`: The dataset to standardize. Rows = observations, columns = variables. By default, all columns are standardized.
* `c("var1", “var2”)`: Optional. Variables to invert if higher raw values mean lower repair.
* `list1`: The result. Contains the standardized dataset and the scaling metrics (mean and standard deviation) for back-transformation.

## Batch correction

Batch effects are corrected using the ComBat function from the [sva package](https://doi.org/10.1093/biostatistics/kxj037). The dataset to be corrected (dat1) must have the same row order as the phenotype dataset (pheno). You can also specify covariates to preserve biological variation.

**Important**: Each batch must have at least two samples, and covariates cannot contain missing values.
* **Why this matters**: ComBat estimates variability within a batch. If a batch has only one sample, or if one of two samples has missing covariates, the adjustment cannot be performed correctly.
* **Practical note**: In most population-based studies, this issue will not occur because batches are designed with multiple samples.
* **Handling missingness**: Do not replace missing covariates with arbitrary values (such as zeros), as this can bias the adjustment. Instead, consider imputing with the batch average or, if available, the subgroup average (individuals who share similar demographic or exposure characteristics). This preserves biological interpretability while allowing the batch correction to run.

Example:

`dat2 <- batch_correction(dat1, pheno, covariate=c(“age”, “sex”), batch="batch")`

* `dat1`: The dataset to correct. Rows = observations, columns = variables.
* `pheno`: Phenotype data. Must align row-wise with `dat1`.
* `c(“age”, “sex”)`: Optional. Covariates to preserve when adjusting batch effects.
* `“batch”`: The column name of the batch indicator.
* `dat2`: The result. Batch-corrected data.

## Comet kinetics 

CometChip data can be analyzed by fitting DNA repair kinetics models that describe how damage is repaired over time.

### Available fitting approaches
 
* **Nonlinear Least Squares (NLS)** biphasic decay modeling using [minpack.lm package](https://cran.r-project.org/package=minpack.lm/)
* **Bayesian biphasic decay** modeling with LOOIC-based model comparison using [brms package](https://github.com/paul-buerkner/brms/)
* **Adaptive spike/decay model selection** (NEW in version 1.0.1), combining statistical fit, biological rationale, and model complexity


### Adaptive fitting workflow 

<table>
<tr>
<td width="65%" valign="top">

The adaptive method evaluates four Bayesian models:

1. Single decay
1. Accumulation + decay
1. Fast + slow decay
1. Accumulation + fast + slow decay

Selection is based on:

* Statistical fit (LOOIC): Lower is better
* Biological checks:
* * If a spike is observed → penalize models missing an accumulation phase
* * If no spike → penalize models that include unnecessary accumulation
* * If duration ≤ 60 min → penalize models with slow-decay (unlikely to observe)
* * If duration > 60 min → penalize models lacking slow-decay terms
* Complexity penalty: Extra cost for models with more parameters

The **final score** = LOOIC + Biological Penalties + Complexity Penalties.
The model with the lowest score is selected.


</td>
<td width="35%" valign="top">

<img src="https://github.com/user-attachments/assets/958e5f4c-a8bb-4030-8a63-d849374c43b8" width="280"/>

</td>
</tr>
</table>


Example: NLS fitting
```
result_list <- loop_comet_data(data, method = "nls")
summary_df <- comet_list_to_df(result_list, method = "nls")
```

Example: Adaptive Bayesian fitting
```
result_list <- loop_comet_data(data, method = "adaptive")
summary_df <- comet_list_to_df(result_list, method = "adaptive")
```

The output includes:

* Model fit object (NLS or Bayesian)
* Parameter estimates (decay rates, amplitudes, etc.)
* Half-life estimates for each repair phase
* Annotated plots with sample name, fit curve, LOOIC, half-lives, and peak info (if applicable)