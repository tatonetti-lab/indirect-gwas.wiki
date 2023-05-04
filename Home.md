# Using SAIGE

Indirect GWAS can be used with SAIGE only when the covariance of the Step 1 residuals is known or can be computed.
See the [SAIGE documentation](https://saigegit.github.io/SAIGE-doc/) for more information about this.

In short, if you run `step1_fitNULLGLMM.R`, SAIGE produces an RData file with the suffix `.rda`.
This file contains a variable, `modglmm$residuals`, that contains the residuals needed to compute the phenotypic partial covariance matrix.
Here is a short snippet of R code that shows how you could compute the phenotypic partial covariance matrix given a directory of SAIGE step 1 output files.

```R
library(tidyverse)

rda_files <- list.files(".", "*.rda", full.names = T)

full_df <- data.frame()

for (file in rda_files) {
    env <- new.env()
    load(file, envir = env)
    full_df <- bind_rows(
        full_df, 
        data.frame(IID = env$modglmm$sampleID, resid = env$modglmm$residuals, 
                   pheno = str_replace(file, ".rda", ""))
    )
}

wide_resid_df <- full_df %>%
    pivot_wider(id_cols = IID, names_from = pheno, values_from = resid)

feature_partial_covariance_matrix <- wide_resid_df %>% cov()
```

# Command line usage

TODO

# Python usage

Overall, this package can be used in two simple steps:
1. Load the data into an xarray (using one of the three `from_*` functions or manually)
2. Compute the indirect GWAS summary statistics using `indirect_GWAS.gwas_indirect`

For example:

```python
import indirect_GWAS

# Load data into Python
gwas_coef_df = pd.read_csv("gwas_coef.csv")                 # variants x features
gwas_stderr_df = pd.read_csv("gwas_stderr.csv")             # variants x features
gwas_sample_size_df = pd.read_csv("gwas_sample_size.csv")   # variants x features
feature_partial_cov = pd.read_csv("partial_cov.csv")        # features x features

projection_coefficients = pd.DataFrame(
    [[1], [-1], [5], [0.5]], index=gwas_coef_df.columns)    # features x projections

# Load data into xarray
ds = indirect_GWAS.from_summary_statistics(
    projection_coefficients=projection_coefficients,
    feature_partial_covariance=feature_partial_cov,
    feature_gwas_coefficients=gwas_coef_df,
    feature_gwas_standard_error=gwas_stderr_df,
    feature_gwas_sample_size=feature_gwas_sample_size,
    n_covar=10,  # The number included in feature GWAS (including intercept)
)

# Compute indirect GWAS summary statistics
beta, se, t_stat, p = indirect_GWAS.gwas_indirect(ds)
```


# Illustration of the method

For simplicity we'll use the `mtcars` dataset here.
Suppose that we are interested in the projected phenotype `hp - mpg`, with `vs` as the genotype variable and `gear` as an adjusted covariate.

The direct regression equivalent of this is the following:

```python
import statsmodels.api as sm

# Load data
mtcars = sm.datasets.get_rdataset("mtcars", "datasets").data

# Perform the direct regression
projection = mtcars["hp"] - mtcars["mpg"]
X = mtcars[["vs", "gear"]].assign(const=1.)
direct_reg = sm.OLS(projection, X).fit()

# Print summary information
direct_summary = pd.DataFrame({
    "coef": direct_reg.params, "se": direct_reg.bse,
    "t_stat": direct_reg.tvalues, "p": direct_reg.pvalues
}).loc["vs"]
```

Returns

|        |             vs |
|:-------|---------------:|
| coef   | -106.103       |
| se     |   18.8541      |
| t_stat |   -5.62757     |
| p      |    4.44445e-06 |


The indirect version of this regression uses only `hp` and `mpg` summary information.

```python
import indirect_GWAS

# Perform feature regressions first
feature_regs = {y: sm.OLS(mtcars[y], X).fit() for y in ["hp", "mpg"]}
feature_coef = pd.DataFrame({y: [reg.params["vs"]] for y, reg in regs.items()})
feature_stderr = pd.DataFrame({y: [reg.bse["vs"]] for y, reg in regs.items()})
# Partial covariance is after residualizing just the covariates
feature_partial_cov = pd.DataFrame({
    y: sm.OLS(mtcars[y], X[["gear", "const"]]).fit().resid
    for y, reg in regs.items()
}).cov()

# Setup the indirect GWAS dataset
ds = indirect_GWAS.from_summary_statistics(
    projection_coefficients=pd.DataFrame([[1], [-1]], index=["hp", "mpg"]),
    feature_partial_covariance=feature_partial_cov,
    feature_gwas_coefficients=feature_coef,
    feature_gwas_standard_error=feature_stderr,
    feature_gwas_sample_size=mtcars.shape[0],
    n_covar=2,  # (includes intercept)
)

# Perform indirect GWAS on the projection
beta, se, t_stat, p = indirect_GWAS.gwas_indirect(ds)

# Print summary information
indirect_summary = pd.Series({
    "coef": beta.item(), "se": se.item(), "t_stat": t_stat.item(), "p": p.item()})
```

Returns

|        |             vs |
|:-------|---------------:|
| coef   | -106.103       |
| se     |   18.8541      |
| t_stat |   -5.62757     |
| p      |    4.44445e-06 |

These results are identical to 12 decimal places.

```python
assert (direct_summary - indirect_summary).abs().max() < 1e-12
```
