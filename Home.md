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
