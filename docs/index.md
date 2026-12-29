---
title: "Testing for under-/overdispersion in GLMs/GLMMs with `DHARMa`"
author: "Melina de Souza Leite"
date: "2026-12-29"
output: 
  rmdformats::readthedown:
    highlight: kate
    self_contained: true
    thumbnails: false
    lightbox: true
    gallery: false
    keep_md: true
editor_options: 
  chunk_output_type: inline
---

**Acompanying example script for the paper "Dispersion tests in generalized linear mixed-effects models: A methods comparison and practical guide for ecologists".**


Our aim is to give instructions and show examples for testing for under/overdispersion for GLMs (base R functions `glm`) and GLMMs (package `lme4`) using the `DHARMa` package.

Users can substitute the simulated data and model by their own data and model objects[^1] to use the dispersion test function from the `DHARMa` package.

[^1]: Please verify the currently supported modeling packages in DHARMa.

Loading used packages:


``` r
library(DHARMa) #v0.6.0 dispersion test and other models' diagnostic 
library(lme4) # for GLMMs

set.seed(2025) # for reproducible examples
```

# Dispersion tests in `DHARMa`

Dispersion tests in `DHARMa` are performed using the function `testDispersion`. You can test for:

- Both under- or overdispersion with the argument `alternative = "two.sided"` (two sided test).

- Underdispersion only with `alternative = "less"`.

- Overdispersion only with `alternative = "greater"`.

### Chi-squared Pearson dispersion test

The Chi-squared Pearson dispersion test is peformed when using the argument `type = "PearsonChisq"`, when providing the model object in the first argument position (`simulationOutput`), for example:


``` r
testDispersion(model, type = "PearsonChisq") # substitute "model" by your model object name
```

Note that **Chi-squared Pearson dispersio test is biased for GLMMs towards underdispersion** (more details in the main study). Tests with `alternative = "two.sided"` or `alternative = "less"` are therefore not reliable. If you have random effects in your model, we recommend to test only for overdispersion with `alternative = 'greater'`.


### Parametric bootstrap Pearson dispersion test

For the parametric bootstrap Pearson dispersion test, it is necessary a first step in generating simulations from the model using the function `simulateResiduals` with the argument `refit = TRUE`. This way, the function will record the Pearson residuals from the simulated data from parametric bootstrapping. 
Afterwards, use the resulting object in `testDispersion` with `type = "DHARMa"`:


``` r
res <- simulateResiduals(model, refit = T) 
testDispersion(res, type = "DHARMa")
```

The number of simulations is set in `simulateResiduals()` with the argument `n`, which is by default 250. If your model is complex and the computational time is too long for the parametric bootstrapping, we recommend you to decrease the number of simulations (however, don't go lower than 100), or use the Simulation-based residual variance dispersion test explained below.


### Simulation-based residual variance dispersion test

The Simulation-based residual variance dispersion test is available through the same functions as before, but for `simulateResiduals()` with argument `refit = F` (the default of the function):


``` r
res <- simulateResiduals(model, refit = F)
testDispersion(res, type = "DHARMa")
```

For **GLMMs** and `DHARMa` >= v0.5.0, the options for simulating results **conditionally on the random effects** is the default for most of supported models.


``` r
res <- simulateResiduals(modelGLMM, refit = F)
testDispersion(res, type = "DHARMa")
```
 
If you want to simulate **unconditionally on the random effects** you have to change the argument `simulateREs` to `unconditional`:


``` r
res <- simulateResiduals(modelGLMM, refit = F, simulateREs = "unconditional")
testDispersion(res, type = "DHARMa")
```

For user-specified simulations, please see the table in DHARMa Vignette (Conditional vs. unconditional simulations).

# Example GLM Poisson

## Well fitted data

Generating data:


``` r
poisData <- createData(sampleSize = 200, intercept = 0, fixedEffects = 1,
                       randomEffectVariance = 0, # no RE variance
                       overdispersion = 0, # no overdispersion added
                       family = poisson())

plot(observedResponse ~ Environment1, data = poisData)
```

![](index_files/figure-html/unnamed-chunk-7-1.png)<!-- -->

Modeling with `glm` function from base R:


``` r
poisModel <- glm(observedResponse ~ Environment1, family = poisson,
                 data = poisData)
summary(poisModel)
```

```
## 
## Call:
## glm(formula = observedResponse ~ Environment1, family = poisson, 
##     data = poisData)
## 
## Coefficients:
##              Estimate Std. Error z value Pr(>|z|)    
## (Intercept)   0.02182    0.07501   0.291    0.771    
## Environment1  1.00746    0.12370   8.144 3.81e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## (Dispersion parameter for poisson family taken to be 1)
## 
##     Null deviance: 291.40  on 199  degrees of freedom
## Residual deviance: 220.69  on 198  degrees of freedom
## AIC: 537.67
## 
## Number of Fisher Scoring iterations: 5
```

### Testing dispersion

Note that all tests present similar dispersion statistics and non-significant p-values, as expected.

1. **Parametric bootstrap Pearson dispersion test**: 


``` r
res <- simulateResiduals(poisModel, refit = T) 
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-9-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via Pearson residuals fitted vs.
## 	simulated-refitted
## 
## data:  res
## dispersion = 1.0219, p-value = 0.8287
## alternative hypothesis: two.sided
```

2. **Chi-squared Pearson dispersion test** (two-sided test)


``` r
testDispersion(poisModel, type = "PearsonChisq")
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModel
## dispersion = 1.0196, df = 198, p-value = 0.8204
## alternative hypothesis: two.sided
```

The same result with:

``` r
res <- simulateResiduals(poisModel, refit = F)
testDispersion(res, type = "PearsonChisq")
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  res
## dispersion = 1.0196, df = 198, p-value = 0.8204
## alternative hypothesis: two.sided
```

3. **Simulation-based residual variance dispersion test**


``` r
res <- simulateResiduals(poisModel, refit = F)
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-12-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 0.98133, p-value = 0.9482
## alternative hypothesis: two.sided
```

## Overdispersed data

Generating overdispersed data:


``` r
poisData <- createData(sampleSize = 200, intercept = 0, fixedEffects = 1,
                       randomEffectVariance = 0, # no RE variance
                       overdispersion = 1, # overdispersion added
                       family = poisson())

plot(observedResponse ~ Environment1, data = poisData)
```

![](index_files/figure-html/unnamed-chunk-13-1.png)<!-- -->

Modeling


``` r
poisModel <- glm(observedResponse ~ Environment1, family = poisson,
                 data = poisData)
summary(poisModel)
```

```
## 
## Call:
## glm(formula = observedResponse ~ Environment1, family = poisson, 
##     data = poisData)
## 
## Coefficients:
##              Estimate Std. Error z value Pr(>|z|)    
## (Intercept)   0.47570    0.05893   8.073 6.89e-16 ***
## Environment1  0.85115    0.09909   8.590  < 2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## (Dispersion parameter for poisson family taken to be 1)
## 
##     Null deviance: 675.89  on 199  degrees of freedom
## Residual deviance: 598.03  on 198  degrees of freedom
## AIC: 921.55
## 
## Number of Fisher Scoring iterations: 6
```

### Testing dispersion

Notice that all tests presented similar dispersion parameters and significant p-values, as expected. 

1. **Parametric bootstrap Pearson dispersion test**:


``` r
res <- simulateResiduals(poisModel, refit = T) 
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-15-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via Pearson residuals fitted vs.
## 	simulated-refitted
## 
## data:  res
## dispersion = 4.2113, p-value = 0.007968
## alternative hypothesis: two.sided
```

2. **Chi-squared Pearson dispersion test** (two-sided test)


``` r
testDispersion(poisModel, type = "PearsonChisq")
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModel
## dispersion = 4.2158, df = 198, p-value < 2.2e-16
## alternative hypothesis: two.sided
```

3. **Simulation-based residual variance dispersion test**


``` r
res <- simulateResiduals(poisModel, refit = F)
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-17-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 4.7974, p-value = 0.007968
## alternative hypothesis: two.sided
```

# Example GLMMs Poisson

## Well fitted data

Generating data with random intercepts:


``` r
poisDataMM <- createData(sampleSize = 200, intercept = 0, fixedEffects = 1,
                       randomEffectVariance = 1, # added RE variance
                       overdispersion = 0, # no overdispersion added
                       family = poisson())

plot(observedResponse ~ Environment1, col = group, data = poisDataMM)
```

![](index_files/figure-html/unnamed-chunk-18-1.png)<!-- -->

Modeling using `lme4`:


``` r
poisModelMM <- glmer(observedResponse ~ Environment1 + (1|group), family = poisson,
                 data = poisDataMM)
summary(poisModelMM)
```

```
## Generalized linear mixed model fit by maximum likelihood (Laplace
##   Approximation) [glmerMod]
##  Family: poisson  ( log )
## Formula: observedResponse ~ Environment1 + (1 | group)
##    Data: poisDataMM
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     493.3     503.2    -243.7     487.3       197 
## 
## Scaled residuals: 
##     Min      1Q  Median      3Q     Max 
## -1.4786 -0.6734 -0.3481  0.4307  3.7843 
## 
## Random effects:
##  Groups Name        Variance Std.Dev.
##  group  (Intercept) 0.5131   0.7163  
## Number of obs: 200, groups:  group, 10
## 
## Fixed effects:
##              Estimate Std. Error z value Pr(>|z|)    
## (Intercept)   -0.1381     0.2423  -0.570    0.569    
## Environment1   0.9750     0.1204   8.096 5.68e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Correlation of Fixed Effects:
##             (Intr)
## Environmnt1 -0.113
```

### Testing dispersion

Note that all dispersion statistics presented values below the expected value of 1 (between 0.82 and 0.89), while the simulation-based unconditional test presented the lowest dispersion statistics (0.67). 

The two-sided Chi-squared Pearson dispersion test was marginaly significant (p = 0.06), but towards underdispersion (the opposite expectation). When testing only for overdispersion with the same test, the p-value was non-significant.

1. **Parametric bootstrap Pearson dispersion test**:


``` r
res <- simulateResiduals(poisModelMM, refit = T) 
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-20-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via Pearson residuals fitted vs.
## 	simulated-refitted
## 
## data:  res
## dispersion = 0.89079, p-value = 0.2948
## alternative hypothesis: two.sided
```

2. **Chi-squared Pearson dispersion test** (two-sided test)


``` r
testDispersion(poisModelMM, type = "PearsonChisq")
```

```
## Note that the Chi2 test on Pearson residuals is biased for MIXED models towards underdispersion. Tests with alternative = two.sided or less are therefore not reliable. If you have random effects in your model, we recommend to test only with alternative = 'greater', i.e. test for overdispersion, or else use the DHARMa default tests. See help for details.
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModelMM
## dispersion = 0.81884, df = 197, p-value = 0.05935
## alternative hypothesis: two.sided
```

3. **Chi-squared Pearson dispersion test** (only overdispersion test - `alternative = "greater"`)


``` r
testDispersion(poisModelMM, type = "PearsonChisq", alternative = "greater")
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModelMM
## dispersion = 0.81884, df = 197, p-value = 0.9703
## alternative hypothesis: greater
```

4. **Simulation-based residual variance dispersion test: conditional simulations**


``` r
res <- simulateResiduals(poisModelMM, refit = F, simulateREs = "conditional")
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-23-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 0.84167, p-value = 0.2869
## alternative hypothesis: two.sided
```

3b. **Simulation-based residual variance dispersion test: unconditional simulations**


``` r
res <- simulateResiduals(poisModelMM, refit = F, simulateREs = "unconditional")
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-24-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 0.66908, p-value = 0.7331
## alternative hypothesis: two.sided
```



## Overdispersed data

Generating data with overdispersion and random intercepts:


``` r
poisDataMM <- createData(sampleSize = 200, intercept = 0, fixedEffects = 1,
                       randomEffectVariance = 1, # added RE variance
                       overdispersion = 1, #  added overdispersion
                       family = poisson())

plot(observedResponse ~ Environment1, col = group, data = poisDataMM)
```

![](index_files/figure-html/unnamed-chunk-25-1.png)<!-- -->

Modeling using `lme4`:


``` r
poisModelMM <- glmer(observedResponse ~ Environment1 + (1|group), family = poisson,
                 data = poisDataMM)
summary(poisModelMM)
```

```
## Generalized linear mixed model fit by maximum likelihood (Laplace
##   Approximation) [glmerMod]
##  Family: poisson  ( log )
## Formula: observedResponse ~ Environment1 + (1 | group)
##    Data: poisDataMM
## 
##       AIC       BIC    logLik -2*log(L)  df.resid 
##     801.4     811.3    -397.7     795.4       197 
## 
## Scaled residuals: 
##     Min      1Q  Median      3Q     Max 
## -2.2328 -0.9363 -0.4312  0.5823  8.6896 
## 
## Random effects:
##  Groups Name        Variance Std.Dev.
##  group  (Intercept) 0.6572   0.8107  
## Number of obs: 200, groups:  group, 10
## 
## Fixed effects:
##              Estimate Std. Error z value Pr(>|z|)    
## (Intercept)    0.2855     0.2674   1.068    0.286    
## Environment1   1.1803     0.1012  11.662   <2e-16 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Correlation of Fixed Effects:
##             (Intr)
## Environmnt1 -0.100
```

### Testing dispersion

Notice that the nonparameric Pearson residuals test presented some warning messages of convergence failure in models refited by the bootstrapping procedure. Convergence and other model fitting problems may arrise when applying parametric bootstrapping in GLMMs, even with a simple GLMM as the one of the example (just one random intercept). Convergence problems tend to be increase for more complex models. 

All tests except the simulation-based unconditional test detected the overdispersion. The conditional simulation-based test presented the highest dispersion statistic (3.56, compared with 2.35 to 2.52 for the Pearson-based tests), while the unconditional test had a non-significant p-value (very low power).

1. **Parametric bootstrap Pearson dispersion test**: 

``` r
res <- simulateResiduals(poisModelMM, refit = T) 
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-27-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via Pearson residuals fitted vs.
## 	simulated-refitted
## 
## data:  res
## dispersion = 2.5227, p-value = 0.007968
## alternative hypothesis: two.sided
```

2. **Chi-squared Pearson dispersion test** (two-sided test)


``` r
testDispersion(poisModelMM, type = "PearsonChisq")
```

```
## Note that the Chi2 test on Pearson residuals is biased for MIXED models towards underdispersion. Tests with alternative = two.sided or less are therefore not reliable. If you have random effects in your model, we recommend to test only with alternative = 'greater', i.e. test for overdispersion, or else use the DHARMa default tests. See help for details.
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModelMM
## dispersion = 2.3472, df = 197, p-value < 2.2e-16
## alternative hypothesis: two.sided
```

3. **Chi-squared Pearson dispersion test** (only overdispersion test - `alternative = "greater"`)

``` r
testDispersion(poisModelMM, type = "PearsonChisq", alternative = "greater")
```

```
## 
## 	Parametric dispersion test via mean Pearson-chisq statistic
## 
## data:  poisModelMM
## dispersion = 2.3472, df = 197, p-value < 2.2e-16
## alternative hypothesis: greater
```


4. **Simulation-based residual variance dispersion test: conditional simulations**

``` r
res <- simulateResiduals(poisModelMM)
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-30-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 3.5565, p-value = 0.007968
## alternative hypothesis: two.sided
```

5. **Simulation-based residual variance dispersion test: unconditional simulations**


``` r
# Simulation-based conditional dispersion test
res <- simulateResiduals(poisModelMM, simulateREs = "unconditional")
testDispersion(res, type = "DHARMa")
```

![](index_files/figure-html/unnamed-chunk-31-1.png)<!-- -->

```
## 
## 	DHARMa nonparametric dispersion test via variance of residuals fitted
## 	vs. simulated
## 
## data:  res
## dispersion = 1.3231, p-value = 0.4382
## alternative hypothesis: two.sided
```



# Session info for code reproducibility 


``` r
sessionInfo()
```

```
## R version 4.6.2 (2026-10-29)
## Platform: aarch64-apple-darwin23
## Running under: macOS Tahoe 26.7.3
## 
## Matrix products: default
## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
## 
## locale:
## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
## 
## time zone: Europe/Berlin
## tzcode source: internal
## 
## attached base packages:
## [1] stats     graphics  grDevices utils     datasets  methods   base     
## 
## other attached packages:
## [1] lme4_2.1-0   Matrix_1.7-6 DHARMa_0.6.0
## 
## loaded via a namespace (and not attached):
##  [1] nlme_3.1-171     cli_3.6.6        knitr_1.52       rlang_1.3.0     
##  [5] xfun_0.62        reformulas_0.4.4 otel_0.3.0       minqa_1.2.8     
##  [9] jsonlite_2.0.0   htmltools_0.5.9  sass_0.4.10      rmarkdown_2.32  
## [13] grid_4.6.2       evaluate_1.0.5   jquerylib_0.1.4  MASS_7.3-66     
## [17] rmdformats_1.0.4 fastmap_1.2.0    yaml_2.3.12      lifecycle_1.0.5 
## [21] bookdown_0.48    compiler_4.6.2   Rcpp_1.1.2       lattice_0.23-1  
## [25] digest_0.6.39    nloptr_2.2.1     R6_2.6.1         Rdpack_2.6.6    
## [29] splines_4.6.2    rbibutils_2.4.1  bslib_0.12.0     tools_4.6.2     
## [33] boot_1.3-32      cachem_1.1.0
```

