# Denominator Degrees of Freedom

Denominator degrees of freedom using Satterthwaite method

## Usage

``` r
ddf(fit, L = diag(1, length(coef(fit))))
```

## Arguments

- fit:

  model fit from
  [`fastlmm()`](http://gabrielhoffman.github.io/fastglmm/reference/fastlmm.md)
  or
  [`fastglmm()`](http://gabrielhoffman.github.io/fastglmm/reference/fastglmm.md)

- L:

  matrix of coefficient contrasts, one per \_row\_

## Value

array, denominator degrees of freedom for each contrast (i.e. \_row\_)

## Examples

``` r
library(MASS)

# GLMM via PQL
fit <- fastglmm(y ~ trt + I(week > 2) + (1 | ID),
   family = binomial(), data = bacteria)

# denominator degrees of freedom 
# used for hypothesis testing below
ddf(fit)
#> [1] 271.6314 131.9963 139.6270 492.0855

# summarize fit
summary(fit)
#> Generalized linear mixed model fit by PQL ['fastglmm']
#>  Family: binomial  ( logit )
#>  Formula: y ~ trt + I(week > 2) + (1 | ID)
#> 
#> Coefficients:
#>                 Estimate Std. Error    df t value Pr(>|t|)    
#> (Intercept)       3.4756     0.6844 271.6  5.0785 7.08e-07 ***
#> trtdrug          -1.2652     0.8610 132.0 -1.4693 0.144125    
#> trtdrug+         -0.7730     0.8612 139.6 -0.8976 0.370940    
#> I(week > 2)TRUE  -1.6363     0.4600 492.1 -3.5574 0.000411 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual df: 188.2 
#> 
#> Variance components:
#>   sigSq_g: 2.29
#>   sigSq_e: 5.22
#>   delta:   2.28
```
