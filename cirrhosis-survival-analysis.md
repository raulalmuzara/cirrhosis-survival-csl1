Survival Analysis of patients with cirrhosis from the CSL1 Trial
================
Raul Almuzara

 

------------------------------------------------------------------------

 

## Introduction

 

Between 1962 and 1969, several patients suffering from cirrhosis joined
CSL1, a randomized clinical trial conducted by the Copenhagen Study
Group for Liver Diseases. The aim was to evaluate the effect of
treatment with a drug, prednisone. In total, 488 patients were treated
with either prednisone or placebo. The patients were followed until
September 1974. It is known that some died before that date, so their
survival time from the randomization date is known exactly. Others
withdrew from the trial before September 1974 or were still alive by
then, so their survival time is right-censored.

In the dataset that we will analyze, the following information is given
for each patient:

– *Id*: Patient number

– *Death*: Indicator of right-censoring (0) or known death (1)

– *Time*: Days since randomization

– *Treatment*: Administration of Prednisone or Placebo

– *Sex*: Female or Male

– *Ascites*: Initial amount of fluid in the abdominal cavity: None,
Little or Moderate

– *Age*: Years old at the beginning

– *Prothrombin*: Initial index of blood clotting capacity, measured as
percentage of normal blood clotting

 

First, we will perform a brief exploratory data analysis. Then, we will
perform a statistical analysis using survival analysis techniques. We
will fit Parametric models, Non-Parametric models and Semi-Parametric
models.

 

``` r
library(survival)
```

 

## Statistical Analysis

 

Let’s load the data and store it in the variable dataCSL1.

``` r
dataCSL1 <- read.table(file='csl1.txt', header=TRUE, sep=' ')
```

We are working with data on 488 patients identified with their unique
identification numbers in *Id*. Let’s perform a brief exploratory data
analysis of the other variables.

 

Variable *Death*:

``` r
table(dataCSL1$Death)
```

    ## 
    ##   0   1 
    ## 196 292

``` r
pie(table(dataCSL1$Death), labels=paste0(names(table(dataCSL1$Death)), ' — ', round(100 * table(dataCSL1$Death)/sum(table(dataCSL1$Death)), 2), '%'))
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

We have 292 patients (59.84%) with a known survival time until death and
196 patients (40.16%) with a censored survival time due to their own
withdrawal or the end of the clinical study.

 

Variable *Time*:

``` r
hist(dataCSL1$Time, breaks=100, main='Histogram of Time', xlab='Time (days)', ylab='Number of patients')
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

Above, we see the distribution of times, where one must take into
account that some of them correspond to exact survival times and others
correspond to right-censored times. The minimum observed value is 4 days
and the maximum observed value is 4892 days.

 

Variable *Treatment*:

``` r
table(dataCSL1$Treatment)
```

    ## 
    ##    Placebo Prednisone 
    ##        237        251

``` r
pie(table(dataCSL1$Treatment), labels=paste0(names(table(dataCSL1$Treatment)), ' — ', round(100 * table(dataCSL1$Treatment)/sum(table(dataCSL1$Treatment)), 2), '%'))
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

We see that 251 patients (51.43%) underwent the Prednisone treatment and
237 patients (48.57%) received the Placebo treatment.

 

Variable *Sex*:

``` r
table(dataCSL1$Sex)
```

    ## 
    ## Female   Male 
    ##    198    290

``` r
pie(table(dataCSL1$Sex), labels=paste0(names(table(dataCSL1$Sex)), ' — ', round(100 * table(dataCSL1$Sex)/sum(table(dataCSL1$Sex)), 2), '%'))
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

290 men (59.43%) and 198 women (40.57%) participated in the study.

 

Variable *Ascites*:

``` r
table(dataCSL1$Ascites)
```

    ## 
    ##   Little Moderate     None 
    ##       54       48      386

``` r
pie(table(dataCSL1$Ascites), labels=paste0(names(table(dataCSL1$Ascites)), ' — ', round(100 * table(dataCSL1$Ascites)/sum(table(dataCSL1$Ascites)), 2), '%'))
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

48 patients (9.84%) had a Moderate initial amount of fluid in the
abdomen, 54 patients (11.07%) had a Little and 386 patients (79.10%) had
None.

 

Variable *Age*:

``` r
hist(dataCSL1$Age, breaks=100, main='Histogram of Age', xlab='Age (years)', ylab='Number of patients')
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->

Above, we see the distribution of ages of the patients ranging from a
minimum age of 17 years old to a maximum age of 80 years old.

 

Variable *Prothrombin*:

``` r
hist(dataCSL1$Prothrombin, breaks=100, main='Histogram of Prothrombin', xlab='Prothrombin (%)', ylab='Number of patients')
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

Above, we see the distribution of the prothrombin percentages with
respect to the normal value ranging from a minimum value of 12% to a
maximum value of 135%.

 

Before proceeding to the main analysis, we recode the categorical
variables numerically for use in the models. For *Treatment*,
Prednisone=0 and Placebo=1; for *Sex*, Female=0 and Male=1; and for
*Ascites*, None=0, Little=1 and Moderate=2.

``` r
dataCSL1$Treatment[dataCSL1$Treatment == 'Prednisone'] <- 0
dataCSL1$Treatment[dataCSL1$Treatment == 'Placebo'] <- 1
dataCSL1$Treatment <- as.double(dataCSL1$Treatment)
treatment_names <- c('Prednisone', 'Placebo')

dataCSL1$Sex[dataCSL1$Sex == 'Female'] <- 0
dataCSL1$Sex[dataCSL1$Sex == 'Male'] <- 1
dataCSL1$Sex <- as.double(dataCSL1$Sex)
sex_names <- c('Female', 'Male')

dataCSL1$Ascites[dataCSL1$Ascites == 'None'] <- 0
dataCSL1$Ascites[dataCSL1$Ascites == 'Little'] <- 1
dataCSL1$Ascites[dataCSL1$Ascites == 'Moderate'] <- 2
dataCSL1$Ascites <- as.double(dataCSL1$Ascites)
ascites_names <- c('None', 'Little', 'Moderate')
```

Now that we have a good understanding of the dataset’s content, we can
proceed to the application of some more advanced techniques from the
statistical theory of survival analysis.

 

------------------------------------------------------------------------

### Parametric models

------------------------------------------------------------------------

 

A parametric model is a model whose information is represented by a
finite set of parameters. We assume a distribution to model the data and
we look for an estimation of the parameters.

In this section, we will fit accelerated failure time models assuming a
Weibull distribution. First, we will fit models that only have one of
the five covariates. Then, we will fit a model with all five covariates
simultaneously. Finally, we will fit a model with all covariates and
also an extra term to account for the suspected interaction of two
specific covariates.

``` r
extract_aft_metrics <- function(model)
{
  sum_mod <- summary(model)
  coefs   <- coef(model)
  se      <- sum_mod$table[names(coefs), 2]
  p_vals  <- sum_mod$table[names(coefs), 4]
  
  af      <- exp(coefs)
  af_low  <- exp(coefs - 1.96 * se)
  af_high <- exp(coefs + 1.96 * se)
  
  df <- data.frame(
    Coefficient = round(coefs, 4),
    p_value = round(p_vals, 4),
    AF = round(af, 4),
    AF_CI = paste0("(", round(af_low, 4), ", ", round(af_high, 4), ")")
  )
  return(df)
}
```

We start by creating a survival object that records the observed
follow-up time and whether death was observed or the time was
right-censored.

``` r
csl1.surv <- with(dataCSL1, Surv(Time, Death))
```

Models with just one covariate:

``` r
aft.treatment <- survreg(csl1.surv~Treatment, data=dataCSL1, dist='weibull')
aft.sex <- survreg(csl1.surv~Sex, data=dataCSL1, dist='weibull')
aft.ascites <- survreg(csl1.surv~Ascites, data=dataCSL1, dist='weibull')
aft.age <- survreg(csl1.surv~Age, data=dataCSL1, dist='weibull')
aft.prothrombin <- survreg(csl1.surv~Prothrombin, data=dataCSL1, dist='weibull')
```

Metrics for the model with just *Treatment* as covariate:

``` r
print(extract_aft_metrics(aft.treatment))
```

    ##             Coefficient p_value        AF                 AF_CI
    ## (Intercept)      7.7969  0.0000 2433.0848 (1983.478, 2984.6066)
    ## Treatment       -0.1141  0.4295    0.8922       (0.6723, 1.184)

Metrics for the model with just *Sex* as covariate:

``` r
print(extract_aft_metrics(aft.sex))
```

    ##             Coefficient p_value        AF                  AF_CI
    ## (Intercept)      7.9033  0.0000 2706.1642 (2147.6056, 3409.9951)
    ## Sex             -0.2768  0.0625    0.7582       (0.5666, 1.0145)

Metrics for the model with just *Ascites* as covariate:

``` r
print(extract_aft_metrics(aft.ascites))
```

    ##             Coefficient p_value        AF                  AF_CI
    ## (Intercept)      7.9499       0 2835.3051 (2413.3291, 3331.0645)
    ## Ascites         -0.7627       0    0.4664       (0.3845, 0.5658)

Metrics for the model with just *Age* as covariate:

``` r
print(extract_aft_metrics(aft.age))
```

    ##             Coefficient p_value        AF                     AF_CI
    ## (Intercept)     11.1152       0 67184.837 (25187.2074, 179210.1143)
    ## Age             -0.0566       0     0.945          (0.9303, 0.9599)

Metrics for the model with just *Prothrombin* as covariate:

``` r
print(extract_aft_metrics(aft.prothrombin))
```

    ##             Coefficient p_value       AF                 AF_CI
    ## (Intercept)      6.4960       0 662.4836 (427.7785, 1025.9618)
    ## Prothrombin      0.0181       0   1.0182      (1.0117, 1.0248)

The univariable AFT models show that *Ascites*, *Age* and *Prothrombin*
are statistically significant features in their respective models since
p-values are way below 0.05, so, in isolation, they might work as decent
predictors of survival time. In these models, each one-level increase in
*Ascites* is associated with an estimated acceleration factor of about
0.4664 (we deduce that a higher amount of fluid in the abdominal cavity
reduces the patient’s survival time), each additional year of *Age* with
an acceleration factor of about 0.9450 (we deduce that a higher age
reduces the patient’s survival time), and each additional percentage
point of *Prothrombin* with an acceleration factor of about 1.0182 (we
deduce that a higher blood clotting index favors survival time).

On the other hand, the univariable model with *Sex* as covariate does
not clearly present this feature as significant since its p-value is
slightly above 0.05. The univariable model for *Treatment* suggests an
even less likely statistically significant difference between treatments
given its high p-value. However, this does not mean that they are
irrelevant variables. This is an incomplete picture caused by ignoring
clinical confounding and subgroup differences. We will see that the role
these variables play changes when we consider them in conjunction with
the other variables and when we examine interaction effects.

 

The next step is to analyze a model with all covariates (with no extra
interaction terms).

``` r
aft.fullnoint <- survreg(csl1.surv~Treatment+Sex+Ascites+Age+Prothrombin, data=dataCSL1, dist='weibull')
```

Metrics for the model with all covariates without interaction:

``` r
print(extract_aft_metrics(aft.fullnoint))
```

    ##             Coefficient p_value         AF                     AF_CI
    ## (Intercept)     10.5019  0.0000 36384.5827 (12858.7859, 102952.0103)
    ## Treatment       -0.0468  0.7186     0.9543          (0.7399, 1.2308)
    ## Sex             -0.5817  0.0000     0.5589          (0.4253, 0.7345)
    ## Ascites         -0.5277  0.0000     0.5900          (0.4885, 0.7125)
    ## Age             -0.0545  0.0000     0.9469          (0.9332, 0.9609)
    ## Prothrombin      0.0144  0.0000     1.0145           (1.0081, 1.021)

After adjustment for the five covariates, *Sex* becomes a clearly
significant feature with a very low p-value in the significance test and
the estimated acceleration factor for *Sex* is about 0.5589 (this
indicates shorter survival time for men conditional on the other model
variables). *Ascites*, *Age* and *Prothrombin* remain statistically
associated with survival time. However, the *Treatment* variable, which
is key in this clinical study, remains statistically non-significant, at
least in the models trained directly using data from all available
patients. Actually, Prednisone may not work the same way in all types of
patients. Therefore, the average effect may not be significant, but
identifying those patient groups that experience significant effects
provides very valuable information. This motivates the interaction model
below.

 

Here is a model with all covariates, while accounting for an interaction
between *Treatment* and *Ascites*.

``` r
aft.fullint <- survreg(csl1.surv~Treatment*Ascites+Sex+Age+Prothrombin, data=dataCSL1, dist='weibull')
```

Metrics for the model with all covariates and an interaction between
*Treatment* and *Ascites*:

``` r
print(extract_aft_metrics(aft.fullint))
```

    ##                   Coefficient p_value         AF                    AF_CI
    ## (Intercept)           10.4038  0.0000 32985.0667 (11825.6158, 92004.9022)
    ## Treatment             -0.2727  0.0672     0.7613         (0.5685, 1.0195)
    ## Ascites               -0.8008  0.0000     0.4490         (0.3506, 0.5749)
    ## Sex                   -0.5495  0.0001     0.5772         (0.4407, 0.7562)
    ## Age                   -0.0513  0.0000     0.9500         (0.9364, 0.9638)
    ## Prothrombin            0.0144  0.0000     1.0145           (1.008, 1.021)
    ## Treatment:Ascites      0.5430  0.0027     1.7212          (1.207, 2.4545)

In this model, the coefficient for *Treatment* is the
Placebo-versus-Prednisone contrast when *Ascites* = 0 (None), while the
*Treatment*:*Ascites* coefficient describes how that contrast changes
for each increase in the ordinal *Ascites* score. The interaction
acceleration factor is around 1.7212 and statistically significant
(p-value way lower than 0.05 in the significance test), suggesting that
the treatment association becomes more favorable to Placebo as the
*Ascites* score increases. This could be statistical evidence of
treatment-effect heterogeneity.

 

We show the Akaike Information Criterion for each model and we see that
the model with all covariates and the interaction effect between
*Treatment* and *Ascites* has the lowest (best) AIC. The improved model
fit from adding terms outweighs the penalty for increased model
complexity.

``` r
AIC(aft.treatment, aft.sex, aft.ascites, aft.age, aft.prothrombin, aft.fullnoint, aft.fullint)
```

    ##                 df      AIC
    ## aft.treatment    3 5070.328
    ## aft.sex          3 5067.415
    ## aft.ascites      3 5020.991
    ## aft.age          3 5015.634
    ## aft.prothrombin  3 5038.534
    ## aft.fullnoint    7 4948.401
    ## aft.fullint      8 4941.273

 

For clinical interpretation of the interaction model, we calculate the
model-based Placebo-versus-Prednisone acceleration factor at each level
of *Ascites*.

``` r
aft_treatment_by_ascites <- function(model)
{
  b <- coef(model)
  V <- vcov(model)[names(b), names(b), drop=FALSE]
  ascites_levels <- 0:2
  ascites_names <- c('None', 'Little', 'Moderate')

  out <- lapply(seq_along(ascites_levels), function(i) {
    a <- ascites_levels[i]
    L <- setNames(rep(0, length(b)), names(b))
    L['Treatment'] <- 1
    L['Treatment:Ascites'] <- a

    est <- sum(L * b)
    se <- sqrt(drop(t(L) %*% V %*% L))
    z <- est / se

    data.frame(
      Ascites = ascites_names[i],
      log_time_ratio = est,
      AF_Placebo_vs_Prednisone = exp(est),
      CI_low = exp(est - 1.96 * se),
      CI_high = exp(est + 1.96 * se),
      p_value = 2 * pnorm(-abs(z))
    )
  })

  out <- do.call(rbind, out)
  out[, -1] <- lapply(out[, -1], round, 4)
  out
}

aft_treatment_effects <- aft_treatment_by_ascites(aft.fullint)
aft_treatment_effects
```

    ##    Ascites log_time_ratio AF_Placebo_vs_Prednisone CI_low CI_high p_value
    ## 1     None        -0.2727                   0.7613 0.5685  1.0195  0.0672
    ## 2   Little         0.2703                   1.3104 0.9442  1.8186  0.1059
    ## 3 Moderate         0.8134                   2.2555 1.2163  4.1827  0.0098

Although some p-values are not very conclusive because the patient
sample is not very large, the estimated Placebo-versus-Prednisone
acceleration factor is about 0.7613 for patients with None *Ascites*,
1.3104 for patients with Little *Ascites* and 2.2555 for patients with
Moderate *Ascites*. Thus, the point estimates seem to favor Prednisone
for the None *Ascites* group and Placebo for the Little *Ascites* and
Moderate *Ascites* groups.

 

The following plot compares AFT survival curves for each *Treatment* by
*Ascites* profile. *Sex* is held at Female, while *Age* and
*Prothrombin* are held at their sample medians.

``` r
profile_data <- expand.grid(Treatment=c(0, 1), Ascites=0:2)
profile_data$Sex <- 0
profile_data$Age <- median(dataCSL1$Age)
profile_data$Prothrombin <- median(dataCSL1$Prothrombin)
profile_data$label <- paste(treatment_names[profile_data$Treatment + 1],
                            ascites_names[profile_data$Ascites + 1], sep=' — ')

profile_scales <- predict(aft.fullint, newdata=profile_data, type='response')
time_grid <- seq(0, max(dataCSL1$Time), length.out=300)
profile_survival_aft <- sapply(profile_scales, function(sc) {
  pweibull(time_grid, shape=1/aft.fullint$scale, scale=sc, lower.tail=FALSE)
})
curve_cols <- rep(c('steelblue', 'darkorange', 'firebrick'), each=2)
curve_lty <- rep(c(1, 2), 3)
matplot(time_grid, profile_survival_aft, type='l', lwd=2, lty=curve_lty, col=curve_cols,
        ylim=c(0, 1), xlab='Time (days)', ylab='Predicted survival probability',
        main='AFT predictions by Treatment and Ascites')
legend('topright', legend=profile_data$label, col=curve_cols, lty=curve_lty, lwd=2, cex=0.75)
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

For the three groups of patients classified by their level of *Ascites*,
differences in survival probability are observed. Prednisone appears to
be effective in patients with None *Ascites*, while it does not benefit
patients with Little *Ascites* or Moderate *Ascites*.

 

------------------------------------------------------------------------

### Non-Parametric models

------------------------------------------------------------------------

 

Non-parametric survival methods estimate survival patterns without
specifying a particular survival time distribution.

 

First, considering just *Treatment*, we plot the Kaplan-Meier survival
curves and test their separation.

``` r
km.treatment <- survfit(
  Surv(Time, Death) ~ factor(Treatment, levels=c(0, 1), labels=treatment_names),
  data=dataCSL1
)
plot(km.treatment, mark.time=FALSE, conf.int=FALSE, lwd=2, col=c('steelblue', 'darkorange'),
     main='Kaplan–Meier curves by Treatment', xlab='Time (days)', ylab='Survival probability')
legend('topright', legend=treatment_names, col=c('steelblue', 'darkorange'), lwd=2)
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-30-1.png)<!-- -->

``` r
logrank.treatment <- survdiff(
  Surv(Time, Death) ~ factor(Treatment, levels=c(0, 1), labels=treatment_names),
  data=dataCSL1
)
logrank.treatment
```

    ## Call:
    ## survdiff(formula = Surv(Time, Death) ~ factor(Treatment, levels = c(0, 
    ##     1), labels = treatment_names), data = dataCSL1)
    ## 
    ##                                                                            N
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Prednisone 251
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Placebo    237
    ##                                                                          Observed
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Prednisone      142
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Placebo         150
    ##                                                                          Expected
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Prednisone      149
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Placebo         143
    ##                                                                          (O-E)^2/E
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Prednisone     0.355
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Placebo        0.371
    ##                                                                          (O-E)^2/V
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Prednisone     0.728
    ## factor(Treatment, levels = c(0, 1), labels = treatment_names)=Placebo        0.728
    ## 
    ##  Chisq= 0.7  on 1 degrees of freedom, p= 0.4

The log-rank p-value is way over 0.05 in the case of including only
*Treatment*, so the comparison does not show at all a statistically
significant difference between Prednisone and Placebo for the full
sample. We will fix that later by breaking down the analysis by
*Ascites*.

 

We next compare the Kaplan–Meier curves by *Sex*.

``` r
km.sex <- survfit(
  Surv(Time, Death) ~ factor(Sex, levels=c(0, 1), labels=sex_names),
  data=dataCSL1
)
plot(km.sex, mark.time=FALSE, conf.int=FALSE, lwd=2, col=c('lightpink', 'lightblue'),
     main='Kaplan–Meier curves by Sex', xlab='Time (days)', ylab='Survival probability')
legend('topright', legend=sex_names, col=c('lightpink', 'lightblue'), lwd=2)
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

``` r
logrank.sex <- survdiff(
  Surv(Time, Death) ~ factor(Sex, levels=c(0, 1), labels=sex_names),
  data=dataCSL1
)
logrank.sex
```

    ## Call:
    ## survdiff(formula = Surv(Time, Death) ~ factor(Sex, levels = c(0, 
    ##     1), labels = sex_names), data = dataCSL1)
    ## 
    ##                                                            N Observed Expected
    ## factor(Sex, levels = c(0, 1), labels = sex_names)=Female 198      111      127
    ## factor(Sex, levels = c(0, 1), labels = sex_names)=Male   290      181      165
    ##                                                          (O-E)^2/E (O-E)^2/V
    ## factor(Sex, levels = c(0, 1), labels = sex_names)=Female      2.00      3.55
    ## factor(Sex, levels = c(0, 1), labels = sex_names)=Male        1.54      3.55
    ## 
    ##  Chisq= 3.5  on 1 degrees of freedom, p= 0.06

The log-rank p-value in the case of including only *Sex* does not cross
the conventional 0.05 threshold, although there seems to be a slight
consistent and noticeable difference between curves, with men having a
lower survival time.

 

We now compare the Kaplan–Meier curves by *Ascites*.

``` r
km.ascites <- survfit(
  Surv(Time, Death) ~ factor(Ascites, levels=0:2, labels=ascites_names),
  data=dataCSL1
)
plot(km.ascites, mark.time=FALSE, conf.int=FALSE, lwd=2,
     col=c('darkgreen', 'darkorange', 'firebrick'),
     main='Kaplan–Meier curves by Ascites', xlab='Time (days)', ylab='Survival probability')
legend('topright', legend=ascites_names,
       col=c('darkgreen', 'darkorange', 'firebrick'), lwd=2)
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-32-1.png)<!-- -->

``` r
logrank.ascites <- survdiff(
  Surv(Time, Death) ~ factor(Ascites, levels=0:2, labels=ascites_names),
  data=dataCSL1
)
logrank.ascites
```

    ## Call:
    ## survdiff(formula = Surv(Time, Death) ~ factor(Ascites, levels = 0:2, 
    ##     labels = ascites_names), data = dataCSL1)
    ## 
    ##                                                                  N Observed
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=None     386      211
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Little    54       39
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Moderate  48       42
    ##                                                                Expected
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=None        251.9
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Little       26.2
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Moderate     14.0
    ##                                                                (O-E)^2/E
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=None          6.63
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Little        6.30
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Moderate     56.17
    ##                                                                (O-E)^2/V
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=None         48.66
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Little        6.94
    ## factor(Ascites, levels = 0:2, labels = ascites_names)=Moderate     59.60
    ## 
    ##  Chisq= 69.9  on 2 degrees of freedom, p= 7e-16

The *Ascites* curves show a much stronger separation. The log-rank
p-value in the case of including only *Ascites* shows that the
difference between groups is very significant.

 

Now, we compare *Treatment* within each *Ascites* level, which gives key
insights in this dataset.

``` r
treatment_logrank_by_ascites <- do.call(rbind, lapply(0:2, function(a) {
  d <- subset(dataCSL1, Ascites == a)
  lr <- survdiff(
    Surv(Time, Death) ~ factor(Treatment, levels=0:1, labels=treatment_names),
    data=d
  )
  data.frame(
    Ascites=ascites_names[a + 1],
    N=nrow(d),
    Deaths=sum(d$Death),
    Prednisone_n=sum(d$Treatment == 0),
    Placebo_n=sum(d$Treatment == 1),
    chisq=lr$chisq,
    p_value=pchisq(lr$chisq, df=1, lower.tail=FALSE)
  )
}))
treatment_logrank_by_ascites
```

    ##    Ascites   N Deaths Prednisone_n Placebo_n    chisq    p_value
    ## 1     None 386    211          191       195 5.419229 0.01991615
    ## 2   Little  54     39           34        20 1.996660 0.15764630
    ## 3 Moderate  48     42           26        22 5.191722 0.02269472

``` r
old_par <- par(mfrow=c(1, 3), mar=c(4, 4, 3, 1))
for (a in 0:2) {
  d <- subset(dataCSL1, Ascites == a)
  fit <- survfit(
    Surv(Time, Death) ~ factor(Treatment, levels=0:1, labels=treatment_names),
    data=d
  )
  plot(fit, mark.time=FALSE, conf.int=FALSE, lwd=2,
       col=c('steelblue', 'darkorange'),
       main=paste('Ascites:', ascites_names[a + 1]),
       xlab='Time (days)', ylab='Survival probability')
  legend('topright', legend=treatment_names,
         col=c('steelblue', 'darkorange'), lwd=2, cex=0.75)
}
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

``` r
par(old_par)
```

Although the dataset is small, it is now clearer that *Treatment* seems
to be an important variable, but it must be analyzed for each type of
*Ascites* rather than directly on the entire dataset.

 

The following plot shows all six *Treatment* by *Ascites* Kaplan–Meier
curves using the observed patients in each subgroup.

``` r
km.treatment_ascites <- survfit(
  Surv(Time, Death) ~ interaction(
    factor(Ascites, levels=0:2, labels=ascites_names),
    factor(Treatment, levels=0:1, labels=treatment_names),
    sep=' — ', lex.order=TRUE
  ),
  data=dataCSL1
)
plot(km.treatment_ascites, mark.time=FALSE, conf.int=FALSE,
     col=curve_cols, lty=curve_lty, lwd=2, ylim=c(0, 1),
     main='Kaplan–Meier survival by Treatment and Ascites',
     xlab='Time (days)', ylab='Survival probability')
legend('topright', legend=profile_data$label, col=curve_cols,
       lty=curve_lty, lwd=2, cex=0.7, bg='white')
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-35-1.png)<!-- -->

Prednisone works well in patients with None *Ascites*, but it may not be
useful in patients with Little *Ascites* or Moderate *Ascites*.

 

------------------------------------------------------------------------

### Semi-Parametric models

------------------------------------------------------------------------

 

A semi-parametric model is a model with parametric and non-parametric
components. In this section, we will fit Cox proportional hazards models
and analyze the results.

 

We first obtain univariable estimates.

``` r
cox_univ_vars <- c('Treatment', 'Sex', 'Ascites', 'Age', 'Prothrombin')
cox_univ_models <- setNames(lapply(cox_univ_vars, function(v) {
  coxph(as.formula(paste('Surv(Time, Death) ~', v)), data=dataCSL1, ties='efron')
}), cox_univ_vars)

cox_univ_table <- do.call(rbind, lapply(names(cox_univ_models), function(v) {
  fit <- cox_univ_models[[v]]
  b <- coef(fit)[1]
  se <- sqrt(vcov(fit)[1, 1])
  data.frame(
    Variable=v,
    HR=exp(b),
    CI_low=exp(b - 1.96 * se),
    CI_high=exp(b + 1.96 * se),
    p_value=2 * pnorm(-abs(b / se))
  )
}))
cox_univ_table[, -1] <- lapply(cox_univ_table[, -1], round, 4)
cox_univ_table
```

    ##                Variable     HR CI_low CI_high p_value
    ## Treatment     Treatment 1.1050 0.8782  1.3904  0.3941
    ## Sex                 Sex 1.2547 0.9903  1.5898  0.0603
    ## Ascites         Ascites 1.8982 1.6168  2.2285  0.0000
    ## Age                 Age 1.0488 1.0353  1.0625  0.0000
    ## Prothrombin Prothrombin 0.9854 0.9803  0.9906  0.0000

As expected, in isolation, using the full dataset, *Ascites* (more
ascites reduces lifespan), *Age* (more age means less expected survival)
and *Prothrombin* (more blood clotting index increases survival time)
are significant on their own. On the contrary, *Sex* is almost
significant and *Treatment* is not significant at all, but we can do
better.

 

Now, we fit an adjusted model with all covariates, but without the
*Treatment* by *Ascites* interaction.

``` r
cox.fullnoint <- coxph(
  Surv(Time, Death) ~ Treatment + Sex + Ascites + Age + Prothrombin,
  data=dataCSL1, ties='efron', x=TRUE
)
summary(cox.fullnoint)
```

    ## Call:
    ## coxph(formula = Surv(Time, Death) ~ Treatment + Sex + Ascites + 
    ##     Age + Prothrombin, data = dataCSL1, ties = "efron", x = TRUE)
    ## 
    ##   n= 488, number of events= 292 
    ## 
    ##                  coef exp(coef)  se(coef)      z Pr(>|z|)    
    ## Treatment    0.067905  1.070264  0.117816  0.576    0.564    
    ## Sex          0.523091  1.687236  0.126642  4.130 3.62e-05 ***
    ## Ascites      0.480321  1.616594  0.087245  5.505 3.68e-08 ***
    ## Age          0.049295  1.050531  0.006741  7.313 2.61e-13 ***
    ## Prothrombin -0.012866  0.987217  0.002906 -4.428 9.52e-06 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ##             exp(coef) exp(-coef) lower .95 upper .95
    ## Treatment      1.0703     0.9343    0.8496    1.3483
    ## Sex            1.6872     0.5927    1.3164    2.1626
    ## Ascites        1.6166     0.6186    1.3625    1.9181
    ## Age            1.0505     0.9519    1.0367    1.0645
    ## Prothrombin    0.9872     1.0129    0.9816    0.9929
    ## 
    ## Concordance= 0.695  (se = 0.017 )
    ## Likelihood ratio test= 129.5  on 5 df,   p=<2e-16
    ## Wald test            = 131.7  on 5 df,   p=<2e-16
    ## Score (logrank) test = 139.6  on 5 df,   p=<2e-16

``` r
print(cox.zph(cox.fullnoint))
```

    ##             chisq df     p
    ## Treatment   0.201  1 0.654
    ## Sex         2.520  1 0.112
    ## Ascites     4.380  1 0.036
    ## Age         0.604  1 0.437
    ## Prothrombin 3.515  1 0.061
    ## GLOBAL      8.189  5 0.146

In the adjusted Cox model without interaction, the hazard is higher for
the male *Sex*, increases with more severe *Ascites*, increases with
greater *Age*, and decreases with more *Prothrombin*. However, the
estimated hazard ratio for *Treatment* has a large p-value, so the
average *Treatment* contrast is again not statistically significant.
Furthermore, the proportional hazards assumption seems to be violated
with *Ascites* in the score test.

 

Now, we fit an adjusted model with the *Treatment* by *Ascites*
interaction.

``` r
cox.fullint <- coxph(
  Surv(Time, Death) ~ Treatment * Ascites + Sex + Age + Prothrombin,
  data=dataCSL1, ties='efron', x=TRUE
)
summary(cox.fullint)
```

    ## Call:
    ## coxph(formula = Surv(Time, Death) ~ Treatment * Ascites + Sex + 
    ##     Age + Prothrombin, data = dataCSL1, ties = "efron", x = TRUE)
    ## 
    ##   n= 488, number of events= 292 
    ## 
    ##                        coef exp(coef)  se(coef)      z Pr(>|z|)    
    ## Treatment          0.273034  1.313945  0.136658  1.998  0.04572 *  
    ## Ascites            0.734473  2.084383  0.116348  6.313 2.74e-10 ***
    ## Sex                0.500008  1.648734  0.126643  3.948 7.88e-05 ***
    ## Age                0.046915  1.048033  0.006709  6.992 2.70e-12 ***
    ## Prothrombin       -0.012973  0.987111  0.002950 -4.398 1.09e-05 ***
    ## Treatment:Ascites -0.492827  0.610897  0.166126 -2.967  0.00301 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ##                   exp(coef) exp(-coef) lower .95 upper .95
    ## Treatment            1.3139     0.7611    1.0052    1.7175
    ## Ascites              2.0844     0.4798    1.6594    2.6183
    ## Sex                  1.6487     0.6065    1.2863    2.1132
    ## Age                  1.0480     0.9542    1.0343    1.0619
    ## Prothrombin          0.9871     1.0131    0.9814    0.9928
    ## Treatment:Ascites    0.6109     1.6369    0.4411    0.8460
    ## 
    ## Concordance= 0.7  (se = 0.017 )
    ## Likelihood ratio test= 138.4  on 6 df,   p=<2e-16
    ## Wald test            = 148.6  on 6 df,   p=<2e-16
    ## Score (logrank) test = 162.3  on 6 df,   p=<2e-16

``` r
print(cox.zph(cox.fullint))
```

    ##                    chisq df     p
    ## Treatment         0.0444  1 0.833
    ## Ascites           3.4182  1 0.064
    ## Sex               3.0054  1 0.083
    ## Age               0.6683  1 0.414
    ## Prothrombin       3.1470  1 0.076
    ## Treatment:Ascites 0.3716  1 0.542
    ## GLOBAL            8.4250  6 0.209

In the interaction model, the *Treatment* coefficient is the
Placebo-versus-Prednisone log hazard ratio for patients with None
*Ascites*. The *Treatment*:*Ascites* coefficient tells us how this log
hazard ratio changes at each ordinal level. In view of the p-value, the
interaction term is statistically significant (in fact, all of the terms
are) and this suggests that the Placebo-versus-Prednisone hazard ratio
changes with *Ascites* level. Additionally, in this model, the
proportional hazards assumption seems to hold fine for all covariates
and globally.

 

AIC also seems to be better for the interaction model than for the model
with no interaction.

``` r
AIC(cox.fullnoint, cox.fullint)
```

    ##               df      AIC
    ## cox.fullnoint  5 3058.429
    ## cox.fullint    6 3051.471

 

Now, we obtain the Placebo-versus-Prednisone hazard ratios within each
level of *Ascites* for the interaction model.

``` r
cox_treatment_by_ascites <- function(model)
{
  b <- coef(model)
  V <- vcov(model)[names(b), names(b), drop=FALSE]
  ascites_levels <- 0:2
  ascites_names <- c('None', 'Little', 'Moderate')

  out <- lapply(seq_along(ascites_levels), function(i) {
    a <- ascites_levels[i]
    L <- setNames(rep(0, length(b)), names(b))
    L['Treatment'] <- 1
    L['Treatment:Ascites'] <- a
    est <- sum(L * b)
    se <- sqrt(drop(t(L) %*% V %*% L))
    data.frame(
      Ascites=ascites_names[i],
      HR_Placebo_vs_Prednisone=exp(est),
      CI_low=exp(est - 1.96 * se),
      CI_high=exp(est + 1.96 * se),
      p_value=2 * pnorm(-abs(est / se))
    )
  })
  out <- do.call(rbind, out)
  out[, -1] <- lapply(out[, -1], round, 4)
  out
}

cox_treatment_effects <- cox_treatment_by_ascites(cox.fullint)
cox_treatment_effects
```

    ##    Ascites HR_Placebo_vs_Prednisone CI_low CI_high p_value
    ## 1     None                   1.3139 1.0052  1.7175  0.0457
    ## 2   Little                   0.8027 0.5940  1.0847  0.1525
    ## 3 Moderate                   0.4904 0.2781  0.8646  0.0138

The estimated Placebo-versus-Prednisone hazard ratio is about 1.3139 for
None *Ascites*, 0.8027 for Little, and 0.4904 for Moderate. Despite
having a small sample size of patients, there is some significant
statistical evidence of the fact that Prednisone has different effects
depending on the level of *Ascites* and, in particular, it is an
effective drug if the patient has None *Ascites*.

 

We also plot the Cox model predicted survival curves for the same six
representative profiles used previously. The plot focuses on how the
fitted *Treatment* contrast changes across *Ascites* values.

``` r
cox_survival_profiles <- survfit(
  cox.fullint,
  newdata=profile_data[, c('Treatment', 'Ascites', 'Sex', 'Age', 'Prothrombin')]
)
plot(cox_survival_profiles, mark.time=FALSE, conf.int=FALSE, lwd=2,
     col=curve_cols, lty=curve_lty, ylim=c(0, 1),
     main='Cox predictions by Treatment and Ascites',
     xlab='Time (days)', ylab='Predicted survival probability')
legend('topright', legend=profile_data$label, col=curve_cols,
       lty=curve_lty, lwd=2, cex=0.75)
```

![](cirrhosis-survival-analysis_files/figure-gfm/unnamed-chunk-41-1.png)<!-- -->

We see the higher survival curve with Prednisone in patients with None
*Ascites* and the higher survival curves with Placebo in patients with
Little *Ascites* or Moderate *Ascites*.

 

## Conclusion

 

The three approaches (parametric, non-parametric and semi-parametric)
use different statistical tools, but they essentially yield the same
findings. Even though the statistical evidence would be more conclusive
if the patient cohort were larger, we have been able to extract valuable
information about the influence of each variable on survival time.

When examining the covariates individually across the entire dataset, we
observed that, in general, higher *Ascites*, higher *Age*, and lower
*Prothrombin* were associated with shorter survival time. A weak
association was also observed for *Sex*, showing that being male was
associated with shorter survival time. However, the *Treatment* variable
did not initially appear to be significant.

By including all covariates and considering *Treatment* by *Ascites* (or
an interaction between both), the true effect was revealed. Prednisone
is indeed an effective drug, but only for patients with None *Ascites*.
