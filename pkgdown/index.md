<!-- Generated from index.Rmd.orig by precompute/precompile.R. Edit the .orig file, not this one. -->

# apesens <img src="man/figures/logo.svg" align="right" height="138" alt="" />



<p class="lead">How strong would an omitted variable have to be to change
the conclusion of a probit model? <code>apesens</code> answers on the scale
researchers report: the effect on the probability of the outcome.</p>

<div class="home-actions">
<a class="btn btn-primary" href="articles/get-started.html">Get started</a>
<a class="btn btn-outline-primary" href="articles/labor-supply.html">Worked example</a>
<a class="btn btn-outline-primary" href="articles/how-strong.html">The ideas in plain words</a>
</div>

## What it does

A probit estimate can be biased by a variable that is not in the data. A
sensitivity analysis does not remove that worry. It replaces it with a
question that can be discussed: *how strong would such a variable have to
be, and is a variable that strong plausible?*

`apesens` is an R package that carries out this analysis for probit models.
It follows the logic of Cinelli and Hazlett's (2020) analysis for linear
regression, and applies it to the two quantities that applied work with
binary outcomes reports:

- the **average partial effect** (APE): by how many percentage points the
  probability of the outcome changes with the treatment, on average;
- the **average interaction effect** (AIE): by how much the effect of one
  variable changes with another.

It implements the methods of Taylor, Wulff and Würtz (in preparation).

## Why it exists

Sensitivity analysis is well developed for linear regression. For a binary
outcome, the usual workaround is to fit a linear probability model and
analyze that. The workaround can mislead even when the two models agree on
the effect.



In the example below, the effect of schooling on a woman's probability of
working is 0.039 in the probit and 0.038 in
the linear model. Yet the linear analysis says an omitted variable must
explain 17% of both treatment and outcome to remove the effect,
and the probit analysis says 24%. The two models measure the
strength of an omitted variable on different scales, so the same words
describe different confounders.
[Why not a linear probability model?](articles/why-not-lpm.html) shows where
the difference comes from.

## Install

```r
# install.packages("remotes")
remotes::install_github("jespernwulff/apesens")
```

## One call

Does schooling raise the probability that a married woman works? Fit the
probit as usual, then ask what the effect would be if an omitted variable
(ability, say) were as strong as an observed one: work experience.


``` r
library(apesens)

fit <- glm(inlf ~ educ + nwifeinc + exper + exper2 + age + kidslt6 + kidsge6,
           family = binomial("probit"), data = mroz)

apesens(fit, treatment = "educ",
        benchmark = list(experience = c("exper", "exper2")),
        mode = "observable", k = c(1, 2, 3))
```


```
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 753
#>   treatment : educ (continuous)
#>   benchmark : experience = {exper, exper2}  [grouped]
#>   mode      : observable
#>   engine    : closed_form
#>   naive APE : 0.0394  (SE 0.0073, t 5.41)
#> 
#>   Observable-strength benchmark (worst-case sign per (k)):
#> 
#>   benchmark kT kY      ape       se      t r2_T_ach r2_Y_ach capped
#>  experience  1  1 0.027130 0.007358 3.6873  0.03288   0.2172  FALSE
#>  experience  2  2 0.014462 0.007479 1.9337  0.06577   0.4345  FALSE
#>  experience  3  3 0.001333 0.007650 0.1742  0.09865   0.6517  FALSE
#> 
#>   se and t take the benchmark's estimated strength as given;
#>   bootstrap = TRUE estimates it again in every resample.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```



In the fitted model, a year of schooling goes with a probability of working
that is 3.9 percentage points higher. If an
omitted variable explained as much of schooling and of the propensity to
work as experience does, the effect would be 2.7
points. It would take an omitted variable about three times as strong as
experience to bring it to zero. ([Get started](articles/get-started.html)
builds the data set and goes through the output line by line.)

## What you get

<div class="home-features">
<div>

### Effects on the probability scale

Results are stated as average partial effects and average interaction
effects, the numbers a paper reports. The probit coefficient, which changes
whenever a variable is left out, is not the target.

</div>
<div>

### A benchmark you can argue about

"As strong as work experience" is a claim readers can judge. The benchmark
can be matched by what it explains or by its coefficients, and multiples
that no variable could reach are reported as impossible.

</div>
<div>

### One number, one picture

A robustness value says how strong an omitted variable must be to remove
the effect. A sensitivity curve shows the implied effect at every strength,
with the benchmark marked on the axis.

</div>
<div>

### Honest uncertainty

A range of effects across scenarios is not a confidence interval. Bootstrap
intervals re-estimate the benchmark in every resample, and a simultaneous
interval covers a whole range at once.

</div>
</div>



<div class="home-figure">
<img src="reference/figures/home-curve.png" alt="Sensitivity curve for the effect of schooling on labor-force participation: the implied average partial effect declines as the omitted variable gets stronger and reaches zero at a latent-error correlation of 0.27; the experience benchmark at one, two and three times its strength is marked below the curve." />
<p>The effect of schooling at every strength of an omitted variable, with
its 95% interval. The points below the curve mark an omitted variable one,
two and three times as strong as work experience.</p>
</div>

## Where to go from here

<div class="home-cards">
<a class="home-card" href="articles/get-started.html">
<span class="home-card-title">Get started</span>
<span class="home-card-text">Install the package and run a first analysis in five minutes.</span>
</a>
<a class="home-card" href="articles/labor-supply.html">
<span class="home-card-title">Worked example</span>
<span class="home-card-text">Schooling and labor supply, from the estimate to what to report.</span>
</a>
<a class="home-card" href="articles/why-not-lpm.html">
<span class="home-card-title">Why not a linear probability model?</span>
<span class="home-card-text">Same estimate, different fragility, and why the probit coefficient is the wrong target.</span>
</a>
<a class="home-card" href="articles/how-strong.html">
<span class="home-card-title">What does "as strong as" mean?</span>
<span class="home-card-text">Partial R², the correlation r, robustness values and the multiple k, in plain words.</span>
</a>
<a class="home-card" href="articles/binary-treatment.html">
<span class="home-card-title">Binary treatments</span>
<span class="home-card-text">Yes/no treatments, with the paper's example on race and mortgage denial.</span>
</a>
<a class="home-card" href="articles/interactions.html">
<span class="home-card-title">Interaction effects</span>
<span class="home-card-text">When an omitted variable moves an interaction effect, and when it cannot.</span>
</a>
</div>

## Citation

If you use `apesens`, please cite the paper:

> Taylor, L., Wulff, J. N., & Würtz, A. H. (in preparation). Sensitivity
> analysis of average partial and average interaction effects in probit
> models. Manuscript, Department of Economics and Business Economics, Aarhus
> University.

`citation("apesens")` prints this entry and one for the package. The
approach builds on:

> Cinelli, C., & Hazlett, C. (2020). Making sense of sensitivity: Extending
> omitted variable bias. *Journal of the Royal Statistical Society: Series
> B*, 82(1), 39--67. <https://doi.org/10.1111/rssb.12348>
