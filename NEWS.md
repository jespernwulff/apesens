# apesens NEWS

## apesens 1.1.1 (2026-12-25)

Clustered data. `cluster` now gives cluster-robust standard errors wherever a
call computes an analytic standard error, and a cluster bootstrap can be
combined with a cluster-robust `vcov_fun`. No estimate changes (implied APEs,
ranges, `rv_q`, bootstrap tables and simultaneous intervals). Calls without
`cluster` return what they returned, with two exceptions described below: a
`vcov_fun` that contains a formula gives a warning, and the per-resample
standard errors of a bootstrap with a `vcov_fun` are model-based.

### `cluster` without a bootstrap

* For a continuous treatment `cluster` was read by the bootstrap only:
  `apesens()` warned that it was not used, and `apesens_rv()` and
  `plot_sensitivity_curve()` ignored it without a word. It now gives the
  probit coefficients a cluster-robust covariance, which enters the naive
  standard error, the standard errors of the cells, `rv_qa` and the band of
  the curve. The covariance is the one of
  `vcov_fun = function(f) sandwich::vcovCL(f, cluster = id)` (factor
  G / (G - 1) for G clusters), computed without the sandwich package and
  from ids that are checked against the rows of the fit. As with that
  function, the two other terms of the standard error (residual treatment
  variance, average over the regressors) treat rows as independent and the
  benchmark's strength is taken as given; `apesens()` says so in a message.
  For intervals the bootstrap with `cluster` remains the route to prefer.
* `apesens_rv()` with `engine = "construction"` ignored `cluster` for both
  treatment types and now uses it in the same way.
* For a binary treatment `cluster` already clustered the sensitivity cells
  and `rv_qa`, but the naive standard error and t in the header of
  `apesens()` and `apesens_rv()` stayed unclustered unless a cluster-robust
  `vcov_fun` was given as well. `cluster` now clusters them too.
* The same under `bootstrap = TRUE`, for both treatment types: with `cluster`
  the naive standard error in the header is clustered.
* `apesens_aie()`: with `cluster` the standard error of the naive AIE is
  cluster-robust, with or without a bootstrap (`cluster` was read by the
  bootstrap only).
* A `vcov_fun` that is given keeps precedence for the covariance of the
  probit coefficients. For a continuous treatment without a bootstrap
  `cluster` is then not used, and a warning says so.
* `plot()` draws the interval of the naive APE from the standard error of
  the result it is given, so it is the cluster-robust one for such a result.
* The printed header marks such a standard error
  ("[SE cluster-robust, 80 clusters]"), and the result says so in two new
  elements, `$naive_vcov` (`"cluster"`) and `$n_clusters`, in `apesens()`,
  `apesens_rv()` and `apesens_aie()`. They exist only when `cluster` made
  the standard error.
* Because `cluster` is now read on these paths, ids that do not fit the rows
  of the fit stop there as they do elsewhere: a wrong length, a missing id,
  a formula or a data frame in place of the vector. Where `cluster` is not
  used (a `vcov_fun` is given, continuous treatment, no bootstrap) it is not
  checked, as before.
* Without a `vcov_fun`, a `cluster` that holds a single cluster stops: the
  covariance needs at least two. In 1.1.0 such a call gave `NaN` standard
  errors for a binary treatment and a bootstrap in which every resample is
  the full sample (with a `vcov_fun` it still does).

### A cluster bootstrap together with `vcov_fun`

* For a continuous treatment, `bootstrap = TRUE` with `cluster` and a
  cluster-robust `vcov_fun` in one call stopped with "All bootstrap
  replicates failed" when the clusters differ in size: the covariance
  function was applied inside every resample, with the ids of the full
  sample. With clusters of equal size the call ran, with ids that did not
  belong to the resampled rows (the bootstrap table does not depend on
  them). The resamples now supply values only, and `vcov_fun` is applied to
  the full sample. `bootstrap_structural_range()` called directly has no
  full-sample step and does not apply `vcov_fun` at all.
* The standard-error columns of the per-resample table (`se`, `t`, `se_coef`
  and `se_full` in `attr(result$details, "per_boot")`) are therefore
  model-based in every
  bootstrap call; with a `vcov_fun` they came from that function. Nothing in
  the package reads them.

### A formula inside `vcov_fun`

* `vcov_fun` is applied to an internal refit whose data hold only the
  regressors, so a formula such as `cluster = ~id` is not looked up in the
  data of the fit. R then stops with "object not found" (as the help page
  says), but when the workspace holds an object of that name it is used
  without a message, whether or not it matches the rows of the fit.
  `apesens()`, `apesens_rv()` and `plot_sensitivity_curve()` now give a
  warning when `vcov_fun` contains a formula whose variables are not
  regressors of the model. The check reads the function as written: a
  formula kept in a variable is not seen.

## apesens 1.1.0 (2026-12-23)

Changes what one number for `cor_XU` means when the benchmark is a group of
two or more variables, so that the results no longer depend on how the group
is coded. Single benchmarks, groups of one variable, `cor_XU = 0`, priors with
one correlation per member, binary treatments and `mode = "observable"` are
unchanged.

### Correlation of the omitted variable with a group

* Until 1.0.3 one number was used as the correlation of the omitted variable
  with *every* member. The same number then described a different omitted
  variable for every coding of the group, although the fitted probit was the
  same. Labor-supply data (`AER::PSID1976`), effect of schooling, experience
  and its square as the group, `k = 1`, `cor_XU` from -0.2 to 0.2: the range
  was [0.0184, 0.0292] with experience and its square, [0.0195, 0.0287] with
  experience centred first, and [0.0209, 0.0279] with orthogonal polynomials.
* `abs(cor_XU)` is now the largest multiple correlation of the omitted
  variable with the group (its correlation with the best linear combination
  of the members), which no recoding changes. All combinations of member
  correlations up to that size are considered; a negative value reports the
  strongest confounding among them and a positive value the weakest. For a
  single benchmark this is what negative and positive values already meant.
  The range in the example is [0.0172, 0.0298] in every coding.
* At `k > 1` the strongest confounding has no value once some of the
  correlations have no solution (status `partly_infeasible`).
* `structural_multiples()`, the bootstrap, `apesens_simultaneous()` and the
  plots follow the same rule. In the example the effect reaches zero at 1.23
  to 2.42 times the benchmark (1.26 to 2.20 under the old rule, with
  experience and its square).
* The old calculation is available by naming the members:
  `cor_XU = list(c(exper = 0.2, exper2 = 0.2))`. `structural_multiples()`
  accepts such lists as well.
* The member correlations behind each cell are in
  `attr(result$details, "member_cor")`.
* A bootstrap of a grouped structural range takes about a third longer.

## apesens 1.0.3 (2026-12-22)

Corrects `structural_multiples()` for grouped benchmarks and for very weak
benchmarks, stops on missing cluster ids, and makes `mode = "observable"`
faster. Help pages and printed tables say more about what the numbers are.
The implied APEs, ranges, standard errors and intervals of `apesens()` are
unchanged, except for calls whose `cluster` has missing values, which now
stop.

### `structural_multiples()`

* A group of two or more variables can have several solutions at one
  multiple. `apesens()` takes its range over all of them;
  `structural_multiples()` followed the one with the smallest loadings only,
  and so could report too large a multiple for the point where the effect
  reaches zero, or say that it is never reached. Now every solution counts:
  `k_zero` is the smallest multiple at which any solution is at zero or past
  it, and `ape_at_1`, `ape_at_k_max` and the coordinate at `k_max` belong to
  the solution furthest toward zero. Labor-supply data (`AER::PSID1976`),
  effect of schooling, experience and its square as the group: at
  `cor_XU = 0.45` and `0.5` the effect reaches zero at 2.94 and 2.55 times
  the benchmark (3.31 and 3.30 in 1.0.2), at `0.55` and `0.6` at 2.24 and
  2.00 (`NA` in 1.0.2). Results in which only one solution occurs, there the
  eight correlations tried from -0.3 to 0.35, are unchanged.
* With a very weak single benchmark and a negative correlation, the search
  could step over the multiples around `-1 / cor_XU` at which the hypothesis
  has no solution, and report too large a `k_max`. Simulated example at
  `cor_XU = -0.7`: `Inf` in 1.0.2, 1.41 now.

### Missing cluster ids

* A row whose `cluster` value is missing was left out of every resample
  without a message, so a bootstrap described the other rows only. For the
  analytic standard errors of a binary treatment such rows were treated as
  one cluster. Both now stop with the number of rows concerned: in
  `apesens()`, `apesens_aie()`, `apesens_rv()`, `binary_fixed_r()`,
  `plot_sensitivity_curve()` and the lower-level bootstrap functions. Where
  `cluster` is not used, missing values are not looked at.

### Speed

* `mode = "observable"` with a single benchmark, `benchmark_sensitivity()`
  and `breakdown_k()` computed the strength of every covariate, each with
  its own refit, and used one of them; with `bootstrap = TRUE` again in every
  resample. They now compute what was asked for. In a simulated example with
  3,000 rows the bootstrap was about twice as fast with 5 control variables
  and eight to nine times as fast with 40. The results are identical.

### Printed tables and help pages

* The tables of `mode = "observable"`, `mode = "structural_strict"` and a
  binary treatment say below the table that the standard errors take the
  benchmark's estimated strength as given. With `bootstrap = TRUE` the first
  two say that `ape` and `se` are the mean and the standard deviation over
  the resamples.
* `?apesens_aggregate` called its result a bound. It is an approximation
  that can understate or overstate the joint bias of several confounders;
  the help page says when, with simulated examples. The computation is
  unchanged.
* `?apesens` and `?structural_multiples` point out that the default
  `cor_XU = c(0, 0.1, 0.2, 0.3)` contains no negative correlation.

## apesens 1.0.2 (2026-12-13)

Two corrections to how results are summarised: the table that `apesens()`
prints with `bootstrap = TRUE` (`$envelope`), and `plot()` of a result with
`mode = "structural_strict"`. No per-cell value changes: results without
bootstrap are unchanged, and so is the per-cell table of a bootstrap result
(`$details`, with the per-resample values), which `plot()` and
`apesens_simultaneous()` read.

### Bootstrap tables: no interval where the full sample has no value

* With `bootstrap = TRUE` the table showed an interval for a multiple of the
  benchmark that the full sample cannot evaluate: a structural multiple that
  is infeasible, or a multiple at which `k` times a partial R2 reaches one.
  The interval came from the resamples in which the multiple happened to be
  evaluable, a selected subset, and nothing in the output said so. `plot()`
  and `apesens_simultaneous()` have never drawn or reported an interval
  there. Now a row has an interval exactly where the same call without
  bootstrap has a value; the others are `NA`, with a note under the table.
  This holds for the three modes and for a binary treatment. Examples:
    - Labor-supply data (`AER::PSID1976`), effect of schooling, experience
      and its square as grouped benchmark, priors from -0.2 to 0.2, 200
      resamples: at `k = 3` no prior has a solution on the branch toward
      zero in the full sample, so the call without bootstrap shows no
      range. 1.0.1 printed [-0.039, 0.181]; on the branch toward zero that
      rested on 27 resamples at one prior.
    - Same data, other family income as benchmark,
      `mode = "structural_strict"`, 100 resamples: `k = 3` is infeasible in
      the full sample. 1.0.1 printed 0.249 with the interval [0.091, 0.631],
      from 22 resamples.
    - A binary treatment at a multiple whose implied partial R2 with the
      treatment is 1.02 (simulated, 80 resamples): 1.0.1 printed
      [-0.319, 0.708], from 36 and 37 resamples.
* In `mode = "structural_range"` a row's bootstrap range now rests on the
  cells (prior, sign branch, solution) that have a value in the full sample.
  Cells without one no longer enter, so a row in which some cells have no
  value in the full sample can change. Labor-supply example above at
  `k = 2`, where 2 of the 5 priors have a value on the branch toward zero:
  [-0.029, 0.130] in 1.0.1, [-0.025, 0.116] now. A row in which every cell
  has a value in the full sample is unchanged.
* The bootstrap table has new columns. Every mode: `n_boot`, the number of
  resamples asked for. A row that is one cell (`mode = "observable"` with a
  continuous treatment, `mode = "structural_strict"`): `n_boot_ok`, the
  number of resamples with a value. A row that is a range
  (`mode = "structural_range"`, binary treatment): `n_boot_min`, the
  smallest such number over the row's cells. From the full sample:
  `cells_ok` and `cells` (`mode = "structural_range"`), `status`
  (`mode = "structural_strict"`, binary treatment), `capped`
  (`mode = "observable"`). The existing columns keep their names and
  positions.
* The printed table shows the counts and says, only where it applies, which
  rows have no interval, which have a value on part of the prior grid only,
  and which have resamples without a value.
* A bootstrap call now evaluates the full sample once as well, which takes
  as long as the same call without bootstrap.

### `plot()` with `mode = "structural_strict"`

* A strict-mode result has one value per multiple, on the benchmark's own
  sign branch. `plot()` selected rows and resamples by sign branch all the
  same, as it does for a range. Two consequences, both corrected:
    - When one multiple was infeasible and the benchmark's own branch moves
      the estimate away from zero, the multiples that do have a value were
      left out of the plot and of the returned table.
    - With `boot`, the interval used only the resamples in which the
      benchmark's own branch moves the estimate toward zero, when there
      was at least one. With a weak benchmark, whose branch differs between
      resamples, that is a selected subset. Example (simulated, n = 600,
      40 resamples, `k = 2`): value 0.218, interval drawn by 1.0.1
      [0.119, 0.176], from 6 resamples; now [0.125, 0.332], from all 40,
      the limits of the bootstrap table.
  Results in which every multiple has a value and every resample has the
  sign branch of the full sample are drawn as before.

### Not changed

* Which sign branches the bootstrap range of `mode = "structural_range"`
  covers: all of them, as before, while the range without bootstrap is the
  worst case toward zero. `apesens_simultaneous()` and `plot()` give
  intervals for the toward-zero range.
* `bootstrap_structural_range()` and `bootstrap_outer_envelope()` called
  directly: they summarise the resamples with a value, cell by cell, and
  do not look at the full sample. `n_boot_ok` says how many resamples a
  cell rests on.

## apesens 1.0.1 (2026-12-11)

Corrections found by checking the package against independent
implementations of the procedures in the paper that accompanies it.
Results for a continuous treatment are unchanged, except that an
observable-strength multiple that no omitted variable can have now has no
value. Results for a binary treatment change in the seventh decimal, and
by more only where 1.0.0 stopped short of the maximum (first section).

### Binary treatment: the fit at a fixed correlation

* The likelihood is now maximised in a parametrisation that does not
  depend on the units or the location of the regressors, and every fit is
  brought to the maximum. Two defects of 1.0.0 go with that.
    - With regressors on very different scales every cell could come back
      as `optim_stalled`, without a value. Example (n = 190): one
      regressor multiplied by 10,000, another divided by 1,000 and shifted
      by 50. None of the 17 correlations tried had a value; all now equal
      the results in the original units to 2e-08.
    - At a correlation close to zero the optimizer could return its start
      values, so the cell showed (almost) the naive APE; the 1.0.0 entry
      lists this under "Not changed, and known". Against an independent
      maximiser (another bivariate normal routine and another optimizer;
      54 cells in four data sets) 1.0.0 was off by more than 1e-04 in 5
      cells, all at a correlation of at most 0.002 in absolute value, by
      up to 0.0011 (0.016 standard errors). Every cell now agrees to
      2e-07. Low-birth-weight data, treatment `smoke`, r = 0.002: 0.1322
      in 1.0.0, 0.1312 now.
* What changes. In the cases checked (mortgage denial, job training, low
  birth weight, synthetic) every full-sample result at a benchmark
  multiple moves by less than 1e-06; the correlations those multiples
  imply are 0.009 or more in absolute value, larger than that of the cell
  quoted above, which is a fit at a correlation chosen for the check. In
  a bootstrap of the low-birth-weight example (500 resamples,
  2,996 cells) 143 cells, all at a correlation below 0.005 in absolute
  value, move by more than 1e-04 (at most 0.0023), each to a higher
  likelihood; 2,690 cells move by less than 1e-06. Of the 704 fits
  compared one by one none has a likelihood lower than in 1.0.0 by more
  than 1e-08.
* A fit needs fewer evaluations of the likelihood (26 to 46 against 130
  to 160 on the mortgage-denial data). The standard error takes as long
  as before.

### Observable strength: multiples that no omitted variable can have

* `apesens(mode = "observable")` and `benchmark_sensitivity()`: when `k`
  times a partial R2 of the benchmark reaches one, 1.0.0 evaluated the
  row at `cap_r2` (0.95) and flagged it `capped`, so the row showed a
  number that read as the result for that multiple. Such a row now has
  `NA` values (still flagged), and the printed table says why. A product
  between `cap_r2` and one is evaluated at the cap and flagged, as before.
* `breakdown_k()` does not search beyond the largest multiple at which
  both products stay below one. When the estimate survives up to that
  bound it returns `k = Inf` with status
  `"not_broken_below_inadmissible"` and the bound as `k_inadmissible`.
  Labor-supply data, benchmark `kidslt6`, significance criterion,
  `k_max = 30`: 1.0.0 returned 12.6, a multiple at which the outcome-side
  partial R2 would be 1.77; the bound is 7.1, and the estimate stays
  significant below it.

### Simulation-based interval for the AIE

* `apesens_aie_sbi()` warns when the number of observations of the fit
  differs by more than a quarter from the sample size the corpus was
  simulated with (`n_per`). The interval is calibrated for samples of
  that size: build the corpus with `n_per` equal to the number of
  observations of the fit.
* `build_aie_sbi_corpus()` left the caller's random-number stream in the
  state its `seed` had set. It now restores the stream.

### Documentation: what `cor_XU` is

* `cor_XU` is the correlation between the omitted variable and the part
  of the benchmark that the other control variables do not explain (the
  residual of the benchmark from its regression on them; the treatment is
  not among them), as in the paper. The
  help pages and the README called it the correlation with the benchmark.
  The two differ by the factor sd(residual) / sd(benchmark), so a prior
  meant for the correlation with the benchmark itself is divided by that
  ratio before it is passed. In a simulated design in which the ratio is
  0.63, passing the correlation with the benchmark gave an implied APE up
  to 15% off the truth at `k = 2`; with the correlation on the residual
  scale the error was below 1%. No result changes. The line printed
  above a structural table now reads `Cor(U, residual of <benchmark>)`.

### Tests

* 44 new expectations (`test-v101-fixes.R`): the binary fit in three sets
  of units, reference values for the low-birth-weight cells, multiples
  that reach one, the corpus size warning and the random-number stream.
  The suite has 1,289 expectations. `MASS`, whose low-birth-weight data
  one of the new tests uses, is listed in `Suggests`.

## apesens 1.0.0 (2026-12-07)

Corrections after a review of 0.9.3, and a new `apesens_aie()` (first
section below).
**Every APE that 0.9.3 computed correctly is unchanged. Every AIE that
0.9.3 computed correctly changes in its later digits** (by at most 2e-05
of its value in the cases checked), because the numerical step behind it
is now chosen per variable. The interval of `apesens_aie_sbi()` changes
for every fit. Both are described in the second section below. Checked on
133 result tables (labor-supply, mortgage, doctor-visits, low-birth-weight
and synthetic cases): 89 are identical, 33 differ only as listed here, and
11 were results of the earlier `apesens_aie()`. The one other exception is a
small one, described under "Binary treatment: fits that stopped short".

### New: `apesens_aie()`, the range of the AIE over a loading box

* `apesens_aie(fit, interaction_vars, benchmark, k)` gives the range of
  the Average Interaction Effect implied by an omitted variable whose
  contributions to the slopes of the probit index in the two interacted
  variables are at most `k` times those of a benchmark covariate. The
  benchmark's contribution for an interacted variable is its probit
  coefficient times the slope of that variable in the projection of the
  benchmark on the other regressors. The correction is exact for an
  omitted variable that is Gaussian given the regressors with a
  conditional mean linear in them, and its extremes are at the four
  corners of the box. This is the loading-box analysis of the paper that
  accompanies the package.
* With `bootstrap = TRUE` the rows (or, with `cluster`, whole clusters)
  are resampled, everything is re-estimated in each resample, and
  `simultaneous_interval()` gives an interval that covers the four corner
  effects at once, hence the range. Resamples without a result are
  counted and reported.
* Checked: on the doctor-visits data of the paper the ranges and the
  simultaneous intervals agree with the computation behind the paper at
  every printed digit (the same 2,000 resamples); in simulated data an
  omitted variable that is exchangeable with the benchmark and related to
  both interacted variables is recovered at its corner; the result does
  not depend on the units of the variables or on the order in which the
  two interacted variables are named.
* The function needs a probit fit in which each interacted variable enters
  as itself and in the product only, and a numeric benchmark that enters as
  one linear term; anything else stops with a message.
* Versions 0.7.0 to 0.9.3 used the name for another calculation, a what-if
  range from partial R2s with a correlation prior. That calculation is no
  longer in the package, nor are `bootstrap_apesens_aie()` and
  `bootstrap_aie_envelope()`: with a correlation
  prior it treated the confounder as unrelated to the second interacted
  variable (6 to 8 percent off where the benchmark is related to that
  variable), its range depended on which interacted variable was listed
  first, and it took the benchmark's strength from a fit without the
  interaction term. Its arguments `mode`, `cor_XU`, `direction` and
  `engine` are not arguments of the new function, so a call that uses them
  stops. Items below that mention `apesens_aie()` describe that earlier
  calculation.

### Fixed: the AIE and its simulation-based interval with variables on other scales, and the AIE with `poly()`, `ns()` or `scale()` terms

* The naive AIE used one finite-difference step for both interacted
  variables, 0.01 times the larger of the two standard deviations. With the
  variables on very different scales (age in years and income in dollars,
  say) that step is enormous in units of the smaller one, and **the AIE was
  wrong without any message**: against the analytic average cross-partial
  of a probit, 0.05% off at a ratio of standard deviations of 10, 4.6% off
  at 100, and 22% of the true value at 1000. Every AIE function starts from
  this number. The default is now one step per variable, 0.01 times its own
  standard deviation, and the result no longer depends on the units of
  either variable. **Versions up to 0.9.3 are affected** when the two
  standard deviations differ by a factor of about 100 or more (the rule is
  as old as the function; only the code of 0.9.3 was run). For
  variables on similar scales the AIE changes in its later digits only: by
  8e-06 of its value in the doctor-visits example and 2e-05 in the
  low-birth-weight example, the largest change in the cases checked, and
  toward the analytic value where that was computed. A single number passed
  as `h` is still one common step and reproduces an earlier result. Two
  numbers are the steps of the two variables; a longer vector stops (a
  vector of any length used to be recycled over the observations, which
  has no meaning). The returned `h` holds the two steps used.
* `apesens_aie_sbi()` compared the raw coefficients of the fit with a
  corpus that is simulated in standardized variables (mean zero, unit
  variance). **Its interval therefore depended on the units and on the
  centring of the two interacted variables and of the benchmark, without
  any message.** In a check on one data set, with one interacted variable
  multiplied by 10 the posterior median, put back on the same scale, was
  3.6 times the one for standardized data and the 90% interval nine times
  as wide; adding a constant to a variable, or rescaling the benchmark,
  moved the interval as well. The function now re-expresses the fit in
  standardized copies of the three variables and converts the posterior
  back. The result is in the units of the data and is the same whatever
  the units; the new component `standardization` holds what was used.
  **Versions up to 0.9.3 are affected** unless the three variables were
  standardized before fitting (only the code of 0.9.3 was run). For
  standardized data the interval changes slightly. The re-expression
  assumes that the three variables enter the model linearly, apart from
  the product of the two interacted variables.
* `aie_glm_2way_cc()` rebuilt the model matrix with a fresh `model.frame()`
  on the rows at hand, and so did the closed-form evaluation behind the
  earlier `apesens_aie()`. A basis that depends on the data (`poly(x, 2)`,
  `splines::ns(x, 3)`, `scale(x)`) was therefore computed again on those
  rows and not taken from the fit. On the rows the basis was first computed
  on the two agree, and the result was right. When the fit used `subset =`,
  or `glm()` dropped rows with missing values, they do not agree: the
  coefficients were applied to another basis and **the AIE was wrong
  without any message**. In a synthetic check (n = 3000) against the average
  cross-difference of `predict()`: -19% with `poly(d, 2)` and a subset,
  -42% with `splines::ns(d, 3)` and a subset, -0.7% with `scale(d)` and a
  subset, -0.2% with `poly(d, 2)` and rows dropped for missing values. The
  naive AIE, every implied AIE of `apesens_aie()` and the input of
  `apesens_aie_sbi()` were affected. The terms of the fit, which carry the
  basis, are used now, and the cases above agree with `predict()`.
  **Versions 0.7.7 to 0.9.3 are affected** (going by the change log, earlier
  versions stopped on such terms; only 0.9.3 was run), for a fit that
  combines a data-dependent term with `subset` or
  with missing values in the variables of the model. Fits without such a
  term, and fits on all rows of their data, are unchanged. `apesens()` is
  not affected: it works on the model matrix of the fit.
* A data-dependent transformation nested in another call, such as
  `I(scale(x)^2)`, cannot be taken from the fit (R stores the basis of
  top-level terms only). In a fit with `subset` or missing rows the AIE
  functions now stop for it and say why (0.9.3 returned an AIE that was off
  by -2.6% in the check above); create the transformed variable in the data
  instead.
* With `subset` and missing values in the same fit, the rows of the data
  were recovered in the wrong order (missing-value rows were dropped by
  position before the subset was applied). The row count then usually did
  not match and the function fell back on the model frame, which stops for
  terms such as `poly()`; the order is now that of `glm()`.
* `aie_glm_2way_cc()` accepted fits with prior weights, with an offset, and
  `svyglm` fits, and ignored all three: the effect was an unweighted
  average computed without the offset. It now stops for them.

### Fixed: calls that returned a wrong or mislabelled number without an error

* `apesens(mode = "structural_strict")` evaluated the sign branch
  `(s_T, s_Y) = (+1, +1)` whatever the benchmark's signs. For a benchmark
  that loads with opposite signs on the treatment and on the outcome this
  moved the APE the wrong way (large-sample check: truth 0.1325, naive
  0.0658, returned 0.0003). The mode now evaluates the sign product of the
  benchmark's own recovered loadings and reports it (`sign_product`), in
  the bootstrap as well. Results for a benchmark with same-signed loadings
  are unchanged. **All versions up to 0.9.3 are affected** whenever the
  benchmark's two loadings differ in sign.
* The guard that requires the treatment to enter the index linearly and
  alone compared term labels with the treatment's column name and was
  bypassed when the two differ: `poly(d, 2)` and `ns(d, 3)`, `log(d) * z`,
  and a logical or factor treatment with an interaction. Such fits returned
  a "naive APE" that is not the model's average effect (11.33 against 0.165;
  0.1875 against 0.3155). They now stop with an error. A treatment that is
  a transformation and enters alone (`log(d)`) is still accepted.
* A treatment with exactly two distinct values that is not coded 0/1 (1/2,
  -1/1) was analysed as continuous without a message. It now stops with an
  error that asks for the 0/1 coding.
* `apesens_aie_sbi()` (and `apesens_aie()`) printed "the model is re-fit as
  a probit internally" for a non-probit fit and then worked with the fit as
  it was (the logit AIE). It does not refit; it now stops on a non-probit
  fit. `apesens()` does refit, as before.
* Binary treatment at a latent correlation close to one. The start values
  could lie where the bivariate probability is below the floor of its
  quadrature; the optimizer then returned them unchanged with convergence
  code 0, and the cell showed the **naive APE with status "ok"** (since
  0.9.3 with a finite standard error and a t statistic of up to 134; in
  0.9.0 to 0.9.2 the standard error was `NaN`). Every fit is now checked
  for stationarity (largest score component per observation at most 1e-3).
  A fit that fails the check is finished with Newton steps; if that does
  not help it is repeated by continuation in the correlation, which
  recovers the cells of the test design (|r| up to 0.99); if that fails too
  the cell has status `"optim_stalled"` and no value. A full standard error
  is no longer reported without a finite coefficient part. `apesens_rv()`
  skips such points. The applications of the accompanying paper are far
  from this region and are unchanged.
* Binary treatment: fits that stopped short. The same check showed that
  the optimizer can stop before the maximum when the implied correlation is
  close to zero and the regressors are on raw scales (a weight in pounds,
  an age in years): the cell then shows (almost) the naive APE, so the
  small correction that the coordinate implies is missing. A fit whose
  score exceeds the threshold of the check (1e-3 per observation) is now
  finished with Newton steps. In a bootstrap of the low-birth-weight
  example (n = 189, 500 resamples, 2,996 cells) that concerns 19 cells,
  whose implied APE moves by 0.0005 to 0.004; the other 2,977 cells are
  identical in 0.9.3 and now. No full-sample cell of the cases checked is
  affected. **A shortfall below the threshold is not detected and is left
  as it was** (see "Not changed, and known").
* Negative, non-finite, missing, empty or non-numeric `k` is refused in
  `apesens()` and `apesens_aggregate()`. A negative `k`
  used to return negative partial R2s with status "ok".
* `apesens_simultaneous()` kept one `c(kT, kY)` pair per `kT` and dropped
  the others without a message: `k = list(c(1, 1), c(1, 2), c(2, 1))`
  gave a table of two rows. Every pair is now a multiple of its own, and
  the table has the column `kY` when pairs were asked for. A
  result without any cell on the toward-zero branch stopped with "attempt
  to set an attribute on NULL"; the message now says what is missing and
  names `branch = "both"`.
* `breakdown_k()` evaluated its probe values only. With a `k_max` that is
  not among the probes (any value other than the default 10, or other
  probes), a breakdown between the largest probe below `k_max` and `k_max`
  was reported as `k = Inf`, `"not_broken_within_k_max"`. `k_max` itself is
  now evaluated (labor-supply data, benchmark `kidslt6`, `k_max = 30`,
  significance criterion: 12.6 where 0.9.3 returned `Inf`). Results with
  the default arguments are unchanged.
* `plot_sensitivity_contour()` given the sweep itself (one row per sign
  pair) plotted the first sign pair of every grid point under the title
  "Worst-case APE"; for a negative estimate that is a branch that moves it
  away from zero. Such a table is now reduced to its worst case toward
  zero, for which `naive_ape` is needed (a call that gave such a table and
  `main` but no `naive_ape` drew the first sign pair; it now stops).
  `breakdown_pts` accepts what `breakdown_k()` returns (it stopped with
  "incorrect number of dimensions").
* `apesens_rv()` returned `rv_qa = 0.001` (the first grid value) for a
  continuous treatment whose naive estimate is already insignificant, and
  printed it as a robustness value. It returns 0 and says "already
  insignificant", as for a binary treatment.
* The structural modes compared the treatment's residual variance with an
  absolute 1e-10, so a treatment recorded in very small units (residual
  variance below 1e-10, e.g. a share written as 0.00001 per unit) was
  reported as `"t_residual_infeasible"`. The test is now relative, and the
  result does not depend on the units of the treatment.
* Data that the AIE functions, or any function given a fit made with
  `model = FALSE`, have to re-evaluate are now compared with the fit: if
  they no longer reproduce its linear predictor (the data frame was
  changed after fitting) the call stops. It used to compute from the
  changed data.

### Fixed: side effects and silent arguments

* Every bootstrap left the caller's random-number stream at the bootstrap's
  own seed, so a Monte Carlo loop around `apesens(bootstrap = TRUE)` drew
  the same data from its second replicate on. The caller's stream is now
  restored (`apesens()`, `bootstrap_structural_range()`
  and the deprecated binary bootstraps). The resamples themselves are the
  same as before.
* `cluster` without `bootstrap = TRUE` for a continuous treatment was
  ignored without a word; it now gives a warning.
* For a binary treatment, messages now say that `vcov_fun` enters the naive
  standard error only, that the naive standard error is not clustered by
  `cluster`, and that a structural `mode` asked for by name is replaced
  (it used to be replaced silently).
* A named numeric `cor_XU` such as `c(x1 = 0.2, x2 = 0.1)` for a grouped
  benchmark is read as two scalar priors; a warning now says so and shows
  the list form of a per-member prior.
* The idiom `vcov_fun = function(f) sandwich::vcovCL(f, cluster = ~id)` of
  earlier help pages stops with "object not found", because the covariance
  function is applied to an internal refit. The help page now shows the
  form that works (the cluster variable as a vector) and recommends the
  bootstrap with `cluster` for clustered data.
* Bootstrap resamples in which the analysis fails were left out without a
  message (the count was in an attribute of the result only). One warning
  now says how
  many of how many, and what the first error was (`apesens()`,
  `bootstrap_structural_range()`).
* `implied_structural_identity_targets()`, `benchmark_structural_range()`,
  `benchmark_structural_range_mc()` and `bootstrap_structural_range()`
  called directly on a binary treatment still use the simulation-based
  inversion that `apesens()` replaced in 0.9.0. They now warn that they do.

### Changed: what the range table shows

* `apesens(mode = "structural_range")`: the envelope has two new columns,
  `cells_ok` and `cells`, the number of `cor_XU` priors with a value on the
  toward-zero branch and the number of priors. A multiple that is feasible
  on part of the prior grid gives a range over that part only, which could
  look milder than a smaller multiple; the printed table now names such
  rows.
* `plot()` of a result with a bootstrap: the returned rows have
  `n_boot_same`, the number of resamples whose feasible cells are those of
  the full sample, and a message names the multiples whose interval pools
  resamples with different feasible sets.
* Binary treatment: the envelope's `status` lists every status of the
  row's cells (it showed the first cell's), and `ape_wc` is `NA` when the
  toward-zero cell has no value.
* `benchmark = c("x1", "x2")` (a vector where a named list is meant) stops
  with a message that says what to pass.

### Changed: errors that say what to change

Input that stopped with an internal R message now stops with a message
about the argument. Each kind of refused input was run under 0.9.3 on every
path that reaches the check (105 calls). Two of them returned something
there and stop now: the contour call without `naive_ape` described above,
and the case named in the first item below. The others stopped in 0.9.3 as
well.

* `treatment` that is not one column name; `vcov_fun` that is a matrix or
  a name; `signs` that is not a list of pairs; the intercept as treatment;
  a model without intercept; a fit with `NA` coefficients (a constant or
  collinear covariate); `cluster` given as a name or a formula for a binary
  treatment. The exception: for a fit with an `NA` coefficient,
  `mode = "structural_strict"` gave a row with status
  `"benchmark_degenerate"` and no value when the benchmark is the collinear
  covariate; it now stops like the other modes. Two paths that answered
  such input in 0.9.3 still do: `signs` is not checked in
  `mode = "structural_strict"`, which does not read it, and `apesens_rv()`
  for a binary treatment accepts a fit with an `NA` coefficient.
* `breakdown_k()` given a `glm` of the user's own in place of the result of
  `fit_naive_probit()`; a design matrix without the intercept column in
  `breakdown_k()`, `benchmark_covariates()` and `ape_delta_method_se()`
  (`sensitivity_sweep()` still stops with "subscript out of bounds" for
  it).
* `build_aie_sbi_corpus()` with a seed above about 2.1 million, a date
  such as 20260526 for instance ("supplied seed is not a valid integer").
  Smaller seeds give the corpus they gave before.

### Documentation and packaging

* README: the quick start described output that a binary treatment does not
  produce; it now describes the binary output and adds a continuous-
  treatment example. The "Status" paragraph is rewritten. Run times are
  stated.
* Help pages: text that described retired behaviour as current, referred to
  material outside the package, or stated a withdrawn coverage figure
  has been rewritten on more than twenty pages. `k` multiplies partial
  R2s in `mode = "observable"` and loadings in the structural modes; the
  help of `apesens()` now says so.
* The example of `?benchmark_covariates` passed an empty response and
  failed when run. `?breakdown_k` and `?plot_sensitivity_contour` have an
  example each.
* Sentences that claimed more than the package shows are reworded on five
  help pages and in the README (agreement with `ginteff` "to machine
  precision", "honest" and "defensible" intervals, "empirically
  calibrated", "~50% tighter").
* `citation("apesens")` printed the author's name wrongly.
* `citation("apesens")` now gives two entries: the paper that describes
  the method (in preparation) and the package.
* Both vignettes are rebuilt; the pre-built introductory vignette of
  earlier versions showed numbers from before 0.8.0.
* `inst/investigations/` (working notes of version 0.7.7, on the earlier
  `apesens_aie()`) is no longer installed with the package and is not part
  of its public source repository.

### Not changed, and known

* Binary treatment at a correlation very close to zero (|r| below about
  0.01) with regressors on raw scales: the optimizer can return its start
  values while the score is still below the detection threshold, so the
  cell shows the naive APE instead of the slightly corrected one. In a
  synthetic design with a regressor around 130 and one around 23
  (n = 190), 146 of 600 such cells were affected in 0.9.3 and 103 still
  are. The error is at most the size of the correction itself (0.004 in
  the cases seen). Centring and scaling the regressors before fitting
  avoids it. A general cure (scaling inside the fit, or always finishing
  with Newton steps) would change every binary-treatment result in the
  sixth to fourth decimal and has not been made.
* `apesens_aggregate()` and the deprecated functions still recover the
  benchmark at `k = 1` and scale (the rule of versions before 0.9.3).
* `apesens_aie_sbi()`: the result depends on which of the two interacted
  variables is listed first (in its simulated corpus the benchmark and the
  confounder are related to the first one; posterior median 0.054 against
  0.052 in one check), and its built-in corpus has no further controls, so
  a model with other controls can lie partly outside it (the function says
  which features do).
* For a single benchmark the sign branches other than the benchmark's own
  are evaluated at the benchmark-oriented coordinate (`own_branch`).
* With clustered data the analytic standard error of a continuous
  treatment is only partly cluster-robust, whatever `vcov_fun` is: the two
  variance terms added in 0.9.3 treat observations as independent. Use
  `bootstrap = TRUE` with `cluster`.

## apesens 0.9.3 (2026-11-26)

Structural calibration now inverts under the proposed multiplier, analytic
standard errors target the population effect, and a sensitivity range can be
given a simultaneous sampling interval. **Results at `k = 1` are unchanged;
results of the structural modes at `k != 1` change.** Two qualifications at
`k = 1`: a structural cell whose partial R2 exceeded `cap_r2`, or whose
benchmark loading exceeded the old `gamma_max = 20`, is now evaluated at its
exact coordinate (none occurs in the cases checked); and `se` is the full
standard error unless `options(apesens.se = "coefficient")`.

### Changed: structural calibration at `k != 1` (inversion under k)

* "An omitted variable `k` times as strong as the benchmark" compares
  coefficients in the same full model, so the benchmark's own loadings have
  to be recovered under the proposed `k`. Versions up to 0.9.2 recovered them
  under `k = 1` and scaled the result, holding the treatment-error variance
  fixed. When the confounder really is `k` times the benchmark that rule
  misses the true APE (4-68% at `k = 2, 3` in population checks), while the
  inversion under `k` is exact.
* Single benchmark (`implied_structural_identity_targets()`, continuous
  treatment). With `p`, `g` the benchmark's coefficients per SD in the
  treatment regression and the naive probit, `w2` the observed
  `Var(T | X)`: `pi = p / (1 + k rho)`, `R2_T = (1 - rho^2)(k pi)^2 / w2`,
  `v = (1 - rho^2)(1 - R2_T)`, `A = (1 + k rho)(1 - R2_T)`,
  `gamma = sign(A) g / sqrt(A^2 - k^2 v g^2)`,
  `R2_Y = k^2 gamma^2 v / (1 + k^2 gamma^2 v)`. Statuses:
  `"k_rho_singular"` (`1 + k rho = 0`), `"t_residual_infeasible"`
  (`R2_T >= 1`), `"ceiling_exceeded"` (no finite real outcome loading).
  The result has a new field `sign_product`, the sign product of the
  hypothesis itself.
* Group of two or more (`implied_structural_identity_targets_group()`).
  Strength is the SD of the group's contribution to each structural index.
  The treatment loading `x` and the normalized outcome loading `z` solve two
  successive quadratics with `k` inside; every admissible root is kept. At
  `k > 1` several solutions of one orientation can exist. The result has a
  new element `solutions` (all of them, ordered) and `r2_T_opp`; the
  top-level fields describe the first solution of each orientation. New
  statuses `"T_no_admissible_root"` and, per orientation,
  `"ceiling_exceeded"`.
* A group of one follows the signed single-benchmark rule at every `k`
  (matching magnitudes would add a second solution in which the benchmark's
  own coefficient has the opposite sign of the confounder's).
* Consequence to expect: a multiple is often infeasible. A benchmark that
  predicts the outcome well cannot be exceeded by much: for a single
  benchmark uncorrelated with the confounder the condition is
  `k^2 (g^2 + p^2 / w2) < 1`. Infeasible cells carry a status and `NA`,
  never a value.
* `benchmark_structural_range()`, `apesens(mode = "structural_range")`,
  `apesens(mode = "structural_strict")`, `bootstrap_structural_range()` and
  `apesens_aie(mode = "structural_range")` use the new inversion.
  `$details` gains `root` (label of the solution within its sign branch;
  part of every bootstrap key) and `own_branch` (whether the row's sign
  branch is the hypothesis itself: for a single benchmark only the branch
  with `s_T s_Y = sign(pi gamma)`; all four branches are still evaluated at
  the benchmark-oriented coordinate, as before).
* An exact structural solution is evaluated at its own coordinate. Under the
  closed-form engine `cap_r2` is no longer applied to it (a solution with a
  partial R2 between `cap_r2` and one would have been evaluated at the wrong
  coordinate under status `"ok"`). `cap_r2` still applies to the
  construction engine, to the observable modes and to the robustness-value
  grids.
* `gamma_max` no longer truncates continuous-treatment solutions by default
  (`NULL`: no bound for a continuous treatment, 20 for the root-finder of
  the binary path). A finite value still gives
  `"gamma_exceeds_gamma_max"`.
* The grid loops record infeasible cells in `status` and no longer warn once
  per cell; the directly called inversion functions keep their warnings.
* `apesens(mode = "structural_range")`: one envelope row per benchmark and
  multiple (benchmarks in the order given). Earlier versions split on `k`
  alone and pooled several benchmarks under the first. When a branch has
  several solutions at a cell, all of them enter the range.
* `apesens_aie()`: a multiple without any evaluable cell still has no
  envelope row; it is now recorded in `attr(envelope, "k_not_evaluable")`.
* **Not converted:** `apesens_aggregate()` still combines the `k = 1`
  loadings of its confounders and scales them (its output is unchanged).
  The binary-treatment simulation path (deprecated since 0.9.0) keeps its
  `k = 1` inversion. `breakdown_k()` works with multiples of the observed
  partial R2s and is unaffected.

### New

* `structural_multiples(fit, treatment, benchmark, cor_XU)`: per benchmark
  correlation, the multiple at which the implied APE on the toward-zero
  branch is zero (`k_zero`, the benchmark-scale counterpart of the
  point-estimate robustness value) and the largest feasible multiple
  (`k_max`), with the side that binds there.
* Full delta-method standard errors (population APE). Up to 0.9.2 every
  analytic standard error was the delta method over the probit coefficients,
  with the sample's regressors and the residual treatment variance held
  fixed. The full variance adds the estimated residual treatment variance
  (continuous treatment, at a coordinate with `R2_T R2_Y > 0`) and the
  sampling error of the average over the regressors:
  `g'Vg + Var(e_i)/n + 2 Cov(g'IF_i, e_i)/n`, with `V = vcov_fun(fit)`. With
  an HC0 covariance this is the sample variance of the summed influence
  values. Every evaluator returns both (`se_coef`, `se_full`);
  `sensitivity_sweep()` and the structural-range details carry them as
  columns. `se` (and `t`, the robustness value `rv_qa`, the band of
  `plot_sensitivity_curve()`) uses the full one. `options(apesens.se =
  "coefficient")` restores the old one; `options(apesens.se_binary = ...)`
  sets the choice for binary treatments separately. The added terms treat
  observations as independent (use the bootstrap for clustered data), and
  they are not added for an augmented fit of the construction engine. In
  the examples checked the two differ by 0.1-2%.
* `simultaneous_interval(estimate, draws, alpha)`: interval for a
  sensitivity range from the bootstrap distribution of the maximum deviation
  over labelled candidates. `apesens_simultaneous(result, boot)` applies it
  to an `apesens()` result and its bootstrap: candidates are the cells of
  the toward-zero branch, labelled by benchmark correlation and root
  (continuous treatment), or the two sign products (binary treatment).
  Resamples that lose a candidate are counted and reported
  (`n_incomplete`, status `"incomplete_draws"`, a warning), never dropped
  silently; grid points that are not evaluable in the full sample are
  reported as such (`n_not_evaluable`).

### Verification

* All `k = 1` rows of the labor-supply, doctor-visits and synthetic baseline
  cases equal 0.9.2 (largest difference 3e-14); the observable modes, the
  parameter sweep, the robustness values and `apesens_aggregate()` are
  identical with `options(apesens.se = "coefficient")`. The per-resample
  values of the bootstrap at `k = 1` (structural and observable, 60
  resamples, same seed) are identical as well.
* New tests: `test-inversion-under-k.R`, `test-full-variance.R`,
  `test-simultaneous.R`. Seven existing tests asserted finite results at
  multiples that are now infeasible in their designs; they use feasible
  multiples (or a weaker benchmark) and assert the status of the infeasible
  ones.

## apesens 0.9.2 (2026-11-19)

Two plots. No existing function changes: `R/ape_sens.R`, `R/ape_sens_aie.R`
and `R/sbi_aie.R` are byte-identical to 0.9.1, and every number the package
returned before is returned unchanged. The new code is in `R/plot_sens.R`.

### New

* `plot_sensitivity_curve(fit, treatment, result = NULL, boot = NULL, ...)`
  draws the implied APE against the latent-error correlation `r`, with a
  pointwise band, the naive estimate at `r = 0`, and vertical marks at the
  correlations at which the effect and its interval reach zero. The implied
  APE depends on a sensitivity coordinate and its signs only through
  `r = s_T s_Y sqrt(R2_T R2_Y / (1 - R2_T + R2_T R2_Y))`, so the curve is the
  whole sensitivity surface on one axis. The two marks are the robustness
  values of `apesens_rv()` on the `r` scale (a robustness value `x`
  corresponds to `|r| = x / sqrt(1 - x + x^2)`; both are returned).
  Continuous treatments use the closed form, written in `r`; binary
  treatments fit one fixed-correlation bivariate probit per point (default
  grid in steps of 0.05, each fit started from its neighbour, optional
  progress bar).
* With `result = ` one or more `apesens()` results, the benchmark multiples
  are located on the same axis below the curve: a point for a multiple
  evaluated at one coordinate, a bar from the weak to the strong end of a
  structural range. With `boot = ` the same analysis run with
  `bootstrap = TRUE`, each position gets a whisker (percentile limits of the
  resampled position).
* `plot()` method for `apesens()` results: the naive estimate with its
  confidence interval and, per benchmark multiple, the implied range (bar)
  or value (square). With `boot = ` the bootstrap result, a thin line gives
  the bootstrap interval of each entry: percentile limits of the resampled
  lower end and of the resampled upper end.
* Both return what they draw, invisibly (`"apesens_curve"` object with
  `curve`, `crossings`, `positions`; a data frame of rows for the ranges
  plot). `plot()` on a returned curve redraws it without refitting, and
  benchmark results can be added at that stage.
* `print()` method for the curve object.

### What the band and the intervals mean

The band of the curve is the sampling error of the implied APE at a
stipulated `r`. A benchmark multiple is an estimated position on that axis,
and its sampling error is not in the band (nor in the standard errors
`apesens()` reports at a multiple, which hold the benchmark's strength
fixed). The whiskers and the thin lines therefore come from the bootstrap
only: `apesens(..., bootstrap = TRUE)` refits the model and re-estimates the
benchmark in every resample, in every mode and for both treatment types.
Without a bootstrap result no interval is drawn at a benchmark multiple.

The thin line for a structural range is computed on the sign branches that
move the estimate toward zero (the cells behind the bar). It is not the
`ape_lo`, `ape_hi` printed for a bootstrap result in
`mode = "structural_range"`, which span all sign branches.

### Notes

* Base graphics, like `plot_sensitivity_contour()`. `grDevices` (part of
  base R) is added to `Imports` for the transparent band; no other
  dependency.
* The axis is the correlation itself: the implied APE is decreasing in `r`,
  so a negative naive estimate has its crossings at negative `r`.
* For a binary treatment the grid is limited to `|r| <= 0.9`, where the
  fixed-correlation fit is reliable.
* The ranges plot reads the per-cell table, so a call with several benchmark
  groups gets one block of rows per group. (`$envelope` of such a call still
  pools the groups under the first one; that is unchanged here.)
* Tests: `tests/testthat/test-plots.R`.

## apesens 0.9.1 (2026-11-18)

Bug fix in the outcome side of the grouped (`benchmark = list(...)`)
structural inversion for continuous `T`. Single-benchmark calls, binary
treatments, observable-mode calls and the closed-form evaluators are
unchanged. The AIE function changes only for a grouped benchmark in
`mode = "structural_range"`.

### The defect

The outcome-side equation of the grouped inversion (`.multirho_recover`) is
solved after squaring. Each nonnegative root of the squared equation
satisfies the original identity for one sign of the confounder's outcome
loading `gamma_U`, relative to the orientation of `U` fixed on the treatment
side. Versions 0.8.0-0.9.0 kept the root with the smallest residual in the
identity written for `gamma_U > 0` and returned `gamma_U = +sqrt(root)`.
Three consequences:

* A one-member group whose member loads negatively on `Y` did not reproduce
  the single-variable inversion, although the documentation said it did
  (`r2_Y` target 0.106 against 0.236 at `cor_XU = 0` on a test design). The
  0.8.3 fix covered the treatment side only.
* Grouped results depended on the coding of the outcome. Recoding `Y` as
  `1 - Y`, or `T` as `-T`, did not mirror the range (on a labour-supply
  example: `[0.018, 0.029]` at `k = 1` became `[-0.0260, -0.0256]` where the
  mirror image is `[-0.029, -0.018]`).
* When no root exists for `gamma_U > 0`, the root for `gamma_U < 0` was
  returned as the positive one under `status = "ok"`. This happens for a
  strong bundle even when every loading is positive.

With a positive naive APE, the worst-case-toward-zero branch of a group with
two or more members was already evaluated at the right root whenever that
root exists, so those ranges do not change. What can change for such a
group: the range when the naive APE is negative; the away-from-zero rows of
`$details`; the bootstrap envelope, which spans all sign branches (its bound
on the away-from-zero side); and grouped AIE ranges, where either sign
product can be the cancelling one.

### The fix

* Roots are classified by the sign of `gamma_U` for which they satisfy the
  unsquared identity.
* One-member group: `gamma_U` takes the sign of the benchmark's naive
  coefficient, and that solution serves every sign branch. The group
  reproduces `implied_structural_identity_targets()` for either sign of
  either loading, including the status when the feasibility ceiling is
  exceeded.
* Two or more members: the identity fixes `gamma_U^2` only, so both
  orientations are solutions. Sign branches with `s_T * s_Y = +1` use the
  `gamma_U > 0` solution and branches with `s_T * s_Y = -1` use the
  `gamma_U < 0` solution. The `r2_Y_target` and `gamma_struct` columns of
  `benchmark_structural_range()` are therefore per branch.
* An orientation without a solution gets `status = "ceiling_exceeded"` and
  `NA`, never the other orientation's root.
* `apesens()` no longer reports the away-from-zero branch as the worst case
  when the toward-zero branch is not evaluable; such a cell is left out of
  the range, and the range is `NA` when no cell is evaluable. The same guard
  applies to the bootstrap envelope. `print()` now says so whenever cells
  were left out of a range, not only when a bound is `NA`.
* `implied_structural_identity_targets_group()` gains the fields `r2_Y_opp`,
  `gamma_struct_opp` and `status_opp` (the solution for branches with
  `s_T * s_Y = -1`). The existing fields keep their meaning: the
  `gamma_U > 0` solution, or for a one-member group the benchmark-aligned
  one, whose `gamma_struct` is now signed like the single-variable function's.
* `apesens_aie()` with a grouped benchmark in `mode = "structural_range"`
  takes its targets per sign branch in the same way, and sets
  `aie_if_cancels` or `aie_if_amplifies` to `NA` when only one orientation
  was evaluable and the value would lie on the wrong side of the naive AIE.

### Consequences elsewhere

* `apesens_aggregate()` and the deprecated
  `binary_structural_simulation_grouped()` are not edited and read the
  top-level solution: the `gamma_U > 0` one for two or more members, and for
  a one-member group the benchmark-aligned one, which is now signed. For a
  group without that solution they now stop, or return `NA`, where they used
  the relabelled root.
* The bootstrap guard covers the case where the toward-zero branch fails in
  every replicate. When it fails in some replicates only, its interval is
  computed from the replicates that succeeded, as for any other cell; the
  count is in `$details$n_boot_ok`.
* For groups with two or more members the treatment-side convention is
  unchanged: `U` is oriented to load nonnegatively on `T`, `cor_XU` is read
  relative to that orientation, and a recoding of `T` mirrors the range only
  over a `cor_XU` grid symmetric about zero. With a scalar `cor_XU` other
  than zero, recoding the sign of one member changes the prior, so the range
  is invariant to member coding only at `cor_XU = 0` or when the member's
  correlation is recoded with it.
* Not changed, and now a visible difference: a single benchmark and a
  one-member group evaluate the sign branch opposite to the benchmark's own
  orientation at the benchmark-oriented coordinate, whereas a group with two
  or more members solves that orientation separately.

### Checks

* Population inputs built from the identities recover `gamma_U` of either
  sign to 1e-10. A one-member group equals the single-variable call in all
  four loading-sign combinations. Ranges mirror to 1e-10 when `Y` or `T` is
  recoded. With a real confounder as strong as a two-member bundle the
  matched branch is within 1.2% of the truth for either orientation (0.9.0:
  +40% and +12% for the negative orientation). New
  `tests/testthat/test-grouped-yside-root.R`; one test in `test-groups.R`
  asserted the relabelled root and now asserts the status.
* Unchanged to the last digit: the grouped validation designs of the
  accompanying paper (block 02b, six designs) and the grouped ranges of its
  labour-supply application.

## apesens 0.9.0 (2026-11-07)

Binary treatments are now evaluated exactly. Continuous-treatment results, the
AIE functions and the simulation-based AIE functions are unchanged.

### New evaluator

* New `binary_fixed_r(fit, treatment, r2_T, r2_Y, sign_prod)`: the implied APE
  of a binary treatment at a stipulated coordinate. With a confounder `U`
  independent of `X`, the outcome and treatment probits form a recursive
  bivariate probit with latent correlation
  `r = s_T s_Y sqrt(R2_T R2_Y / (1 - R2_T + R2_T R2_Y))`, and the implied APE is
  the discrete change at the normalized outcome coefficients. The function
  maximizes the likelihood with `r` fixed (BFGS, analytic score; bivariate
  normal CDF by 32-point Gauss-Legendre quadrature) and reports a sandwich
  delta-method SE, optionally cluster-robust. Nothing is simulated and the
  covariates may have any distribution. This is Proposition
  binary-closed-form of the accompanying paper; on three designs with
  Gaussian, rare binary and skewed covariates its mean relative error is
  below 0.5% and its 90% interval covers 88.4-90.6% (paper block 02h).
* New `latent_benchmark_r2(fit, treatment, benchmark)`: the latent partial
  R2s of a benchmark or group, from the probit of `T` on `X` and the naive
  outcome probit.

### Changed behaviour

* `apesens()` with a binary treatment uses the new evaluator in every mode,
  anchored at `k` times the benchmark's latent partial R2s (observable
  strength, `U` independent of `X`). `cor_XU` is not used (a message says so
  when it is supplied) and the result records `mode = "observable"` and
  `engine = "biprobit_fixed_r"`. `$details` has one row per (`k`,
  `sign_prod`); the four sign pairs collapse exactly to the two sign
  products. `$envelope` gives the range over sign products and the worst
  case toward zero (`ape_wc`, `t_wc`). Multiples whose implied R2 reaches one
  are reported as `status = "inadmissible"`, not truncated. `cluster` now
  gives cluster-robust SEs without bootstrapping; `bootstrap = TRUE` runs the
  generic case/cluster bootstrap of the whole procedure. A single group is
  supported in every mode.
* `apesens_rv()` with a binary treatment finds the robustness values by
  root-finding on the worst-case branch of the new evaluator
  (`method = "biprobit_fixed_r"`; new `cluster` argument).
  `engine = "construction"` keeps the old construction as a cross-check.
* The shared query engine behind `sensitivity_sweep()`,
  `benchmark_sensitivity()` and `breakdown_k()` evaluates binary treatments
  with the new evaluator (`engine = "closed_form"`, the default), and
  `benchmark_covariates()` reports the treatment-side R2 of a binary
  treatment on the latent scale, so those functions agree with `apesens()`.
* `benchmark_structural_range()` stops for a binary treatment with grouped
  benchmarks (the grouped inversion is continuous-T algebra).

### Retired

* `binary_structural_simulation()`, `binary_structural_simulation_grouped()`
  and their bootstrap wrappers are deprecated. They recover `beta_T` at
  `k = 1` and hold it fixed as the confounder grows, so rows at `k != 1`
  omitted the coefficient channel: on a test design the truth at `k = 2, 3`
  was 0.113 and 0.095, these functions gave 0.273 and 0.399, and the new
  evaluator gives 0.120 and 0.092 (paper block 02h). Those rows are now `NA`
  with `status = "retired_k_ne_1"`; `legacy_k = TRUE` reproduces the old
  values. Rows at `k = 1` are unchanged. Any result at `k != 1` from
  `apesens()` on a binary treatment under 0.3.0-0.8.3 should be recomputed.
* `apesens_rv_sim()` is deprecated and forwards to `apesens_rv()`. It plugged
  in the naive SE at every coordinate and assumed Gaussian covariates in its
  inversion (`rv_qa` 0.001 on the Boston mortgage data at t = 3.5). The old
  implementation is kept as the internal `.apesens_rv_sim_legacy()`.

### Checks

* The package reproduces the fixed-correlation bivariate probit of the
  paper's replication code exactly on the mortgage and job-training
  applications (maximum differences in APE, SE and robustness values: 0).
* New `tests/testthat/test-binary-fixed-r.R`.

## apesens 0.8.3 (2026-11-06)

Bug fix in the grouped (`benchmark = list(...)`) structural inversion,
continuous and binary `T`.  APE-side single-variable functions, the AIE
functions and all observable-mode paths are unchanged.

### The defect

The treatment-side quadratic of the grouped structural inversion
(`.multirho_recover`, and the inline copy in
`binary_structural_simulation_grouped`) has two roots, which are the two
orientations of the hypothetical confounder `U` at the stated `cor_XU`
(the structural model is invariant under
`(U, pi_U, gamma_U, rho) -> (-U, -pi_U, -gamma_U, -rho)`, so the other root
at `rho` equals the chosen root at `-rho`).  Pre-0.8.3 code took the
nonnegative root unconditionally.  For a ONE-member group whose member
loads NEGATIVELY on `T`, that root is `|pi_OLS|/(1 - rho)`, whereas the
single-variable inversion (`implied_structural_identity_targets`), which
orients `U` like the benchmark, gives `pi = pi_OLS/(1 + rho)`.  The two
engines therefore answered different hypotheses at the same `cor_XU`
whenever the benchmark loaded negatively and `cor_XU != 0` (on a synthetic
DGP with loading -0.7 and `cor_XU = 0.3`: recovered `|pi_U|` 0.996 vs
0.536, `r2_T` 0.67 vs 0.19).  A draft of the paper stated the
single-member reduction as `|pi| = |pi_OLS|/(1 + rho)` for the nonnegative
root, which is false for `pi_OLS < 0`; this was found by a Lean 4
formalisation of the paper's algebra.  The
existing test "grouped-{X} == single-variable" passed because its
benchmark loads positively.

### The fix

* For a single-member group the root is now sign-aligned with the
  benchmark's loading (`sign(pi_U) = sign(pi_OLS)`), so a one-member group
  reproduces the single-variable inversion exactly for either sign of the
  loading (new regression test `test-grouped-root-sign.R`).
* For `K >= 2` the nonnegative root is kept: `U` is oriented to load
  nonnegatively on `T`, and `cor_XU` is read relative to that orientation.
  This is now documented in `?implied_structural_identity_targets_group`;
  for bundles whose members load on `T` with mixed signs, sweep `cor_XU`
  over values symmetric about zero (the paper's replication code now
  does so).

## apesens 0.8.2 (2026-10-14)

Behaviour-changing release for the AIE side only. `apesens_aie()` (and
`bootstrap_apesens_aie()`) gain an `engine` argument, default
`"closed_form"`, which evaluates every sensitivity cell with the exact
pseudo-true map of the paper's Appendix B instead of the
synthetic-confounder construction. APE-side functions are unchanged.

### The defect this fixes

* **The construction engine was biased for the AIE, in the same
  direction in every sign branch.** `apesens_aie()` built the orthogonal
  basis on a design matrix that omitted the `var1:var2` column, so the
  constructed confounder carried an `X1*X2` loading (sample correlation
  about 0.11-0.16 on the canonical matched-confounder design) and the
  augmented refit shrank the interaction coefficient toward zero in all
  four `(s_T, s_Y)` branches (0.268 to 0.23 at `k = 1`, to 0.18 at
  `k = 2`). Cells therefore sat below the naive AIE by roughly ten to
  thirty times the exact correction, and the reported envelopes never
  contained the naive estimate. The "15% / 0% / 0% coverage of the true
  AIE at k = 1, 2, 3" documented for versions 0.7.0-0.8.1 (and the
  stratified "same-sign 34% / opposite-sign 0%" pattern) were produced
  by this defect, not by a property of the AIE.

### The new engine

* At a cell `(a, b, s_T, s_Y)` the hypothetical confounder has
  `E[U'|X] = m1*var1 + m2*var2 + (controls)` with
  `m1 = s_T*sqrt(a)/sd(x1_perp)`, `m2 = -m1 * pi_hat[var2]`,
  `Var(U'|X) = 1 - a`, `gamma_U = s_Y*sqrt(b/((1-b)(1-a)))`,
  `S = 1/sqrt(1-b)`, and the implied AIE is
  `naive + (c1/S) A2 + (c2/S) A1 - (c1 c2/S^2) A0` with `c_j = gamma_U m_j`
  and `A`-moments of the naive fit (the exact bias identity, Appendix B).
  Standard errors propagate the naive-coefficient uncertainty through the
  map by the delta method (naive AIE gradient plus the analytic gradient
  of the correction), holding the stipulated coordinate fixed, as the APE
  closed form does.
* The map depends on the signs only through `s_T*s_Y`, so the four
  branches collapse pairwise and straddle the naive estimate, exactly as
  the theory requires. On the canonical matched-confounder design the
  closed-form cell values agree with the exact map's prediction to
  machine precision and the fixed-coordinate point estimate recovers the
  true AIE (within 1% at the true coordinate on designs with 17-35%
  confounding bias).
* Cost: milliseconds per cell. `mode = "structural_range"` no longer emits
  the large-`n*p` heads-up message unless `engine = "construction"`.

### Interpretation

* The envelope is a range of implied point estimates and has no sampling
  component; it must be read against the naive sampling interval (or with
  `bootstrap = TRUE`). The AIE's confounding bias is typically small
  relative to sampling noise, so the range is usually narrower than one
  SE. The print and summary methods, the file header and the
  documentation were rewritten accordingly; the old "Coverage caveat"
  numbers were removed.
* `engine = "construction"` reproduces the pre-0.8.2 behaviour and is
  retained for reproduction of earlier output only; its print method
  carries a warning.

### Other

* New regression tests in `tests/testthat/test-aie-closed-form.R`:
  default engine; reduction to the naive AIE at zero confounding;
  pairwise sign collapse and straddling of the naive estimate; recovery
  of the true AIE at the true coordinate on a strong-confounding design;
  the construction engine still runs behind the flag; `engine` is passed
  through the bootstrap.

## apesens 0.8.1 (2026-07-04)

Bug-fix and hardening release following a full package audit. No
numerical results change on valid inputs; the release fixes two RNG /
parallelization bugs that silently corrupted specific workflows,
rejects a set of silently-mishandled inputs with informative errors,
and hardens degenerate-result paths.

### Bug fixes

* **Binary-T bootstrap resampling collapse (audit A1 — the worst
  finding).** `.implied_structural_identity_targets_binary()` called a
  bare `set.seed(sim_seed)` with no save/restore of the caller's RNG
  state, resetting the global RNG to a fixed state on every call.
  `bootstrap_binary_structural_simulation()` drew its resample indices
  *inside* the replicate loop, after that reset — so replicates
  2..`n_boot` drew IDENTICAL indices and the bootstrap distribution
  collapsed to essentially two points. The inversion now saves and
  restores `.Random.seed` (same pattern as `.binary_grouped_inversion`),
  and the bootstrap pre-generates all replicate indices before the loop,
  mirroring the other bootstrap functions (case and cluster logic
  unchanged). Bootstrap results from
  `bootstrap_binary_structural_simulation()` (and
  `apesens(bootstrap = TRUE)` on binary T with a single benchmark)
  produced before this fix should be re-run. As a side effect, calling
  any binary-T entry point no longer perturbs the caller's RNG stream.
* **Promise serialization to PSOCK workers (audit A2).**
  `bootstrap_structural_range()`,
  `bootstrap_binary_structural_simulation_grouped()`,
  `bootstrap_apesens_aie()`, `apesens()`'s bootstrap paths (via
  `.bootstrap_apesens_cells`), and `apesens_rv_sim()` now `force()`
  every argument their worker-shipped closures touch before any
  cluster is created. Pre-0.8.1, calling them with `n_cores > 1` and
  arguments given as expressions referencing caller-local objects
  (e.g. `k = kk`, `inversion_n_sim = cfg$n_sim`) crashed on the
  workers with "object '...' not found".
* **Bootstrap error masking.** When every bootstrap replicate fails,
  the stop message now includes the FIRST underlying error message
  (previously an opaque "All bootstrap replicates failed." made
  configuration errors like A2 undiagnosable).
* **Regex injection in `apesens_aie()` (audit B8).** User-supplied
  variable names are now regex-escaped (new internal `.escape_regex`)
  before being pasted into the interaction-detection and
  column-selection patterns; names containing metacharacters (e.g.
  `I(x^2)`-style model-matrix columns) no longer corrupt the match.
* **Degenerate-result hardening (audit B5/B9/B10).** `apesens()`
  envelopes now report `NA` bounds (instead of `Inf`/`-Inf` from an
  empty `min`/`max`, with warnings) when every cell at a
  (benchmark, k) is non-evaluable, and `print.apesens_result()` adds a
  one-line note listing the non-`"ok"` statuses; `apesens_rv()` /
  `apesens_rv_sim()` no longer crash when all sign branches at a grid
  point are `NA` (guard copied from `breakdown_k`); `print()` and
  `summary()` on a degenerate `apesens_aie` result print "No evaluable
  cells; see $details$status" instead of erroring.

### New validations

* **Shared fit validation** (new internal `.check_probit_fit`, wired
  into `apesens()`, `apesens_rv()`, `apesens_rv_sim()`,
  `apesens_aggregate()`, `binary_structural_simulation()` (+ grouped
  and both bootstrap wrappers), `apesens_aie()`, and
  `apesens_aie_sbi()`):
  - non-binomial families now stop ("apesens requires a
    binomial-family fit") — a gaussian fit with a response inside
    (0, 1) used to pass silently after `as.integer` truncation;
  - non-probit links (e.g. logit) are accepted with a one-line
    `message()` that the model is re-fit as a probit internally;
  - fits with prior weights or offsets are rejected (the internal
    refits silently dropped them, audit B1);
  - 2-level factor and logical responses now WORK (mapped to 0/1 and
    matching the numeric-Y answer); numeric responses must be exactly
    0/1; matrix (`cbind`) responses and >2-level factors stop with an
    informative message (audit B2/B3);
  - covariates named with the reserved internal column names `Y`,
    `T_`, `U` (plus `U_construct` on the AIE side) are rejected —
    previously they were silently overwritten in the internal
    data-frame assembly (audit B4).
* **Treatment-linearity guard** (new internal
  `.check_treatment_linear`, audit A3): `apesens()`, `apesens_rv()`,
  `apesens_rv_sim()`, `apesens_aggregate()`, and
  `binary_structural_simulation()` (+ grouped and bootstrap wrappers)
  now stop when the fit contains any term involving the treatment
  other than the bare treatment (`T:Z`, `I(T^2)`, `poly(T, 2)`,
  `log(T)`, ...). Pre-0.8.1 such fits ran silently and understated the
  model's actual APE (56% on a `T*Z` test DGP). Interaction effects
  belong to `apesens_aie()`.
* **Argument validation sweep** (audit B6/B7): treatment / benchmark
  name checks with informative messages in the binary bootstrap
  wrappers (previously "subscript out of bounds"); `alpha` checked in
  (0, 1) at every entry taking it; `n_boot >= 2` enforced; `cor_XU`
  scalar entries validated in (-1, 1) in `apesens()` and
  `apesens_aggregate()`; `apesens()` with binary T and a grouped
  benchmark list of length > 1 now stops (the first group used to be
  used silently); `apesens_rv_sim()` validates `inversion_n_sim` and
  `signs`.

### Deprecations

* `benchmark_structural()` is formally deprecated (`.Deprecated`); it
  has long been documented as divergent/experimental and
  will be removed in a future release. Use
  `implied_structural_identity_targets()` +
  `benchmark_structural_range()` instead.

### Documentation and infrastructure

* `DESCRIPTION` now declares `parallel` and `graphics` in `Imports`
  (both were used but undeclared; audit A4); the `importFrom(stats,)`
  list gained `cor`, `cov`, `lm` so the package works under
  `R_DEFAULT_PACKAGES=NULL`.
* Non-ASCII glyphs in 5 `cat()` lines replaced with portable `\u`
  escapes; README refreshed to the v0.8.x feature set; `.tmp.*`
  file-sync residue removed from the package tree.
* `man/apesens_rv.Rd` no longer claims continuous-T-only (binary T
  auto-handled since v0.6.1); `man/apesens.Rd` gains an "Input
  validation (v0.8.1)" section; `man/apesens_rv_sim.Rd` documents the
  fixed `n_cores` promise footgun; `man/multi_seed_mc.Rd` marks
  `benchmark_structural` deprecated.
* New regression tests in `tests/testthat/test-v081-fixes.R` and
  `tests/testthat/test-v081-audit.R` covering every fix above.

## apesens 0.8.0 (2026-06-10)

Major correctness release following an independent mathematical
verification of the whole procedure.
The core algebra of the package was confirmed exact (orthogonal
construction, delta-method gradients, the Mode 2/3 attenuation closed
form, the AIE finite-difference engine), but several calibration layers
carried hidden unit-scale assumptions or algebra errors. All are fixed
here. **Numerical output changes for any analysis whose variables are
not unit-scale** — which is essentially every raw-unit empirical
application. Unit-scale simulation DGPs reproduce previous results to
within Monte Carlo tolerance.

### Corrected mathematics

* **B1 — Mode 2/3 is now invariant to the benchmark's units.** The
  structural-identity inversion previously fed *raw-scale* OLS and
  probit coefficients into formulas that are exact only for a
  unit-conditional-variance benchmark (the theory defines the benchmark
  as residualized and standardized). The benchmark is now standardized
  internally; recovered `pi`/`gamma_struct` are per SD of the
  residualized benchmark. With a benchmark of conditional sd 2, the old
  code recovered (0.35, 0.24) where the truth was (0.7, 0.7) and lost
  most of the intended correction.
* **B2 — Mode 2/3 no longer assumes `Var(T | X, U) = 1`** (continuous
  treatments). The structural T-equation error variance is identified
  from the observed `Var(T | X)` under the structural-identity
  hypothesis (`s2 = w2 - pi^2 (1 - rho^2)`), with a new
  `t_residual_infeasible` status when the hypothesis is inconsistent
  with the data. The old hardcoded normalization overstated the
  implied confounder strength by `~Var(T|X,U)`-fold (3.1x on the
  verification DGP) and pushed implied APEs past the truth. The
  `gamma` solve is now closed form (no `uniroot`).
* **B3 — the grouped scalar-rho `"structural"` interpretation**
  (default since v0.5.1) no longer uses the `r/(1-r)` heuristic chain,
  which ignored OVB-through-T on both legs and applied no de-dilution
  on the T side (its "exact for single-variable bundles" claim was
  false). It now routes through the corrected joint inversion; a
  single-member group reproduces the single-variable Mode 3 inversion
  exactly.
* **B4 — `.multirho_recover` rewritten.** Three errors fixed: (i) the
  T-side quadratic used `rho' Sigma rho` / `pi' Sigma rho` where the
  population decomposition `pi_OLS = pi_b + pi_U Sigma^{-1} rho`
  requires `rho' Sigma^{-1} rho` / `pi' rho` (the old version was exact
  only for uncorrelated bundles); (ii) the Y-side `a_X`/`a_T`
  conditional-expectation coefficients were computed with incorrect
  formulas; (iii) root selection took the smaller quadratic root
  unconditionally, where the sign-consistent branch of the (squared)
  equation must be selected via the unsquared residual. Inputs are now
  all in the Sigma_T space (`gamma_naive * sd_T`, previously `sd_Y`),
  and the observed `Var(T | X)` enters per B2. Under exact structural
  identity at Sigma_T = I the old code recovered `gamma_U` 18% low;
  the new code is exact in population.
* **Binary-T paths**: the single-variable and grouped binary
  inversions standardize the benchmark/bundle internally (B1); the
  grouped binary path uses consistent Sigma_T-space scaling for the
  bundle gammas and index (previously mixed sd_Y/sd_T spaces); the
  conditional draw of U is replaced by the exact Gaussian smoothing
  identity, removing Monte Carlo noise from the APE step.
* **`apesens_aggregate`** targets use the observed `Var(T | X)` (B2)
  and the per-SD spec strengths (B1); dead code removed from
  `apesens_rv_sim`.
* **`binary_structural_simulation()` now works on user fits whose
  treatment is not named `T_`.** The binary inversion hardcoded
  `coef(naive_fit)[["T_"]]` (the internal refit convention) and errored
  with "subscript out of bounds" on any directly supplied fit with a
  different treatment column name; the treatment name is now threaded
  through (`treatment_name` argument on the internal inversion).
  This silently produced all-NA apesens cells in one simulation block of
  the paper under every previous version.

### New: closed-form evaluation engine

* All continuous-T evaluation paths gain an
  `engine = c("closed_form", "construction")` argument, with
  **`"closed_form"` the new default**. Under the procedure's own
  maintained assumptions, the pseudo-true map between naive and full
  probit coefficients inverts analytically and the Gaussian smoothing
  identity collapses the implied APE to
  `(beta_full / sigma_c) * mean(phi(eta_naive))` — no synthetic-U
  construction, no augmented refits, no achieved-R2 root-finding, no
  construction seed. It is exactly scale-invariant, matches the
  construction engine to within its Monte Carlo tolerance on canonical
  DGPs, and is ~100x faster per cell (robustness values compute in
  ~0.1 s instead of minutes; bootstraps that took an hour take
  seconds). The construction engine is retained via
  `engine = "construction"` as a cross-check — agreement between the
  two engines is itself a diagnostic of the conditional-Gaussianity
  assumption — and remains the only engine for binary treatments
  (which auto-fall-back) and for `benchmark_structural_range_mc()`
  (whose purpose is quantifying construction noise).
* `engine` is exposed on `apesens()`, `benchmark_structural_range()`,
  `bootstrap_structural_range()`, `benchmark_sensitivity()`,
  `sensitivity_sweep()`, `breakdown_k()`, `apesens_rv()`, and
  `apesens_aggregate()`. The closed-form rows report
  `b_target = NA` (no construction step), `delta_aug = gamma_U` (the
  implied structural loading), and achieved R2s equal to the targets
  by definition. Closed-form SEs propagate the naive-coefficient
  sampling uncertainty through the inversion map by the delta method.

### Tests

* New `test-scale-invariance.R` (21 expectations): benchmark-rescale
  invariance, T-rescale equivariance, recovery under
  `Var(T|X,U) != 1`, grouped-equals-single-variable on one-member
  groups, multirho exactness for correlated bundles, engine agreement,
  and the zero-confounding reduction to the naive APE. The full suite
  (293 expectations) passes.

## apesens 0.7.11 (2026-06-02)

Bug-fix release.

* **`apesens(..., bootstrap = TRUE)` now works in every mode.**
  Previously `mode = "observable"` and `mode = "structural_strict"`
  silently ignored `bootstrap = TRUE`: they spent no bootstrap effort,
  returned the analytical (delta-method) SE, and attached no `per_boot`,
  `alpha`/`boot_kind` attributes, or `ape_lo`/`ape_hi` columns — so the
  user got an analytical interval instead of the bootstrap they
  requested. Only `mode = "structural_range"` honoured it. All three
  modes now route through a shared case/cluster bootstrap engine and
  produce the same contract: per-replicate `per_boot`, the
  `n_boot`/`n_boot_successful`/`alpha`/`boot_kind` attributes, and
  percentile `ape_lo`/`ape_hi` CIs on `$details` and `$envelope` at the
  requested `alpha`, honouring `cluster` and the resampling seed. The
  `$envelope` worst-case-sign bound carries its bootstrap CI and SD.

* `apesens_aie()` was already correct here (its bootstrap path is not
  mode-gated); a regression test now covers its observable-mode
  bootstrap as well.

## apesens 0.7.10 (2026-06-02)

Documentation-only release. No code or behaviour changes; closes the
remaining `R CMD check` documentation gaps.

* **Newly documented exports.** Added help pages for three exported
  functions that previously had none: `apesens_aggregate()`
  (multi-confounder aggregation), `binary_structural_simulation_grouped()`
  (grouped binary-T structural sensitivity), and
  `bootstrap_binary_structural_simulation_grouped()` (its bootstrap
  wrapper).

* **Filled-in argument docs.** `?apesens_rv_sim` now documents
  `n_cores`, and `?benchmark_structural_range` now documents
  `group_interpretation` — both were present in the function signatures
  but missing from the Rd `\usage` / `\arguments` (codoc mismatches).

## apesens 0.7.9 (2026-06-02)

Usability release. Adds a progress bar to every bootstrap path. No
numerical changes; existing scripts and tests run unchanged.

* **Progress bar for bootstraps.** All bootstrap entry points now
  show a progress bar by default: `apesens(..., bootstrap = TRUE)`,
  `apesens_aie(..., bootstrap = TRUE)`, and the standalone
  `bootstrap_structural_range()`,
  `bootstrap_binary_structural_simulation()`,
  `bootstrap_binary_structural_simulation_grouped()`, and
  `bootstrap_apesens_aie()`. Serial runs (`n_cores = 1`, the default)
  use a base-R `utils::txtProgressBar`. Parallel runs
  (`n_cores > 1`) use `pbapply::pblapply` when the (Suggested)
  `pbapply` package is installed, and otherwise fall back to the
  previous plain `parallel::parLapply` while noting how to enable a
  live bar — so the parallel default path is unchanged for users
  without `pbapply`.

* **New `progress` argument.** Each function above (and the two
  `apesens()` / `apesens_aie()` wrappers) gains `progress = TRUE`.
  Set `progress = FALSE` for quiet runs (scripts, logs, automated
  tests). The existing `verbose` argument is unchanged; its
  per-replicate "boot b/n" messages are suppressed while a progress
  bar is active to avoid clobbering the bar.

* `pbapply` added to `Suggests`; `utils` added to `Imports`.

## apesens 0.7.8 (2026-06-01)

Ergonomics + reframing release for `apesens_aie()`. No numerical
changes; existing scripts and tests continue to run unchanged.
The motivating investigation lives at
`inst/investigations/findings.md` (working notes; not part of the public
source repository) — coverage and performance evidence for the AIE
side.

* **`print.apesens_aie_result()` reframed.** The output now leads
  with the "directional what-if, NOT a coverage interval" framing
  and a pointer to `apesens_aie_sbi()`, instead of burying that
  caveat at the bottom under a multi-section result table. The
  envelope table and the directional summary columns are unchanged.

* **Per-`k` progress messages under `verbose = TRUE`.** Both the
  observable and structural_range loops emit one
  `message("apesens_aie: k = ..., N cells")` line per `k` iteration
  so long runs no longer look identical to a hang. Off by default.

* **Heads-up message on `structural_range` + large `n * p`.** When
  `mode = "structural_range"` is invoked on a fit with
  `nobs(fit) * length(coef(fit)) >= 200,000` (typical of CRE probit
  fits with many `factor()` dummies), `apesens_aie()` now emits one
  `message()` at function entry estimating wall-clock and pointing
  to `apesens_aie_sbi()` as the coverage-calibrated alternative
  whose cost does not scale with `p`. Suppress via
  `suppressMessages()`. No behavioural change.

* **`?apesens_aie` Rd updated.** Adds two new sections — "Coverage
  caveat (read before reporting)" with the empirical numbers (12%
  at k=1, 0% at k≥2 on the matched-confounder DGP; 50 reps), and
  "Performance heads-up" documenting the `structural_range` scaling
  and the entry-time message. The `\seealso` now cross-references
  `apesens_aie_sbi` first.

## apesens 0.7.7 (2026-06-01)

Bug-fix release. No API changes; existing scripts continue to run
unchanged. `aie_glm_2way_cc()` gains an optional `data =` argument used
internally by `apesens_aie()` (default `NULL` preserves prior behaviour).

* **Fix: `apesens()` and `apesens_aie()` errored on probit fits whose
  formula contained inline non-bare terms** like `factor(year)`,
  `poly(x, 2)`, `I(x^2)`, `log(x)`, or `a:b` interactions. Surface
  symptoms were:
    - APE side: `Error in str2lang(x): unexpected numeric constant` (R
      can't parse `Y ~ T_ + ... + factor(year)1877` because the design-
      matrix-expanded column name `factor(year)1877` is not a valid
      bare R identifier).
    - AIE side: `Error: object 'year' not found` (the augmented fit's
      `update()` step and `aie_glm_2way_cc()`'s perturb-then-
      model.frame loop both re-parse the original formula and need the
      RAW `year` column, which `model.frame(fit)` does not expose —
      that column is stored under its evaluated name `factor(year)`).

* Two new internal helpers handle this cleanly without forcing every
  caller through `make.names()`-style sanitization (which would mangle
  `factor(year)2001` into `factor.year.2001` and lose interpretability):
    - `.safe_glm_fit()` (APE side): backticks every RHS identifier in
      the formula string so non-syntactic design-matrix labels parse
      as identifiers, then strips the surrounding backticks R injects
      into the resulting `coef` / `qr` / `R` / `effects` name vectors
      so downstream by-name lookup (`coef(fit)[["factor(year)2002"]]`,
      `match(name, colnames(X_design))`) keeps working. Used by
      `fit_naive_probit()`, `fit_augmented_probit()`, `pseudo_latent_T()`,
      and the three binary-T inversion sites
      (`implied_structural_identity_targets_binary()`,
      `binary_structural_simulation_grouped()`, `apesens_rv_sim()`).
    - `.recover_original_data()` (AIE side): recovers the original raw
      data frame from `fit$call$data` (with `fit$na.action` row drops
      respected), so `update(fit, . ~ . + U_construct, data = ...)`
      preserves the original `factor(year)` term and re-evaluates it
      against the raw `year` column. `aie_glm_2way_cc()` and
      `bootstrap_apesens_aie()` use it too.

* `aie_glm_2way_cc()` gains an optional `data =` argument. When
  `apesens_aie()` builds the augmented fit, the augmented fit's
  `$call$data` is a function-local symbol that the formula's global
  environment cannot resolve — so the augmentation step now threads
  its `df_aug` data frame in explicitly. End users who call
  `aie_glm_2way_cc()` directly continue to get the recover-from-fit
  behaviour by leaving `data` at its `NULL` default.

* Regression tests in `tests/testthat/test-nonbare-formula.R` pin
  down the user-facing fix: `apesens()` and `apesens_aie()` run
  cleanly on the four classes of non-bare term (factor / poly / I /
  interaction), and numerics match a pre-expanded-dummy equivalent
  model up to the slight randomness of the orthogonal-basis
  construction. 238 / 238 testthat expectations pass on v0.7.7.

## apesens 0.7.6 (2026-05-31)

Bug-fix release. No API or numerical changes; existing scripts continue
to run unchanged.

* **Fix: `apesens(..., mode = "structural_range")` errored with
  "names do not match previous names" when `cor_XU` contained a mix
  of values for which the structural-identity inversion succeeded
  (`status = "ok"`) and values for which it hit the implied-strength
  ceiling (`status = "ceiling_exceeded"`).** Surface symptom in the
  wrapper was an `apesens()` call failing with this rbind error and
  returning `NULL`; the underlying cause was a column-name mismatch
  in `benchmark_structural_range()` between the diagnostic NA-row
  schema for ceiling-exceeded cells (column `b_target`) and the
  successful-cell schema (column `b_target_construction`). Aligned
  to `b_target_construction` (the ok-path name, preserving the
  schema users have been inspecting). Triggered by a simulation block
  of the paper (`Cor(X, U) > 0` scenarios at strong correlations) and by any
  user-supplied `cor_XU` grid that mixes sign-flips with the data's
  actual rho when the naive |gamma_hat_X| approaches the ceiling.

## apesens 0.7.5 (2026-05-28)

Documentation-only release motivated by a mathematical review of the
paper's theory. No code behavior changes.

* **SBI calibration reframed as prior-predictive, not fixed-DGP
  frequentist.** The previous wording ("frequentist posterior CI",
  "coverage-calibrated") in `apesens_aie_sbi()` and its Rd
  overstated the claim. The corrected framing follows the SBI
  calibration theorem of the paper: when the empirical DGP
  is drawn from the corpus prior, the credible interval covers the
  true AIE with nominal probability. This is what the validation runs
  measured empirically (holdout DGPs drawn from the same prior the
  corpus was built from). It is NOT the same as fixed-DGP
  frequentist coverage at each true theta-zero. Updates:
    - `R/sbi_aie.R` file header and print method now use the
      prior-predictive framing explicitly.
    - `?apesens_aie_sbi` adds a "Calibration: what is being claimed"
      section that states the prior-predictive formal claim and
      contrasts it with fixed-DGP coverage.
    - Title softened from "Coverage-Calibrated SBI Posterior" to
      "Prior-Predictive-Calibrated SBI Posterior".

  The empirical evidence is unchanged — the 97-100% coverage figures
  of the validation runs are valid prior-predictive coverage. Only the
  framing was tightened to match the formal theorem.

* **Structural-inversion identification clarified.** Theorem 1 of
  the revised paper identifies the structural
  *magnitudes* |pi_U| and |gamma_U|, not signed parameters. The Rd
  files for `implied_structural_identity_targets()` and
  `implied_structural_identity_targets_group()` now state this
  explicitly, with a pointer to the four-sign grid `(s_T, s_Y)` in
  `sensitivity_sweep()` / `benchmark_structural_range()` that
  handles the sign branching downstream. This was always how the
  code worked; the docs now say so.

No changes to function signatures, return values, or numerical
results. Existing scripts continue to run unchanged.

## apesens 0.7.4 (2026-05-26)

Packaged SBI for AIE. The coverage-calibrated alternative
to `apesens_aie()`'s structural-inversion conditional-what-if output.
Validated in development runs; promoted here from
development code to the installed package.

New exports:

* `build_aie_sbi_corpus(N, n_per, n_cores, seed, verbose)` — builds
  the SBI training corpus by forward simulating from a prior over
  AIE-relevant structural parameters. Returns
  `apesens_aie_sbi_corpus`. Recommended N: 5,000-20,000 for applied
  use. PSOCK-parallelised via `n_cores`.
* `filter_aie_sbi_corpus(corpus, k_max)` — benchmark conditioning.
  Keeps DGPs where the simulated unobserved U is at most `k_max`
  times as strong as the benchmark observable on each axis (latent
  loading + correlation with the primary interacted variable).
  Mirrors the applied-research interface of `apesens_aie()`'s `k`
  multiplier.
* `apesens_aie_sbi(fit, interaction_vars, benchmark, corpus, k_max,
  estimator, ...)` — top-level wrapper. Extracts the 11-feature
  query vector from the user's actual probit fit, dispatches to
  either k-NN (default; no extra dependency) or QRF (requires
  `ranger`), and returns posterior median + 90% + 95% CIs for each
  `k_max` value.

Output class `apesens_aie_sbi_result` with print method that shows
the per-`k_max` posterior summary plus a prior-support diagnostic
(how many query features fall within the corpus range; flags
extrapolation).

`ranger` added to Suggests (for the QRF estimator). k-NN is the
default, runs on base R.

Coverage semantics. Unlike `apesens_aie()`, the `apesens_aie_sbi()`
output IS a frequentist coverage interval on the true AIE, calibrated
in-sample to nominal coverage on tested DGPs (97-100% empirical at
90% nominal in the validation runs). The two functions answer
complementary questions and can be reported alongside each other.

5 new testthat blocks (16 expectations + 1 skipped for ranger
absence). Full suite: 211 expectations passing, 0 failed.

Source file: `R/sbi_aie.R` (new; it supersedes the development
version of the same code). The packaged version is annotated with
the file-header methodological framing and uses internal `.`-prefixed
helpers to keep the public namespace small.

## apesens 0.7.3 (2026-05-26)

Bootstrap for `apesens_aie()`. Mirrors the APE-side
`bootstrap_structural_range()` machinery added in v0.1.2 / v0.6.4.

Changes:

* New exported function `bootstrap_apesens_aie()`. Resamples the
  underlying data (case OR cluster), refits the user's glm formula
  per replicate, re-runs the full apesens_aie pipeline, and aggregates
  per-cell results into `aie_mean`, `aie_sd`, `aie_lo`, `aie_hi`
  with `n_boot`, `n_boot_successful`, `alpha`, `boot_kind` attributes.
* New exported function `bootstrap_aie_envelope()`. Takes the raw
  per-replicate details (from `attr(.., "per_boot")`) and produces a
  per-\eqn{k} table of bootstrap CIs on the four directional summaries:
  `aie_if_cancels`, `aie_if_amplifies`, `aie_range_lo`, `aie_range_hi`.
  Computes the directional summaries WITHIN each replicate first
  (so the bootstrap CI is on the procedure's per-realization answer
  to a specific substantive question), then aggregates across
  replicates.
* `apesens_aie()` gains `bootstrap = FALSE` and the associated args
  (`n_boot = 200`, `alpha = 0.05`, `cluster = NULL`, `n_cores = 1L`,
  `boot_seed = 20260526`). When `bootstrap = TRUE`, the function
  internally calls `bootstrap_apesens_aie()` and `bootstrap_aie_envelope()`
  and attaches `boot_per_cell` + `boot_envelope` to the result.
* Print method auto-detects a bootstrap-augmented result and shows
  bootstrap percentile CIs on `aie_if_cancels` and `aie_if_amplifies`
  beneath the point-estimate envelope, with a one-line caveat that
  the CIs capture sampling uncertainty under the SAME conditional
  what-if hypothesis (not coverage of the true AIE).
* PSOCK parallelisation via `n_cores > 1L` with pre-generated
  `boot_idx_list` for determinism across worker order. Same
  `boot_seed` gives bit-identical results across serial / parallel
  runs (verified to 1e-12 in the test suite and to 0.00e+00 in the
  smoke test).
* 5 new testthat blocks in `test-aie.R` covering: aggregate
  structure, the `bootstrap = TRUE` dispatch path, grouped benchmark
  + bootstrap, cluster bootstrap, and serial-vs-parallel determinism.
  Full suite: 195 expectations passing, 0 failed, 0 errors.

Backward compatibility preserved: every v0.7.2 script continues to
work without modification (bootstrap defaults to FALSE).

Cost note. With `n_boot = 30`, `n = 2000`, `mode = "structural_range"`,
3 cor_XU values, 2 k values, single benchmark: 110s serial, 50s
parallel (4 cores). Scales linearly in `n_boot`. For an applied
paper analysis at `n_boot = 200`, expect 10-15 minutes on 4 cores.

Coverage note. As with all `apesens_aie` output: bootstrap CIs are
sampling-distribution intervals on the procedure's conditional
answer, not coverage intervals on the true AIE. The v0.7.1 reframe
applies unchanged. See `R/sbi_aie.R` for coverage-calibrated
alternative.

## apesens 0.7.2 (2026-05-26)

Grouped-benchmark support for `apesens_aie()`. Mirrors the
APE-side grouped benchmark machinery added in v0.4.0 / v0.5.0 / v0.5.1
/ v0.6.0. Builds on top of the v0.7.1
interpretive reframe (which made it safe to extend the API surface
without compounding the conditional-vs-coverage conflation).

Changes:

* `apesens_aie()` now accepts `benchmark` as either:
  - a character scalar (single-variable benchmark, unchanged), or
  - a named list of length 1 whose single element is a character
    vector of group members, e.g.
    `benchmark = list(SES = c("inc_z", "edu_z"))`.
* Grouped Mode 1 (observable) anchors at the bundle's joint partial
  R² statistics (via the existing `benchmark_covariates(..., groups =)`
  helper).
* Grouped Mode 3 (structural_range) anchors at the bundle's joint
  STRUCTURAL strength via
  `implied_structural_identity_targets_group()`, which applies the
  latent-attenuation correction r/(1-r) to the joint observable R²s.
* Multivariate-rho `cor_XU` prior supported in grouped Mode 3 only:
  pass a NAMED numeric vector with one entry per group member, e.g.
  `cor_XU = c(W1 = 0.20, W2 = 0.05)`. The function dispatches through
  the existing multirho machinery and labels the row in `details` with
  a formatted rho summary (e.g. `"W1=0.200,W2=0.050"`).
* Result object gains three new components: `benchmark_label`
  (display name), `benchmark_members` (character vector of all
  members), `benchmark_is_group` (logical). `print()` and
  `summary()` use these to display the bundle properly.
* `details` in structural_range mode gains a `rho_label` column for
  unambiguous identification of the (k, rho) cell — needed because
  the cor_XU column is NA in the multirho case.
* Input validation rejects: unnamed list, list with > 1 element,
  group members that don't exist in `model.matrix(fit)`, group
  members that coincide with the interacted variables, and group
  labels that collide with an existing covariate name.
* Multivariate-rho `cor_XU` on single-variable benchmark or on
  observable Mode raises clear errors instead of silently mis-routing.
* 5 new testthat blocks in `test-aie.R` covering: grouped Mode 1,
  grouped Mode 3 scalar rho, grouped Mode 3 multivariate rho,
  grouped {single member} approximate agreement with single-variable
  inversion, and all six malformed-input error paths. Full suite:
  178 expectations passing, 0 failed, 0 errors.

Backward compatibility: every v0.7.1 script keeps working without
modification (the existing scalar `benchmark = "name"` API and all
existing result-object component names are preserved exactly).

Note on coverage. The grouped extension does NOT fix the AIE coverage
issue documented for v0.7.0 / v0.7.1. The structural-inversion output
remains a directed sensitivity statement under a stipulated
structural-identity hypothesis, not a coverage interval — the v0.7.1
reframe (print method, summary method, non-coverage disclaimer) all
apply to grouped results unchanged. See `?apesens_aie` and
`R/sbi_aie.R` for the coverage-calibrated alternative.

## apesens 0.7.1 (2026-05-26)

Interpretive reframe of `apesens_aie()`. No change to the
underlying computation; the changes are user-facing semantics and
documentation. Resolves the issue that applied users naturally read the
v0.7.0 "envelope" output as a coverage interval, when the structural-
inversion procedure for AIE is in fact a directed sensitivity statement
under a stipulated structural hypothesis (simulations had established
that AIE coverage is not calibrated, and that this cannot be fixed by
setup tweaks alone).

Changes:

* New `direction` argument to `apesens_aie()`:
  `c("both", "cancels", "amplifies", "as_supplied")`. The default
  ("both") shows both directional summaries; "cancels" / "amplifies"
  show only the cancellation- or amplification-case answer;
  "as_supplied" additionally prints the per-sign breakdown for users
  with a directional prior on `(s_T, s_Y)`.
* New directionally-named envelope columns: `aie_if_cancels`,
  `aie_if_amplifies`, `aie_range_lo`, `aie_range_hi`, `aie_range_width`.
  The legacy columns (`aie_min`, `aie_max`, `aie_wc_toward_zero`,
  `aie_wc_away_from_zero`, `aie_full_width`) are preserved as exact
  aliases for backward compatibility; scripts written against v0.7.0
  continue to work without modification.
* New `summary.apesens_aie_result()` S3 method walks through three
  substantive questions (Q1 cancellation, Q2 amplification, Q3 full
  range) for a focal `k` and emits a verdict per question, plus the
  naive sampling CI for reference.
* Rewritten `print.apesens_aie_result()`: drops "envelope" framing,
  uses "implied AIE range under stipulated structural hypothesis," and
  ends with an explicit non-coverage disclaimer citing the empirical
  coverage figures of those simulations.
* Rewritten file header in `R/ape_sens_aie.R`: leads with the
  interpretive framing, explains why the APE vs AIE coverage difference
  is structural (two cancelling bias channels for AIE), points users to
  the SBI alternative in `R/sbi_aie.R` for coverage-calibrated AIE
  inference.
* Updated `man/apesens_aie.Rd` to document the new argument, the new
  columns, the `summary()` method, and the strengthened scope section.
* 4 new testthat blocks (`test-aie.R`) covering the new columns, the
  `direction` argument, per-sign output for `direction = 'as_supplied'`,
  and the `summary()` return value. Full suite: 121 expectations passing
  (was 104 + AIE expansion), 0 failed.

## apesens 0.7.0 (2026-05-20)

Average Interaction Effect (AIE) extension.

* New `apesens_aie(fit, interaction_vars, benchmark, ...)` runs the
  apesens machinery on the AIE of a two-way continuous-continuous
  interaction in a fitted probit. Mirrors `apesens()` but operates on
  the cross-partial of Pr(Y=1).
* New `aie_glm_2way_cc(fit, var1, var2)` computes the naive AIE on a
  fitted GLM (probit, logit, or linear), matching the analytic engine
  of Radean (2023) / Stata `ginteff` to machine precision.
* Output object class `apesens_aie_result` with print method. Envelope
  reports both worst-case-toward-zero and worst-case-away-from-zero
  summaries, plus the full span across the four sign combinations.
* Scope and known limitations are documented in `?apesens_aie`. In
  brief: the structural-inversion envelope on AIE is not coverage-
  calibrated under scalar-additive confounding; empirical coverage at
  90% nominal is approximately 26% on a representative matched-
  confounder DGP. The function therefore reports the implied AIE under
  the analyst's stipulated structural-identity hypothesis, not a
  frequentist coverage interval.

## apesens 0.6.5 (2026-05-19)

Preparation for distribution from a private GitHub repository.

* DESCRIPTION updated with URL and BugReports fields pointing to the GitHub
  repository.
* An internal cross-reference removed; the procedure is
  documented in the package's two vignettes and the accompanying paper.
* Added `.Rbuildignore` and `NEWS.md`.

No code changes; behaviour is identical to 0.6.4.

## apesens 0.6.4 (2026-05-18)

Parallel bootstrap for continuous-T sensitivity.

* `bootstrap_structural_range()` and `apesens()` gain an `n_cores` argument.
  PSOCK-cluster parallelization across bootstrap replicates; serial behaviour
  preserved with the default `n_cores = 1`. Bootstrap is deterministic
  regardless of worker order (resample indices are pre-generated).
* Empirical speedup on n_boot = 20, n = 1500: ~2.5x with 4 cores.

## apesens 0.6.3 (2026-05-18)

* `apesens_rv_sim()` gains parallel grid sweep via `n_cores`.
* New `bootstrap_binary_structural_simulation_grouped()` for case/cluster
  bootstrap on binary-T grouped Mode 3.
* `apesens()` removes the "grouped binary T + bootstrap" error.

## apesens 0.6.2 (2026-05-18)

* Full (K+1)-dimensional structural inversion for grouped binary T,
  replacing the v0.6.1 mixed-scale approximation.
* New `apesens_rv_sim()` providing a simulation-based Robustness Value for
  binary treatments, alternative to the orthogonal-construction
  `apesens_rv()`.

## apesens 0.6.1 (2026-05-17)

* Performance optimization: hoisting deterministic quantities in binary-T
  inversion (~33% per-inversion speedup).
* `apesens_rv()` now supports binary treatments via orthogonal construction.
* New `binary_structural_simulation_grouped()` for grouped Mode 3 with
  binary treatments.

## apesens 0.6.0 (2026-05-17)

* Multivariate-rho extension for grouped Mode 3: `cor_XU` may be supplied as
  either a scalar (uniform across bundle members) or a named numeric vector
  (per-observable correlation prior). Auto-detected; closed-form recovery
  via block algebra of the joint covariance.

## apesens 0.5.2 (2026-05-17)

* `apesens_rv()`: benchmark-free Robustness Value for continuous treatments.
  Smallest r on the diagonal R^2_T = R^2_Y = r that drives the worst-case
  APE to zero. Companion to `breakdown_k()`.

## apesens 0.5.1 (2026-05-17)

* Grouped Mode 3 latent-attenuation fix. New `group_interpretation` argument
  on grouped queries with values `"structural"` (default; structural-twin
  semantics, non-trivial cor_XU envelope) and `"observable"` (backward
  compatibility with v0.5.0; equivalent to grouped Mode 1).

## apesens 0.5.0 (2026-05-17)

* Grouped Mode 3 (sensemakr-style joint partial R^2 for a bundle of
  observables). Replaces the v0.4.0 "grouped + structural" error.
  Continuous T only.

## apesens 0.4.0 (2026-05-17)

* Grouped benchmarks: `benchmark_sensitivity()` and `apesens()` accept a
  named list of character vectors as the `benchmark` argument; computes the
  joint partial R^2 of the bundle and runs Mode 1 anchored on the bundle.

## apesens 0.3.0 (2026-05-16)

* Binary-T bivariate-probit-style simulation: new
  `binary_structural_simulation()` bypasses the orthogonal-construction
  bottleneck for binary treatments. Recovers the structural APE to within
  Monte Carlo accuracy.
* `apesens()` auto-dispatches by treatment type (continuous vs binary) when
  `mode = "structural_range"`.

## apesens 0.2.0 (2026-05-16)

* Latent-aware orthogonal basis for binary treatments via Albert and Chib
  (1993) pseudo-latent. New `pseudo_latent_T()`.

## apesens 0.1.0 (2026-05-15)

Initial package skeleton. Continuous-T probit APE sensitivity with three
benchmark modes, breakdown-k search, observed-covariate benchmarks,
`vcov_fun` plug-in for robust SEs.
