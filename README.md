# fevar: the variation left after fixed effects

See what variation is left to identify a coefficient once you add fixed effects, who
carries it, and whether the estimate survives without its most influential groups.
fevar works on a `fixest` model from your own script (`feols()`, `fepois()`, `feglm()`), or
on a dataset with a fixed-effects specification. Results are data frames, `ggplot2` plots,
models for `fixest::etable()` and LaTeX tables.

| Question | Functions |
|---|---|
| How much variation in x survives the fixed effects? | `fevar()`, `variance_table()`, `sequential_decomp()`, `shapley_decomp()`, `plot_raw_vs_resid()`, `plot_decomp()`, `plot_shapley()` |
| Which observations identify the coefficient? | `id_weights()`, `weight_summary()`, `lorenz_curve()`, `plot_lorenz()`, `plot_fwl()`, `plot_heatmap()` |
| Which groups, and whom does the estimate speak for? | `weight_by_group()`, `plot_weight_by_group()`, `switcher_table()`, `balance_table()`, `negative_weight_share()`, `plot_negative_weights()` |
| Does it survive dropping the most influential groups? | `influence_table()`, `plot_influence()`, `drop_influential()`, `plot_drops()`, `latex_drops()`, `amip()`, `plot_amip()`, `contrib_threshold()`, `plot_drop_path()` |
| How does it change across specifications? | `compare_specs()`, `plot_compare()`, `plot_compare_density()` |
| Reproduce or export | `r_code()` (fixest code for every number), `export_table()` (residuals and weights per observation) |

## Install

```r
# install.packages("remotes")
remotes::install_github("andbbus/fevar")
```

After reinstalling, restart R: a session where fevar is already loaded keeps the old
version. From a clone of the repository, `R CMD INSTALL .` installs it and
`pkgload::load_all()` loads it for development.

**Help.** Every function has a help page: `?fevar` to start, `?drop_influential` and so on.
`?"fevar-package"` gives an overview by question, and `help(package = "fevar")` lists every page.
The pages are generated from the comments in `R/` with
`Rscript -e 'roxygen2::roxygenise(roclets = "rd")'`.

## Use with a model from your script

```r
library(fixest)
library(fevar)
m <- feols(y ~ treat + z + i(year) | hh + village^year, data = d, cluster = ~village)
f <- fevar(m)                          # the first coefficient; or fevar(m, x = c("treat", "z"))
f                                      # share of variance left after the FE
weight_summary(f)                      # effective N; how few observations hold 50% / 90% of the weight
plot_lorenz(f); plot_fwl(f)
weight_by_group(f, group = "district") # any column of d, also ones not in the model
inf <- influence_table(f, group = "village", refit = 20)
plot_influence(inf)
dr <- drop_influential(f, group = "village", k = 2)   # drop the 2 most influential together
dr; etable(dr$models)
plot_drops(dr)                         # the coefficient and its 95% CI after each drop
latex_drops(dr, file = "tables/drops.tex", title = "Dropping influential villages")
```

The functions also take the model itself (`weight_summary(m)`): they run `fevar(m)` first
and say so. Doing it once with `f <- fevar(m)` is faster.

* `fevar(m)` takes the outcome and every regressor exactly as fixest built them
  (`model.matrix(m)`), on the model's own sample (`obs(m)`), with its fixed effects,
  weights and standard errors. So `i()`, `log()`, factor dummies, `a:b` and `subset =`
  carry over. It checks that it gets the model's coefficient and SE back, and warns if not
  (most often a model whose fixed effects did not converge: refit with `fixef.tol = 1e-10`).
* Name the coefficients as in `coef(m)` (`"treat"`, `"x1:treat"`, `"year::2010"`). Every
  function that takes `x` accepts these names, and `x` defaults to the first one.
* The data are found from the model's call. If that object has changed or is gone, pass it:
  `fevar(m, data = d)`.
* Only the model's columns are copied. With more than about 2 GB of regressors (a big
  categorical as a control), `fevar()` stops and suggests moving it into the fixed effects,
  which leaves the coefficient on x unchanged.
* Works on `feols()`, `fepois()` and `feglm()` models, including one model taken from a
  `csw0()`/`sw()` list (`fevar(m[[2]])`). Not supported: IV, `fenegbin()`, and a whole multiple
  estimation (pass one model).
* A `feols()` model with an offset is OLS of y − offset, so that difference is the outcome
  fevar analyses (shown as "y minus offset").

**Poisson and other GLMs.** At its estimate, a Poisson (or other GLM) model is a weighted
least-squares fit: β is the coefficient of the *working response*
z = Xβ + (y − μ)/μ on X and the fixed effects, with *working weights* ω·μ (prior weight ×
fitted mean; for other families ω·(dμ/dη)²/V(μ)). `fevar()` rebuilds z and these weights from
the model, so every number keeps its meaning, now with the working weights:
* the identifying weights are ω·μ·x̃² / Σ ω·μ·x̃², with x̃ residualized under the same weights.
  An observation with a small fitted mean carries little weight, however much x varies there.
* contributions sum exactly to β, and the FWL plot shows the residualized working response;
* the share of variance left and the SDs are weighted by the working weights; the nominal
  means in `balance_table()` use only the prior weights;
* the offset is taken into account (it is recovered from the model's linear predictor).

This describes the model locally, at its estimate: drop a group and μ changes. So every
refit (`influence_table()`, `drop_influential()`, `contrib_threshold()`) re-estimates the
Poisson model itself, with the same offset, weights and standard errors, and
`drop_influential()` recomputes the working response after each drop.

**Groups.** `weight_by_group()`, `influence_table()` and `drop_influential()` take the same
`group`, whatever the groups are (villages, firms, products, countries):

| `group =` | Groups |
|---|---|
| `"product"` | each value of a column (also a column that is not in the model) |
| `c("exporter", "year")`, `"exporter^year"`, `~exporter^year` | each combination of the columns |
| `"id[year]"` | the ids of a FE term with slopes |
| a vector, or a data frame of columns | each value; one per row of the data, or one per observation of the estimation sample (in the order of `obs(m)`) |
| `NULL` (influence and drops) | each observation |

* `"a + b"` is refused: in fixest it means two separate groupings (as in `cluster = ~a + b`),
  so pass them one at a time. An unknown column gets an error that lists the model's FE
  terms and cluster variables, the groupings that come with the estimation.
* Rows whose group value is missing (in any of its columns) form the group `"(missing)"`,
  listed last. It keeps its share of the weight, so the weights still sum to 1, but it is
  never refit or dropped; `missing_as_group = TRUE` treats it like any other group.
* Printouts, plots and LaTeX tables say "product groups", "exporter × year groups" or
  "observations". `name = c("firm", "firms")` (or one word for both, `name = "series"`) puts
  your own words there.
* `id = c("exporter", "product", "year")` labels single observations ("exporter E1, product
  P3, year 2016") instead of their row numbers. If it does not identify observations, the
  row number is added.

**Influence.** `influence_table(f, group = "village")` gives one row per group (one row
per observation without `group`):

| Column | Meaning |
|---|---|
| `weight` | Share of the identifying weight (all rows sum to 1). |
| `contribution` | Σ ω x̃ ỹ / Σ ω x̃² over the group's observations. All rows sum to β. |
| `slope` | contribution / weight: the group's own residualized slope. β is the weight-average of these. |
| `beta_without`, `change`, `change_se`, `se_without` | Refit without the group: the new β, its change, the change in standard errors of β, the new SE. |

Dropping a group also re-estimates the fixed effects and controls, so `beta_without` comes
from refitting the model. Which groups to refit is decided by how far each would move β if
the residualized x and y stayed fixed, δ = (β·weight − contribution) / (1 − weight):
* `direction = "either"` (default) ranks by |δ|; `direction = "toward_zero"` by how far
  dropping the group moves β towards zero.
* `refit = 20` (default) refits the 20 highest-ranked groups; `refit = "all"` refits every
  group. With more than 5,000 groups or observations, `"all"` stops and says how long it
  would take; give a number to run that many anyway.
* The refit rows come first, sorted by their actual change. Each refit takes about as long
  as the model itself.

**Dropping several together.** `drop_influential(f, group = "village", k = 2)` drops the k
most influential groups (or observations, without `group`) together:
* At each step the residualized x and y are recomputed on the remaining sample, the 20
  highest-ranked groups (`candidates =`, or `"all"`) are refit, and the one that moves β most
  is dropped. A group can become influential only once another one is gone, and this catches it.
* `direction = "toward_zero"` (default) is the robustness check: can a few groups carry the
  result? `"either"` drops the groups that take β furthest from the full-sample estimate,
  in either direction, so two drops never cancel each other out.
* The result prints one row per step (what was dropped, β, SE, p, the change in SEs of the
  full-sample β). `$models` holds the model on the full sample and after each drop, for
  `etable()`. For `fevar()` fits these re-estimate your own `feols()` call on the subsample,
  so they keep your variable names, clustering and settings. `$rows` are the data rows dropped.
* `plot_drops(dr)` (or `plot(dr)`) plots the coefficient and its confidence interval on the
  full sample and after each drop, with each step's p-value. The intervals are those of
  `$models`, as `confint()` and `etable()` give them (your standard errors; t or normal as
  fixest uses for that model). `level = 0.9` changes the level. To compare sequences, pass
  several: `plot_drops(observations = drop_influential(f, k = 5), villages = drop_influential(f,
  group = "village", k = 5))`. A longer `k` shows how fast the estimate erodes.

**LaTeX table.** `latex_drops(dr, file = "tables/drops.tex")` writes the drop sequence as a
booktabs table (needs `\usepackage{booktabs, threeparttable}`) for `\input{}`; without `file`
it prints the code. The numbers are those of `plot_drops()` and `etable(dr$models)`. It is a
separate step, so changing the table does not re-run the refits. Options:

| Option | What it does |
|---|---|
| `title` | `\caption{}` above the table. Default: "Coefficient on x after dropping the most influential …"; `FALSE`: none. |
| `caption` | The note under the table. Default: how the drops were chosen, the standard errors, the interval level. Your text replaces it (`auto_note = TRUE` keeps the default after yours); `FALSE`: none. |
| `label` | `\label{}`, e.g. `"tab:drops"`. |
| `layout` | `"rows"` (default): one row per step. `"columns"`: one column per step, like a regression table, with (SE) and [CI] under the estimate. About 4–5 steps fit a page with intervals. |
| `stats` | Besides the estimate, any of `"se"`, `"ci"`, `"p"`, `"n"` (default), `"change_se"`, `"obs_dropped"`. |
| `coef_label`, `dropped_labels` | Names in the table: `coef_label = "Minimum wage"`; `dropped_labels = c("Firm A12", "Firm B7")` instead of row numbers (or `id =` in `drop_influential()`). |
| `stars`, `digits`, `level` | `stars = TRUE` (\* 0.1, \*\* 0.05, \*\*\* 0.01, or your three thresholds); decimals; interval level. |
| `font_size`, `placement`, `standalone` | `"small"`; `"htbp"`; `TRUE` for a document that compiles on its own. |

Several results go in one table, as panels (or column blocks), named by their arguments:
`latex_drops(Observations = dr1, Villages = dr2, file = ...)`. Title, caption, labels and panel names
are LaTeX as you write them (`$\beta$` works; a literal `_` or `%` needs a backslash); names
from the data and the model are escaped. The file is overwritten if it exists.

**How many units would change the result (Broderick, Giordano and Meager).**
`amip(f, x = c("fert", "rain"), group = "village")` counts, for each coefficient, how many
groups (or observations, without `group`) must be dropped for it to lose significance,
change sign, or become significant with the opposite sign, by the linear approximation of
Broderick, Giordano and Meager (the Approximate Maximum Influence Perturbation):
* Each group's first-order effect on β is computed once from the identifying residuals (no
  refits), the groups that move β towards zero are sorted, and their effects added up. The
  counts are where this linear path crosses each threshold, in groups and observations,
  as numbers and shares of the sample. `$sets` lists the groups dropped, in order.
* The standard error is held at its full-sample value, and the critical value is the one
  the model's p-values use (t with fixest's degrees of freedom, or normal). The sign count
  needs no SE; the two significance counts do not account for how the SE changes as units
  are dropped.
* The approximation ignores that the fixed effects and controls are re-estimated without
  the set, so it can miss in either direction. Each set is refit once (`refit = FALSE` to
  skip): the printout shows β and p without it, and whether it does cross the threshold.
  `drop_influential()` gives the exact greedy path.
* `plot_amip(a)` (or `plot(a)`) draws each coefficient's linear path in units of its
  full-sample SE, signed to start above zero, with the critical value dashed: the lines
  cross zero where the sign flips. Several results, e.g. by household and by village, go
  in separate panels: `plot_amip(households = a1, villages = a2)`.

## Use with a dataset

Without a model, describe the specification with `fe_spec()` and fit it with `fe_fit()`.
The result works with every function above.

```r
library(fevar)
d <- demo_data("sim_concentrated")      # or read_data("panel.dta"); demo_choices() lists the demos
s <- fe_spec(x = "fert", y = "yield", controls = "rain", fe = c("hh", "year"), unit = "hh", time = "year")
f <- fe_fit(d, s)
variance_table(f); weight_summary(f, "fert"); switcher_table(f, "fert")
balance_table(f, "fert", c("hh_size", "region"), term = "hh")
plot_fwl(f, "fert"); plot_lorenz(f, "fert"); plot_heatmap(f, "fert")
compare_specs(d, list(year = fe_spec(x = "fert", y = "yield", fe = "year"), twfe = s))
cat(r_code(s, "d"))
```

**Fixed effects.** `fe =` takes anything fixest accepts: `"id"`, `"year"`, `"region^year"`
(interacted), `"id[year]"` (a slope for each id), or several in a vector or separated by `+`.
Controls accept fixest terms too (e.g. `"i(year)"`). `unit =` and `time =` are optional
panel ids, used only by `plot_heatmap()` and `plot_negative_weights()`.

**Interactions.** Variables of interest and controls can be interactions, not only
variables in levels.
* Write `a:b` (or `a:b:c`) in `x =` or `controls =`.
* An interaction of interest becomes its own column (`treat_x_post`, shown as
  "treat × post") and gets everything a plain variable gets: share of variance left,
  identifying weights, FWL plot, switchers, comparison across specifications. Its
  identifying variation is what is left after the FE, the controls (e.g. the main
  effects) and the other variables of interest.
* With a categorical part (e.g. `fert:region`) there is one term per category
  (`fert_x_region_R2`, …). When the main effect (`fert`) is also in the model, the first
  category is the reference and is left out, exactly as `i(region, fert, ref = "R1")`
  in fixest. Write `a:i.code` to treat a numeric code as categorical and `a:c.z` to
  force a numeric part. At most one categorical part and 30 categories per interaction.
* Controls written `a:b` are passed to fixest as they are.

**Reading files.** `read_data()` reads csv/tsv/txt, Stata .dta, SPSS .sav/.por, SAS
.sas7bdat, Excel, parquet/feather (with `arrow`) and rds. Labelled Stata/SPSS values become
plain numbers (so a labelled 0/1 treatment stays usable); variable labels are kept in
`attr(d, "var_labels")`. Dates and other numbers with a class (zoo `yearmon`, `difftime`)
become plain numbers (a `yearmon` is year + (month − 1)/12): fixest would otherwise convert
them to text on every fit, which takes tens of seconds on a million rows. In csv and Excel
files, text columns that hold only numbers become numeric; `.` (Stata's missing in an
exported csv), `NA`, `N/A` and empty cells are missing. Semicolon-separated files with
decimal commas are read by `fread` as usual.

## Definitions

Notation: x is a variable of interest, W the controls, F the fixed effects, ω the
optional regression weights.

* **Estimation sample.** Rows complete on every variable used (and with positive
  weight), then singletons removed repeatedly (fixest `fixef.rm = "singletons"`). Every
  number uses this one sample.
* **Share of variance left (FE only)** = Σω ẋ² / Σω (x − x̄)², with ẋ = x residualized
  on F alone. It equals 1 − R² of x on the FE.
* **Identifying variation**: x̃ = x residualized on F, W and the other variables of
  interest. By FWL, β = Σω x̃ ỹ / Σω x̃². A variable with no x̃ left is flagged
  *fully absorbed*, not dropped.
* **Effect of a one-SD change.** β × SD(x), β × SD(ẋ) and β × SD(x̃). Mummolo & Peterson
  (2018) argue that the within SD is the realistic scale for interpreting β.
* **Identifying weights** w_i = ω_i x̃_i² / Σ ω_j x̃_j² (sum to 1). β is the
  w-weighted average of the slopes ỹ_i / x̃_i (Aronow & Samii 2016; the same as ididvar's
  weights). **Effective N** = 1/Σw², and **largest weight** = max w (Halkiewicz 2026).
* **Groups with variation (switchers)**: for each FE term, the groups in which x is
  not fully explained by that term (x not constant within the group; for `id[t]`, not a
  straight line in t). Miller, Shenhav & Grosz (2023) call the selection this creates
  "selection into identification".
* **Implicit sample**: the means of other variables under w, compared with the plain
  sample means. Large differences mean the coefficient speaks for a different
  population than the sample.
* **Negative weights** (binary x): treated observations with x̃ < 0 enter β with a
  negative weight (Jakiela 2021). In staggered TWFE these are typically long-treated cells.
* **Contributing sample**: observations are dropped in increasing order of weight and
  the model is refit, to find the largest set whose removal moves β and its SE by less
  than the tolerance (default 5%, as in ididvar). This is a grid search followed by
  bisection; the path need not be monotone, so the result is approximate.
* **Units to change the result** (`amip()`): dropping group g changes β, to first order, by
  Δ_g = β W_g − C_g = −Σ_{i∈g} ω_i x̃_i ê_i / Σ ω x̃², minus the derivative of β with respect
  to the group's data weights (Broderick, Giordano and Meager), where W_g and C_g are the
  group's identifying weight and contribution. With the groups that pull β towards zero
  sorted by Δ_g, the count for a threshold is the smallest k with
  sign(β) · (β + Δ_(1) + … + Δ_(k)) / SE₀ below it: c (significance lost), 0 (sign), −c
  (significant with the opposite sign).
* **Step-by-step decomposition**: share left as FE terms are added in the chosen order.
  The order changes the steps but not the end point. The **Shapley split** averages over
  all orders (up to 6 blocks, 2^k fits).

## Tests

From the package folder:

```sh
Rscript -e 'testthat::test_local()'
```

The tests check:
* the FWL identity for one-way, two-way, interacted, slope and weighted FE;
* residuals against `lm()` with explicit dummies, which is independent of fixest;
* the share left against manual demeaning;
* that singletons are removed iteratively;
* that absorbed variables are flagged;
* concentration and switchers on a simulated panel;
* negative weights under staggered adoption;
* common-sample comparison and file reading;
* that the generated code reproduces the numbers;
* that `fevar(m)` returns the model's coefficient and SE (feols and fepois with offset and weights, feglm logit, a model from a `csw0()` list; with `i()`, `log(y)`, weights,
  `subset`, `a:b`, varying slopes, `fixef.rm = "none"`), gives the same weights as
  `fe_fit()` on the same specification, and that `influence_table()` refits equal
  `feols()` without that group or observation;
* on trade-style data (exporter × product × year), that every way of writing `group` gives the
  same groups, that what is not one grouping is refused, that missing group values are never
  refit or dropped unless asked, and the wording of printouts, plots and LaTeX tables;
* that `amip()`'s change for each group equals the numerical derivative of β with respect to
  the group's weights (OLS with two-way FE, with prior weights, and Poisson), that its counts
  are where the linear path crosses each threshold, that its refits equal `feols()` without
  the set, and that its critical value reproduces the model's p-values.

## Related tools (Nov 2026)

| Tool | What it does |
|---|---|
| [fwlplot](https://cran.r-project.org/package=fwlplot) | Residualized scatter with fixest |
| [ididvar](https://vincentbagilet.github.io/ididvar/) | Identifying-variation weights, effective sample, drop-and-refit |
| [regweight](https://github.com/ddimmery/regweight) | Aronow–Samii implicit weights |
| [zaminfluence](https://github.com/rgiordan/zaminfluence) | Broderick–Giordano–Meager robustness metric |
| [panelView](https://cran.r-project.org/package=panelView) | Treatment / missingness plots of panels |
| [panelcert](https://github.com/profsms/panelcert) | Leverage concentration, exact tests |
| [ExPanD](https://cran.r-project.org/package=ExPanDaR) | Shiny panel explorer with FE regressions |

References: Aronow & Samii (2016, AJPS); Mummolo & Peterson (2018, PSRM); Miller,
Shenhav & Grosz (2023, JHR); Jakiela (2021, arXiv 2103.13229); Breuer & deHaan (2024,
JAR); Halkiewicz (2026, arXiv 2608.04839).
