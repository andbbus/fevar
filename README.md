# fevar: FE variation viewer

See what variation is left to identify a coefficient once you add fixed effects.
Load a dataset, choose the variables of interest (x), an optional outcome (y),
controls and any fixest fixed-effects specification, and the app shows:

| Tab | What it answers |
|---|---|
| **Overview** | Estimation sample (missing values, singletons), regression, number of FE groups that have variation in x, warnings. |
| **Variation left** | For every variable: SD and share of variance before / after the FE, and the *identifying* share for x (after FE + controls + other x). Histograms raw vs residualized. Step-by-step decomposition by FE term, or an order-free Shapley split. |
| **FWL plot** | ỹ against x̃ (Frisch–Waugh–Lovell). Its slope is the regression coefficient. Points or binned means; hover shows unit/time. |
| **Where it lives** | Identifying weights w = x̃²/Σx̃²: effective N, how few observations hold 50% / 90% of the weight, weight by any group or FE term, unit × time grid, who identifies the coefficient (nominal vs implicit means, switchers vs non-switchers), negative weights for a binary treatment, and a drop-and-refit test of how many observations really contribute. |
| **Compare specs** | Several FE / control sets side by side on a common sample: share left, effective N, coefficient and CI, distribution of x̃. |
| **Export** | CSV of residuals and weights (one row per observation), and fixest code that reproduces every number. |

## Run it

The package is installed in `~/R/library`. On the VM:

```sh
Rscript -e 'fevar::run_app()'          # listens on 127.0.0.1:8765 only
```

Then open it from your laptop through a port forward:

```sh
ssh -L 8765:127.0.0.1:8765 <you>@<vm>   # then browse http://localhost:8765
```

(or in VS Code Remote: *Ports → Forward a Port → 8765*). The app never listens on
other interfaces.

**Which files you see.** *Data → File on the VM* browses and reads files on the VM
(starts in your home folder; `run_app(start_dir = "/some/folder")` changes that; you can
also paste a folder or file path and click Go). *Upload from this computer* uses the
browser's file picker, so it shows the files of the machine your browser runs on
(e.g. your Mac) and sends the file to the VM (up to 2 GB). Blocked paths (below) are
refused and hidden from the browser.

**Blocked paths.** Folders fevar must never list, read or write, such as a share with
confidential data. The package names none; each machine sets its own, in any of:

* the file `blocked_paths` in `tools::R_user_dir("fevar", "config")` (on Linux
  `~/.config/R/fevar/blocked_paths`): one path per line, `#` for comments;
* the option `fevar.blocked_paths` (a character vector), e.g. in `~/.Rprofile`;
* the environment variable `FEVAR_BLOCKED_PATHS`, paths separated by `:`.

The three are combined: any of them can add a path, none can remove one. Paths must be
absolute or start with `~`. A blocked folder and everything inside it are refused by the
file browser, `read_data()` and `latex_drops(file = )`, and checked as text before any file
is touched. A config file that cannot be read, or holds a relative path, stops with an
error instead of blocking nothing. `blocked_paths()` shows the list in force, and
`run_app()` prints it at startup.

After editing the code: `R CMD INSTALL -l ~/R/library ~/projects/fe-variation-viewer`,
or develop with `pkgload::load_all("~/projects/fe-variation-viewer"); run_app()`.

Formats: csv/tsv/txt, Stata .dta, SPSS .sav/.por, SAS .sas7bdat, Excel, parquet/feather, rds.
Labelled Stata/SPSS values become plain numbers (so a labelled 0/1 treatment stays
usable); variable labels are shown next to the names. Dates and other numbers with a
class (zoo `yearmon`, `difftime`) become plain numbers (a `yearmon` is year + (month − 1)/12):
fixest would otherwise convert them to text on every fit, which takes tens of seconds
on a million rows. In csv and Excel files, text columns that hold only numbers become
numeric; `.` (Stata's missing in an exported csv), `NA`, `N/A` and empty cells are missing.
Semicolon-separated files with decimal commas are read by `fread` as usual.

**Which columns you can pick.** *Variables of interest (x)*, outcome and weights list
the numeric columns only; the note under x says how many of the file's columns that is.
Text and factor columns can be fixed effects, controls (as dummies) or groups. The lists
show a few rows at a time: scroll, or type part of a name to search.

**Stale results.** The tabs show the results of the last **Run**. If you change the
sidebar, the Overview says so; if you load other data, the tabs are cleared until you
run again.

## Fixed effects syntax

Anything fixest accepts, typed into the *Fixed effects* box:
`hh`, `year`, `village^year` (interacted), `hh[year]` (household-specific slope),
or several separated by `+`. Controls accept fixest terms too (e.g. `i(year)`).

## Interactions

Variables of interest and controls can be interactions, not only variables in levels.

* Type `a:b` (or `a:b:c`) in **Variables of interest** or **Controls**, or use the
  **Interactions** builder in the sidebar: pick 2–3 variables, choose *variable of
  interest*, *control* or *fixed effect* (`a^b`), and optionally add the main effects
  as controls.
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
* **Step-by-step decomposition**: share left as FE terms are added in the chosen order.
  The order changes the steps but not the end point. The **Shapley split** averages over
  all orders (up to 6 blocks, 2^k fits).

## Use with a model from your script

`library(fevar)` works in any R session on the VM (`~/R/library` is on the library
path through `R_LIBS_USER` in `~/.Renviron`). After reinstalling the package, restart R
(in Positron, the restart button at the top of the Console): a session where fevar is
already loaded keeps the old version.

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
  `csw0()`/`sw()` list (`fevar(m[[2]])`). Not supported: IV, `fenegbin()`, `feols()` with an
  offset, and a whole multiple estimation (pass one model).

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
from the data and the model are escaped. The file is overwritten if it exists. Paths in a
blocked folder are refused.

## Use from R with a dataset

```r
library(fevar)
d <- demo_data("sim_concentrated")
s <- fe_spec(x = "fert", y = "yield", controls = "rain", fe = c("hh", "year"), unit = "hh", time = "year")
f <- fe_fit(d, s)
variance_table(f); weight_summary(f, "fert"); switcher_table(f, "fert")
balance_table(f, "fert", c("hh_size", "region"), term = "hh")
plot_fwl(f, "fert"); plot_lorenz(f, "fert"); plot_heatmap(f, "fert")
compare_specs(d, list(year = fe_spec(x = "fert", y = "yield", fe = "year"), twfe = s))
cat(r_code(s, "d"))
```

## Tests

```sh
Rscript -e 'pkgload::load_all("~/projects/fe-variation-viewer"); testthat::test_dir("~/projects/fe-variation-viewer/tests/testthat")'
```

The tests check:
* the FWL identity for one-way, two-way, interacted, slope and weighted FE;
* residuals against `lm()` with explicit dummies, which is independent of fixest;
* the share left against manual demeaning;
* that singletons are removed iteratively;
* that absorbed variables are flagged;
* concentration and switchers on a simulated panel;
* negative weights under staggered adoption;
* common-sample comparison, file reading, and that blocked paths are refused as text, from
  every source, and that a bad config fails closed;
* that the generated code reproduces the numbers;
* that `fevar(m)` returns the model's coefficient and SE (feols, fepois with offset and weights, feglm logit, a model from a `csw0()` list; with `i()`, `log(y)`, weights,
  `subset`, `a:b`, varying slopes, `fixef.rm = "none"`), gives the same weights as
  `fe_fit()` on the same specification, and that `influence_table()` refits equal
  `feols()` without that group or observation;
* on trade-style data (exporter × product × year), that every way of writing `group` gives the
  same groups, that what is not one grouping is refused, that missing group values are never
  refit or dropped unless asked, and the wording of printouts, plots and LaTeX tables;
* the whole app through `shiny::testServer`.

## Related tools (Nov 2026)

| Tool | What it does | What's missing |
|---|---|---|
| [fwlplot](https://cran.r-project.org/package=fwlplot) | Residualized scatter with fixest | Code only, one plot |
| [ididvar](https://vincentbagilet.github.io/ididvar/) | Identifying-variation weights, effective sample, drop-and-refit | Code only, v0.0.2 |
| [regweight](https://github.com/ddimmery/regweight) | Aronow–Samii implicit weights | Code only, not FE-specific |
| [panelView](https://cran.r-project.org/package=panelView) | Treatment / missingness plots of panels | Raw data, not residualized |
| [panelcert](https://github.com/profsms/panelcert) | Leverage concentration, exact tests | Text reports only |
| [ExPanD](https://cran.r-project.org/package=ExPanDaR) | Shiny panel explorer with FE regressions | No residualized variation |

References: Aronow & Samii (2016, AJPS); Mummolo & Peterson (2018, PSRM); Miller,
Shenhav & Grosz (2023, JHR); Jakiela (2021, arXiv 2103.13229); Breuer & deHaan (2024,
JAR); Halkiewicz (2026, arXiv 2608.04839).
