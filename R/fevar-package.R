#' fevar: the variation left after fixed effects
#'
#' See what variation is left to identify a coefficient once you add fixed effects,
#' who carries it, and whether the estimate survives without its most influential
#' groups. Start with [fevar()] on a fixest model, or with [fe_fit()] on a dataset
#' and a [fe_spec()].
#'
#' | Question | Functions |
#' |---|---|
#' | How much variation survives the fixed effects? | [variance_table()], [sequential_decomp()], [shapley_decomp()], [plot_raw_vs_resid()] |
#' | Which observations identify the coefficient? | [id_weights()], [weight_summary()], [plot_lorenz()], [plot_fwl()], [plot_heatmap()] |
#' | Which groups, and whom does the estimate speak for? | [weight_by_group()], [switcher_table()], [balance_table()], [negative_weight_share()] |
#' | Does it survive dropping the most influential groups? | [influence_table()], [drop_influential()], [plot_drops()], [latex_drops()], [amip()], [plot_amip()], [contrib_threshold()] |
#' | How does it change across specifications? | [compare_specs()], [plot_compare()] |
#' | Reproduce or export | [r_code()], [export_table()] |
#'
#' Every function that takes a fit also accepts a fixest model directly, and runs
#' [fevar()] on it first.
#'
#' @examples
#' library(fixest)
#' m <- feols(y ~ x1 | id + period, base_did, cluster = ~id)
#' f <- fevar(m)
#' weight_summary(f)
#' dr <- drop_influential(f, group = "id", k = 2, candidates = 3)
#' plot_drops(dr)
#' @aliases fevar-package
"_PACKAGE"
