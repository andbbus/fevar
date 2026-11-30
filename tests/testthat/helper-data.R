base_did <- function() demo_data("base_did")

# Small unbalanced two-way panel with a control and weights.
small_panel <- function(seed = 3) {
  withr::with_seed(seed, {
    n <- 240
    d <- data.frame(a = sample(letters[1:12], n, TRUE), b = sample(LETTERS[1:6], n, TRUE),
                    t = sample(1:8, n, TRUE))
    d$w <- runif(n, 0.5, 2)
    d$z <- rnorm(n)
    d$x <- rnorm(n) + as.numeric(factor(d$a)) / 3
    d$y <- 1 + 0.7 * d$x + 0.3 * d$z + as.numeric(factor(d$b)) / 2 + rnorm(n)
    d
  })
}
