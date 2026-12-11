test_that("R-backed family plugins can be reused across sequential fits", {
  skip_on_cran()

  set.seed(20260810)

  n <- 80L
  p <- 12L
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  beta <- numeric(p)
  beta[c(1L, 4L, 8L)] <- c(0.30, -0.20, 0.15)
  mu <- exp(0.10 + drop(X %*% beta))
  y <- rnbinom(n, size = 2, mu = mu)

  family <- plugin.family.nb2.r.environment()
  link <- plugin.link.log.builtin()

  control <- egmifs.control(
    null.iteration.max = 50L,
    stagewise.iteration.max = 40L,
    epsilon.start = 2e-6,
    epsilon.max = 2e-6,
    state.track.strategy = "none"
  )

  fits <- vector("list", 4L)

  for (i in seq_along(fits)) {
    # Create allocation/collection pressure between fits. The same R-backed
    # plugin pointer and its retained environment are intentionally reused.
    pressure <- matrix(rnorm(2e5), ncol = 20L)
    rm(pressure)
    invisible(gc(verbose = FALSE))

    fits[[i]] <- egmifs(
      X = X,
      y = y,
      family = family,
      link = link,
      criteria = list(),
      enet.alpha = 0.75,
      control = control
    )

    expect_s3_class(fits[[i]], "egmifs")
    expect_true(is.finite(fits[[i]]$terminal_state$negloglik))
  }

  reference <- coef(fits[[1L]], state = "terminal")

  for (i in 2L:length(fits)) {
    expect_equal(
      coef(fits[[i]], state = "terminal"),
      reference,
      tolerance = 1e-10
    )
  }
})
