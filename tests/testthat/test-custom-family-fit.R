test_that("a because_family() family builds a complete JAGS model", {
    student_t <- suppressMessages(because_family(
        name = "student_t_test",
        jags_likelihood = "{response}[{i}] ~ dt({mu}[{i}], {tau}, df_{response})",
        extra_priors = c("df_{response} ~ dunif(2, 100)")
    ))
    m <- because_model(list(Y ~ X), family = list(Y = student_t()), quiet = TRUE)
    code <- paste(m$model, collapse = "\n")
    expect_match(code, "Y[i] ~ dt(mu_Y[i], tau_res_Y, df_Y)", fixed = TRUE)
    expect_match(code, "log_lik_Y[i] <- logdensity.t(Y[i], mu_Y[i], tau_res_Y, df_Y)", fixed = TRUE)
    expect_match(code, "sigma_Y_res ~ dunif(0, 100)", fixed = TRUE)
    expect_match(code, "df_Y ~ dunif(2, 100)", fixed = TRUE)
    # Identity link: Gaussian coefficient priors
    expect_match(code, "beta_Y_X ~ dnorm(0, 0.01)", fixed = TRUE)
})

test_that("a log-link custom family applies the inverse link", {
    pos <- suppressMessages(because_family(
        name = "pos_gaussian_test",
        jags_likelihood = "{response}[{i}] ~ dnorm({mu}[{i}], {tau}) T(0, )",
        link = "log"
    ))
    m <- because_model(list(Y ~ X), family = list(Y = pos()), quiet = TRUE)
    code <- paste(m$model, collapse = "\n")
    expect_match(code, "Y[i] ~ dnorm(exp(mu_Y[i]), tau_res_Y) T(0, )", fixed = TRUE)
    # No pointwise log-likelihood for a truncated density
    expect_false(grepl("log_lik_Y", code))
    expect_match(code, "beta_Y_X ~ dnorm(0, 1)", fixed = TRUE)
})

test_that("a custom family fits and reports its extra parameters", {
    skip_on_cran()
    skip_if_not_installed("rjags")
    student_t <- suppressMessages(because_family(
        name = "student_t_fit",
        jags_likelihood = "{response}[{i}] ~ dt({mu}[{i}], {tau}, df_{response})",
        extra_priors = c("df_{response} ~ dunif(2, 100)")
    ))
    set.seed(42)
    d <- data.frame(X = rnorm(80))
    d$Y <- 1.5 * d$X + rt(80, df = 3)
    fit <- because(list(Y ~ X), data = d, family = list(Y = student_t()),
                   n.iter = 1000, n.chains = 2, quiet = TRUE)
    s <- fit$summary$statistics
    expect_true("df_Y" %in% rownames(s))
    expect_equal(unname(s["beta_Y_X", "Mean"]), 1.5, tolerance = 0.2)
})

test_that("'bernoulli' and 'normal' are accepted as family names", {
    m <- because_model(list(P ~ X, Y ~ X), family = list(P = "bernoulli", Y = "normal"), quiet = TRUE)
    code <- paste(m$model, collapse = "\n")
    expect_match(code, "P[i] ~ dbern(p_P[i])", fixed = TRUE)
    expect_match(code, "sigma_Y_res ~ dunif(0, 100)", fixed = TRUE)
})
