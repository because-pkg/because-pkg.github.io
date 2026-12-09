mock_mediation_fit <- function(family = list(M = "gaussian", Y = "gaussian"), interaction = FALSE) {
    set.seed(1)
    n <- 200
    cols <- list(beta_M_X = rnorm(n, 0.5, 0.05), beta_Y_M = rnorm(n, 0.4, 0.05), beta_Y_X = rnorm(n, 0.2, 0.05))
    pm <- data.frame(
        response = c("M", "Y", "Y"), predictor = c("X", "M", "X"),
        parameter = c("beta_M_X", "beta_Y_M", "beta_Y_X"), type = "coefficient",
        stringsAsFactors = FALSE
    )
    if (interaction) {
        cols$beta_Y_M_x_X <- rnorm(n, 0.3, 0.05)
        pm <- rbind(pm, data.frame(response = "Y", predictor = "M_x_X", parameter = "beta_Y_M_x_X",
                                   type = "coefficient", stringsAsFactors = FALSE))
    }
    fit <- list(
        samples = coda::mcmc.list(coda::mcmc(do.call(cbind, cols))),
        parameter_map = pm,
        family = family
    )
    class(fit) <- "because"
    fit
}

test_that("because_mediation() is silent for linear Gaussian paths", {
    res <- expect_silent(because_mediation(mock_mediation_fit(), "X", "Y"))
    expect_equal(res$summary$Mean[res$summary$Type == "Total Indirect Effect"], 0.5 * 0.4, tolerance = 0.02)
})

test_that("because_mediation() warns for non-Gaussian responses on the path", {
    fit <- mock_mediation_fit(family = list(M = "gaussian", Y = "poisson"))
    expect_warning(because_mediation(fit, "X", "Y"), "Y: poisson")
})

test_that("because_mediation() warns when an interaction involves the path", {
    fit <- mock_mediation_fit(interaction = TRUE)
    expect_warning(because_mediation(fit, "X", "Y"), "M_x_X")
})
