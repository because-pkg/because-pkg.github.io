make_newdata_fit <- function(with_u = FALSE) {
    set.seed(42)
    n_s <- 200
    cols <- list(
        alpha_Y = rep(1, n_s),
        beta_Y_X = rep(2, n_s),
        beta_Y_H_b = rep(10, n_s),
        beta_Y_H_c = rep(-10, n_s),
        beta_Y_X_pow2 = rep(0.5, n_s),
        beta_Y_X_x_H_b = rep(3, n_s),
        sigma_Y_res = rep(1e-6, n_s),
        sigma_Y_G = rep(1, n_s)
    )
    if (with_u) {
        cols[["u_Y_G[1]"]] <- rep(100, n_s)  # group "g1"
        cols[["u_Y_G[2]"]] <- rep(-100, n_s) # group "g2"
    }
    mat <- do.call(cbind, cols)
    samples <- coda::mcmc.list(coda::mcmc(mat))

    train <- data.frame(
        X = c(0.1, -0.3, 0.7, 1.2, -1.1, 0.4),
        H = c("a", "b", "c", "a", "b", "c"),
        G = c("g1", "g1", "g1", "g2", "g2", "g2"),
        Y = c(1, 2, 3, 4, 5, 6),
        stringsAsFactors = FALSE
    )
    train$H_b <- as.numeric(train$H == "b")
    train$H_c <- as.numeric(train$H == "c")
    train$X_pow2 <- train$X^2

    pm <- data.frame(
        response = "Y",
        predictor = c("(Intercept)", "X", "H_b", "H_c", "X_pow2", "X_x_H_b", "G"),
        parameter = c("alpha_Y", "beta_Y_X", "beta_Y_H_b", "beta_Y_H_c",
                      "beta_Y_X_pow2", "beta_Y_X_x_H_b", "sigma_Y_G"),
        type = c(rep("coefficient", 6), "structure"),
        stringsAsFactors = FALSE
    )

    fit <- list(
        samples = samples,
        family = list(Y = "gaussian"),
        parameter_map = pm,
        data = list(Y = train$Y, X = train$X, H_b = train$H_b, H_c = train$H_c,
                    group_G = c(1, 1, 1, 2, 2, 2), N_G = 2),
        original_data = train,
        categorical_vars = list(
            H = list(levels = c("a", "b", "c"), reference = "a",
                     dummies = c("H_b", "H_c"), type = "unordered"),
            G = list(levels = c("g1", "g2"), reference = "g1",
                     dummies = "G_g2", type = "unordered")
        ),
        equations = list(Y ~ X + H_b + H_c + X_pow2 + X:H_b)
    )
    class(fit) <- "because"
    fit
}

expected_mu <- function(X, H) {
    1 + 2 * X + 10 * (H == "b") - 10 * (H == "c") + 0.5 * X^2 + 3 * X * (H == "b")
}

test_that("predict() with newdata returns one row per newdata row, built from newdata", {
    fit <- make_newdata_fit()
    nd <- data.frame(X = c(-2, 0, 2), H = c("a", "b", "c"))

    p <- predict(fit, newdata = nd, re_formula = NA)
    expect_equal(nrow(p), 3)
    # Group variance (sigma_Y_G = 1) widens the draws but not the mean
    expect_equal(p$Estimate, expected_mu(nd$X, nd$H), tolerance = 0.3)

    draws <- posterior_predict(fit, newdata = nd, re_formula = NA)
    expect_equal(dim(draws), c(200, 3))
})

test_that("newdata accepts factors and does not need the response column", {
    fit <- make_newdata_fit()
    nd <- data.frame(X = 1, H = factor("b", levels = c("a", "b", "c")))
    p <- predict(fit, newdata = nd, re_formula = NA)
    expect_equal(nrow(p), 1)
    expect_equal(p$Estimate, expected_mu(1, "b"), tolerance = 0.3)
})

test_that("a predictor missing from newdata is an error, not training data", {
    fit <- make_newdata_fit()
    expect_error(predict(fit, newdata = data.frame(X = 1)), "'H'")
    expect_error(predict(fit, newdata = data.frame(H = "a")), "'X'")
})

test_that("a categorical level not seen in the fitted data is an error", {
    fit <- make_newdata_fit()
    expect_error(
        predict(fit, newdata = data.frame(X = 1, H = "z")),
        "not in the data the model was fitted to"
    )
})

test_that("monitored random effects are matched to newdata groups", {
    fit <- make_newdata_fit(with_u = TRUE)
    nd <- data.frame(X = c(0, 0), H = c("a", "a"), G = c("g2", "g1"))
    p <- predict(fit, newdata = nd)
    expect_equal(p$Estimate, c(1 - 100, 1 + 100), tolerance = 0.01)

    # An unseen group gets a new draw from the group distribution
    p_new <- predict(fit, newdata = data.frame(X = 0, H = "a", G = "g9"))
    expect_true(abs(p_new$Estimate - 1) < 0.5)
    expect_true(p_new$Est.Error > 0.5)

    # Without newdata, the fitted groups are used for the training rows
    p_train <- predict(fit)
    expect_equal(nrow(p_train), 6)
    expect_equal(
        p_train$Estimate,
        expected_mu(fit$original_data$X, fit$original_data$H) + c(100, 100, 100, -100, -100, -100),
        tolerance = 0.01
    )
})

test_that("unmonitored random intercepts widen predictions by their variance", {
    fit <- make_newdata_fit()
    nd <- data.frame(X = 0, H = "a")
    p <- predict(fit, newdata = nd)
    # sigma_res is ~0, sigma_G = 1
    expect_equal(p$Est.Error, 1, tolerance = 0.25)
})
