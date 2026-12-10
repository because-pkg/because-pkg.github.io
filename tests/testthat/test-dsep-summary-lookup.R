# summary() of a d-sep fit must report the coefficient of the tested variable
# only, matched by exact name (review finding 7).

make_dsep_fit <- function(test_eq, map, draws, categorical_vars = NULL) {
  set.seed(1)
  chains <- lapply(1:2, function(k) {
    m <- sapply(draws, function(mu) rnorm(200, mu, 0.1))
    colnames(m) <- names(draws)
    coda::mcmc(m)
  })
  obj <- list(
    dsep = TRUE,
    dsep_tests = list(test_eq),
    dsep_results = list(list(samples = coda::mcmc.list(chains), param_map = map)),
    parameter_map = map,
    categorical_vars = categorical_vars
  )
  class(obj) <- "because"
  obj
}

test_that("a test on Temp does not report the conditioning variable Temp_max", {
  eq <- Y ~ Temp + Temp_max
  attr(eq, "test_var") <- "Temp"
  map <- data.frame(
    response = "Y", predictor = c("Temp", "Temp_max"),
    parameter = c("beta_Y_Temp", "beta_Y_Temp_max"), stringsAsFactors = FALSE
  )
  fit <- make_dsep_fit(eq, map, c(beta_Y_Temp = 0, beta_Y_Temp_max = 3))
  res <- summary(fit)$results
  expect_equal(res$Parameter, "beta_Y_Temp")
  expect_equal(res$Estimate, 0, tolerance = 0.05)
})

test_that("dummy columns of a categorical test variable are all reported", {
  eq <- Y ~ Habitat + Habitat_size
  attr(eq, "test_var") <- "Habitat"
  map <- data.frame(
    response = "Y",
    predictor = c("Habitat_Forest", "Habitat_Meadow", "Habitat_size"),
    parameter = c("beta_Y_Habitat_Forest", "beta_Y_Habitat_Meadow", "beta_Y_Habitat_size"),
    stringsAsFactors = FALSE
  )
  cats <- list(Habitat = list(dummies = c("Habitat_Forest", "Habitat_Meadow")))
  fit <- make_dsep_fit(eq, map,
    c(beta_Y_Habitat_Forest = 0, beta_Y_Habitat_Meadow = 0, beta_Y_Habitat_size = 3),
    categorical_vars = cats
  )
  expect_setequal(summary(fit)$results$Parameter,
                  c("beta_Y_Habitat_Forest", "beta_Y_Habitat_Meadow"))
})

test_that("dummies are still found without categorical metadata", {
  eq <- Y ~ Habitat + Habitat_size + Rain
  attr(eq, "test_var") <- "Habitat"
  map <- data.frame(
    response = "Y",
    predictor = c("Habitat_Forest", "Habitat_size"),
    parameter = c("beta_Y_Habitat_Forest", "beta_Y_Habitat_size"),
    stringsAsFactors = FALSE
  )
  fit <- make_dsep_fit(eq, map, c(beta_Y_Habitat_Forest = 0, beta_Y_Habitat_size = 3))
  expect_equal(summary(fit)$results$Parameter, "beta_Y_Habitat_Forest")
})

test_that("parameter names are matched literally, not as regular expressions", {
  eq <- Y ~ body.mass + bodyXmass
  attr(eq, "test_var") <- "body.mass"
  map <- data.frame(
    response = "Y", predictor = c("body.mass", "bodyXmass"),
    parameter = c("beta_Y_body.mass", "beta_Y_bodyXmass"), stringsAsFactors = FALSE
  )
  fit <- make_dsep_fit(eq, map, c(beta_Y_body.mass = 0, beta_Y_bodyXmass = 3))
  expect_equal(summary(fit)$results$Parameter, "beta_Y_body.mass")
})
