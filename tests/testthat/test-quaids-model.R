test_that("AIDS share system drops one equation and returns formulas", {
  w <- paste0("w", 1:3)
  p <- paste0("p", 1:3)
  m <- quaids_build_model(w = w, p = p, total_exp = "expfd", qua = FALSE, ray = FALSE)

  expect_length(m, 2L)                       # k - 1 share equations
  expect_true(all(vapply(m, inherits, logical(1), "formula")))
  expect_equal(vapply(m, function(f) as.character(f[[2]]), character(1)),
               c("w1", "w2"))
})

test_that("QUAIDS quadratic term appears in share equations", {
  w <- paste0("w", 1:3); p <- paste0("p", 1:3)
  aids  <- quaids_build_model(w, p, "expfd", qua = FALSE)
  quaids <- quaids_build_model(w, p, "expfd", qua = TRUE)

  expect_false(any(grepl("lambda_", deparse(aids[[1]]))))
  expect_true(any(grepl("lambda_", deparse(quaids[[1]]))))
})

test_that("post-estimation equation counts are correct", {
  w <- paste0("w", 1:3); p <- paste0("p", 1:3)

  mu <- quaids_build_model(w, p, "expfd", qua = TRUE, post_est = "mu")
  ue <- quaids_build_model(w, p, "expfd", qua = TRUE, post_est = "ue")

  expect_length(mu, 3L)                       # k expenditure elasticities
  expect_length(ue, 9L)                       # k x k price elasticities
  expect_true(all(grepl("^mu_",  vapply(mu, function(f) as.character(f[[2]]), ""))))
  expect_true(all(grepl("^ue_",  vapply(ue, function(f) as.character(f[[2]]), ""))))
})

test_that("Ray scaling requires demographic variables", {
  w <- paste0("w", 1:3); p <- paste0("p", 1:3)
  expect_error(quaids_build_model(w, p, "expfd", ray = TRUE),
               "no demographic variables")
})

test_that(".quaids_params imposes adding-up on the last good", {
  pars <- .quaids_params(3, qua = TRUE)
  expect_match(pars$alpha[3], "^\\(1-")
  expect_match(pars$beta[3],  "^\\(-")
  expect_match(pars$lambda[3], "^\\(-")
  expect_true(isSymmetric(matrix(pars$gamma == t(pars$gamma), 3, 3)))
})

test_that("gamma_order controls the price-coefficient labels", {
  ji <- .quaids_params(3, gamma_order = "ji")$gamma
  ij <- .quaids_params(3, gamma_order = "ij")$gamma
  # default "ji" uses gamma_{max}_{min}; "ij" (Stata quaidstools) uses gamma_{min}_{max}
  expect_true(any(grepl("gamma_2_1", ji)))
  expect_false(any(grepl("gamma_1_2", ji)))
  expect_true(any(grepl("gamma_1_2", ij)))
  expect_false(any(grepl("gamma_2_1", ij)))
})
