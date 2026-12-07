test_that("Studio example and code generation work", {
  x <- aqueco:::.aq_gui_example()
  expect_s3_class(x, "aq_data")
  expect_true("Group" %in% names(x$metadata))
  expect_identical(aqueco:::.aq_gui_call("aq_alpha", list(data=quote(dat), index="all")),
                   'aqueco::aq_alpha(data = dat, index = "all")')
  skip_if_not_installed("shiny")
  expect_s3_class(aqueco:::.aq_gui_app(x), "shiny.appobj")
})
