test_that("advanced Studio tabs can be constructed", {
  skip_if_not_installed("shiny", minimum_version="1.5.0")
  for (id in c("mantel","rda","vpa","ncm","lefse")) {
    expect_s3_class(aqueco:::.aq_studio3_ui(id,id), "shiny.tag")
  }
})
