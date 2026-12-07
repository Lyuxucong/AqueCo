test_that("stage four tabs construct", {
  skip_if_not_installed("shiny")
  for(id in c("network","null","ddr")) expect_s3_class(aqueco:::.aq_studio4_ui(id,id),"shiny.tag")
})
