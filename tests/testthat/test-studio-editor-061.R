testthat::test_that("Studio titles update without an enable switch", {
  testthat::skip_if_not_installed("shiny")
  p <- ggplot2::ggplot(data.frame(x=1:3,y=1:3),ggplot2::aes(x,y)) +
    ggplot2::geom_point() + ggplot2::labs(title="Original",x="Original X",y="Original Y")
  i <- list(ed_font="sans",ed_size=12,ed_angle=0,ed_bg="#FFFFFF",
    ed_legend="original",ed_bold=TRUE,ed_grid=FALSE,ed_colors="",
    ed_title="New title",ed_x="1234456",ed_y="452654")
  q <- .aq_edit_plot(p,i)
  testthat::expect_equal(q$labels$x,"1234456")
  testthat::expect_equal(q$labels$y,"452654")
  testthat::expect_equal(q$labels$title,"New title")
  i$ed_x <- ""
  testthat::expect_equal(.aq_edit_plot(p,i)$labels$x,"Original X")
  testthat::expect_equal(p$labels$x,"Original X")
  testthat::expect_equal(.aq_edit_plot(p,stats::setNames(i,paste0("a",names(i))),"a")$labels$y,"452654")
})
