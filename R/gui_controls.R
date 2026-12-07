
# Shared physical dimensions for all Studio plot panels.
.aq_size_ui <- function(ns=identity) {
  shiny::wellPanel(
    shiny::strong("Figure size"),
    shiny::fluidRow(
      shiny::column(6,shiny::numericInput(ns("fig_width"),"Width",9,min=.1,step=.1)),
      shiny::column(6,shiny::numericInput(ns("fig_height"),"Height",6,min=.1,step=.1))),
    shiny::fluidRow(
      shiny::column(6,shiny::selectInput(ns("fig_units"),"Units",c("inch","cm","mm"))),
      shiny::column(6,shiny::numericInput(ns("fig_dpi"),"DPI (PNG)",300,min=72,max=1200,step=50))),
    shiny::helpText("Preview preserves aspect ratio. Export uses physical dimensions."), .aq_editor_ui(ns))
}
.aq_size <- function(input, prefix="") {
  get <- function(k) input[[paste0(prefix,k)]]
  w <- get("fig_width"); h <- get("fig_height"); u <- get("fig_units"); dpi <- get("fig_dpi")
  shiny::req(w,h,u,dpi)
  factor <- switch(u,inch=1,cm=1/2.54,mm=1/25.4)
  w <- w*factor; h <- h*factor
  shiny::validate(shiny::need(all(is.finite(c(w,h,dpi))) && w>=.1 && h>=.1 &&
    w<=60 && h<=60 && dpi>=72 && dpi<=1200,"Use dimensions of 0.1–60 inches and DPI 72–1200."))
  list(width=w,height=h,dpi=dpi)
}
.aq_preview_size <- function(input,prefix="",axis="width") {
  d <- .aq_size(input,prefix)
  scale <- min(96,1000/d$width,1000/d$height)
  max(1L,as.integer(round(d[[axis]]*scale)))
}
.aq_save_plot <- function(file,plot,device,input,prefix="") {
  d <- .aq_size(input,prefix)
  if(device %in% c("png","tiff") && d$width*d$height*d$dpi^2>5e7)
    stop("PNG exceeds 50 million pixels; reduce dimensions or DPI.")
  ggplot2::ggsave(file,plot=plot,device=if(device=="svg") grDevices::svg else device,width=d$width,height=d$height,
    units="in",dpi=d$dpi,limitsize=FALSE)
}
.aq_workspace_ui <- function() {
  shiny::tagList(shiny::hr(),shiny::h4("R workspace"),
    shiny::helpText("Select objects already in the R global environment. OTU tables must have taxa in rows and samples in columns."),
    shiny::actionButton("ws_refresh","Refresh objects"),
    shiny::selectInput("ws_mode","Import mode",c("Existing aq_data"="object","Separate R objects"="tables")),
    shiny::conditionalPanel("input.ws_mode == 'object'",
      shiny::selectInput("ws_data","aq_data object",choices=NULL)),
    shiny::conditionalPanel("input.ws_mode == 'tables'",
      shiny::selectInput("ws_otu","OTU / ASV counts",choices=NULL),
      shiny::selectInput("ws_tax","Taxonomy (optional)",choices=NULL),
      shiny::selectInput("ws_meta","Metadata (optional)",choices=NULL),
      shiny::selectInput("ws_env","Environment (optional)",choices=NULL),
      shiny::selectInput("ws_tree","Phylogenetic tree (optional)",choices=NULL)),
    shiny::actionButton("ws_load","Load R objects",class="btn-primary"))
}
.aq_workspace_objects <- function() {
  n <- ls(envir=.GlobalEnv,all.names=FALSE)
  n <- n[!vapply(n,bindingIsActive,logical(1),env=.GlobalEnv)]
  types <- lapply(n,function(k) tryCatch({
    x <- get(k,envir=.GlobalEnv,inherits=FALSE)
    c(data=inherits(x,"aq_data"),table=is.data.frame(x)||is.matrix(x),tree=inherits(x,"phylo"))
  },error=function(e) c(data=FALSE,table=FALSE,tree=FALSE)))
  list(data=n[vapply(types,function(x)x[["data"]],logical(1))],
    table=n[vapply(types,function(x)x[["table"]],logical(1))],
    tree=n[vapply(types,function(x)x[["tree"]],logical(1))])
}
