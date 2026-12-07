
# Local project files are RDS snapshots. Open only files you trust.
aq_project_save <- function(project,file) {
  if(!is.list(project)||!identical(project$schema,1L)||!inherits(project$data,"aq_data"))
    stop("Invalid AqueCo project.")
  saveRDS(project,file)
  invisible(file)
}
aq_project_load <- function(file) {
  p <- readRDS(file)
  if(!is.list(p)||!identical(p$schema,1L)||!inherits(p$data,"aq_data")||
     !is.list(p$settings)||!is.list(p$results)) stop("Unsupported AqueCo project.")
  p
}
.aq_project_settings <- function(input) {
  x <- shiny::reactiveValuesToList(input)
  x[vapply(x,function(v) (is.character(v)||is.numeric(v)||is.logical(v)) &&
    !inherits(v,"shinyActionButtonValue"),logical(1))]
}
