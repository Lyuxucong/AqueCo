
.aq_editor_ui <- function(ns=identity) {
  shiny::tags$details(
    shiny::tags$summary("Advanced figure editor"),
    shiny::textInput(ns("ed_title"),"Title (blank = original)",""),
    shiny::textInput(ns("ed_x"),"X axis title",""),
    shiny::textInput(ns("ed_y"),"Y axis title",""),
    shiny::checkboxInput(ns("ed_theme"),"Apply typography and background settings",FALSE),
    shiny::selectInput(ns("ed_font"),"Font family",c("sans","serif","mono")),
    shiny::numericInput(ns("ed_size"),"Font size",12,min=5,max=40),
    shiny::checkboxInput(ns("ed_bold"),"Bold titles",TRUE),
    shiny::numericInput(ns("ed_angle"),"X label angle",0,min=0,max=90),
    shiny::selectInput(ns("ed_legend"),"Legend",c("original","right","left","top","bottom","none")),
    shiny::checkboxInput(ns("ed_grid"),"Show grid",FALSE),
    shiny::textInput(ns("ed_bg"),"Background color","#FFFFFF"),
    shiny::textInput(ns("ed_colors"),"Named discrete colors (e.g. KO=#4477AA, OE=#CC6677)",""),
    shiny::helpText("Changes update ggplot figures automatically; clear titles to restore original labels. VPA retains its own palette and opacity. Named colors apply only to existing discrete color/fill scales."))
}
.aq_edit_plot <- function(p,input,prefix="") {
  get <- function(k) input[[paste0(prefix,"ed_",k)]]
  if(!inherits(p,"ggplot")) return(p)
  shiny::req(get("font"),get("size"),get("angle"),get("bg"),get("legend"),cancelOutput=TRUE)
  bg <- get("bg")
  tryCatch(grDevices::col2rgb(bg),error=function(e) stop("Invalid background color."))
  if(isTRUE(get("theme")) || get("font")!="sans" || get("size")!=12 || !isTRUE(get("bold")) || get("angle")!=0 || isTRUE(get("grid")) || get("bg")!="#FFFFFF") p <- p + ggplot2::theme(text=ggplot2::element_text(family=get("font"),size=get("size")),
    plot.title=ggplot2::element_text(face=if(isTRUE(get("bold"))) "bold" else "plain"),
    axis.text.x=ggplot2::element_text(angle=get("angle"),hjust=if(get("angle")>0) 1 else .5),
    plot.background=ggplot2::element_rect(fill=bg,color=NA),
    panel.background=ggplot2::element_rect(fill=bg,color=NA),
    panel.grid=if(isTRUE(get("grid"))) ggplot2::element_line(color="#DDDDDD") else ggplot2::element_blank())
  for(k in c("title","x","y")) if(isTRUE(nzchar(get(k))) && length(get(k))==1L) p <- p + do.call(ggplot2::labs,stats::setNames(list(get(k)),k))
  if(get("legend")!="original") p <- p + ggplot2::theme(legend.position=get("legend"))
  if(nzchar(trimws(get("colors")))) {
    pairs <- strsplit(strsplit(get("colors"),",",fixed=TRUE)[[1]],"=",fixed=TRUE)
    if(any(lengths(pairs)!=2)) stop("Use label=color pairs.")
    cols <- stats::setNames(trimws(vapply(pairs,`[[`,character(1),2)),trimws(vapply(pairs,`[[`,character(1),1)))
    grDevices::col2rgb(cols)
    for(a in c("colour","fill")) {
      sc <- p$scales$get_scales(a)
      if(!is.null(sc) && sc$is_discrete()) {
        old <- ggplot2::ggplot_build(p)$plot$scales$get_scales(a)
        lev <- old$get_limits()
        vals <- stats::setNames(old$map(lev),lev)
        vals[names(cols)[names(cols)%in%lev]] <- cols[names(cols)%in%lev]
        p <- p + if(a=="colour") ggplot2::scale_colour_manual(values=vals) else ggplot2::scale_fill_manual(values=vals)
      }
    }
  }
  p
}
