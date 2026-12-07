#' Launch AqueCo Studio
#' @param data Optional aq_data object.
#' @param example Load bundled example data.
#' @param module Initial analysis tab.
#' @param viewer auto, dialog, pane or browser.
#' @return Invisibly NULL when the application closes.
#' @export
aq_gui <- function(data = NULL, example = FALSE,
                   module = c("data", "comp", "alpha", "beta", "decomp", "env", "envcor", "microcor", "mantel", "rda", "vpa", "ncm", "lefse", "network", "null", "ddr"),
                   viewer = c("auto", "dialog", "pane", "browser")) {
  if (!requireNamespace("shiny", quietly = TRUE))
    stop("Install the optional GUI dependency: install.packages('shiny')")
  module <- match.arg(module)
  viewer <- match.arg(viewer)
  if (!is.null(data) && !inherits(data, "aq_data")) stop("data must be aq_data.")
  if (isTRUE(example) && !is.null(data)) stop("Choose data or example, not both.")
  app <- .aq_gui_app(data, example, module)
  ide <- requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()
  if (viewer == "auto") viewer <- if (ide) "dialog" else "browser"
  if (viewer != "browser" && !ide) viewer <- "browser"
  v <- switch(viewer, dialog = shiny::dialogViewer("AqueCo Studio", width=1450, height=900),
              pane = shiny::paneViewer(), browser = shiny::browserViewer())
  invisible(shiny::runGadget(app, viewer=v))
}

.aq_gui_example <- function() {
  read <- function(f) utils::read.csv(system.file("extdata", f, package="aqueco"),
                                      row.names=1, check.names=FALSE)
  tr <- if(requireNamespace("ape",quietly=TRUE)) tryCatch(ape::read.tree(system.file("extdata","otus.tree",package="aqueco")),error=function(e) NULL) else NULL
  aq_import(read("otutab.csv"), read("taxonomy.csv"), read("metadata.csv"), read("env.csv"),tree=tr)
}

.aq_gui_call <- function(fun, args) {
  paste0("aqueco::", fun, "(", paste(vapply(names(args), function(n) {
    paste0(n, " = ", paste(deparse(args[[n]], width.cutoff=500L), collapse=" "))
  }, character(1)), collapse=", "), ")")
}

.aq_gui_app <- function(data=NULL, example=FALSE, module="data") {
  # Local aliases avoid attaching Shiny to the user's search path.
  ui <- shiny::fluidPage(
    shiny::tags$head(shiny::tags$style(shiny::HTML("
      body {background:#f5f8f7;color:#203b39;}
      .studio-head {background:#205e57;color:white;padding:16px 22px;margin:0 0 16px;border-radius:8px;}
      .nav-tabs {border-bottom:1px solid #b9d1ca;}
      .nav-tabs > li > a {color:#205e57;padding:10px 12px;font-weight:500;}
      .nav-tabs > li.active > a, .nav-tabs > li.active > a:hover, .nav-tabs > li.active > a:focus {background:#205e57;color:white;border-color:#205e57;}
      .nav-tabs > li > a:hover {background:#e5efeb;}
      .tab-content {padding-top:14px;}
            .well {background:white;border:1px solid #dce6e2;}
      .btn-primary {background:#205e57;border-color:#205e57;}
      pre {white-space:pre-wrap;overflow-wrap:anywhere;}
    "))),
    shiny::div(class="studio-head", shiny::h2("AqueCo Studio"), shiny::p("Microbial ecology workbench | 0.2.0"), shiny::actionButton("done","Close"), shiny::downloadButton("project_save","Save project")),
    shiny::fileInput("project_open","Open trusted project",accept=".aqproject"),
    shiny::tags$script(shiny::HTML("\nShiny.addCustomMessageHandler(\"aq_restore\", function(values) {\n Object.keys(values).forEach(function(id) {\n   var el=document.getElementById(id);\n   if(!el) return;\n   var binding=$(el).data(\"shiny-input-binding\");\n   if(binding && binding.setValue) {\n     binding.setValue(el,values[id]);\n     $(el).trigger(\"change\");\n   }\n });\n});\n")),
    shiny::tabsetPanel(id="module", selected=module, type="tabs",
      shiny::tabPanel("Data", value="data",
        shiny::sidebarLayout(shiny::sidebarPanel(
          shiny::actionButton("example","Load bundled example",class="btn-primary"),
          shiny::hr(), shiny::p("CSV: first column contains unique IDs. OTU rows = taxa, columns = samples."),
          shiny::fileInput("otu","OTU / ASV counts",accept=".csv"),
          shiny::fileInput("tax","Taxonomy (optional)",accept=".csv"),
          shiny::fileInput("meta","Metadata (optional)",accept=".csv"),
          shiny::fileInput("env","Environment (optional)",accept=".csv"),
          shiny::fileInput("tree","Phylogenetic tree (optional Newick)",accept=c(".tree",".nwk",".newick",".tre",".txt")),
          shiny::actionButton("load","Import CSV",class="btn-primary"), .aq_workspace_ui()
        ),shiny::mainPanel(shiny::verbatimTextOutput("status"),shiny::tableOutput("diagnostics"),
                       shiny::h4("Metadata preview"),shiny::tableOutput("preview")))),
      shiny::tabPanel("Composition",value="comp",
        shiny::sidebarLayout(shiny::sidebarPanel(
          shiny::selectInput("rank","Taxonomic rank",choices=NULL),
          shiny::selectInput("ctype","Plot type",c("bar","heatmap","bubble")),
          shiny::selectInput("csummary","Summary",c("sample","mean")),
          shiny::selectInput("cgroup","Group",choices=NULL),
          shiny::selectInput("abundance","Abundance",c("relative","count")),
          shiny::numericInput("top","Top taxa",10,min=1,max=200,step=1),
          shiny::checkboxInput("other","Combine remaining taxa (bar only)",TRUE),
          shiny::selectInput("cpal","Palette",aq_pal_list()),
          shiny::selectInput("ctheme","Theme",c("publication","classic","minimal","nature","bw")),
          shiny::actionButton("crun","Run analysis",class="btn-primary")
        ),shiny::mainPanel(.aq_size_ui(function(k) paste0("c",k)), shiny::div(style="overflow:auto",shiny::plotOutput("cplot",height="auto")),
                       shiny::verbatimTextOutput("ccode"),
                       shiny::downloadButton("cpng","PNG"),shiny::downloadButton("cpdf","PDF"),shiny::downloadButton("csvg","SVG"),shiny::downloadButton("ctiff","TIFF"),
                       shiny::downloadButton("ccsv","Taxon CSV"),shiny::downloadButton("crscript","R script")))),
      shiny::tabPanel("Alpha diversity",value="alpha",
        shiny::sidebarLayout(shiny::sidebarPanel(
          shiny::selectInput("agroup","Group",choices=NULL),
          shiny::selectInput("index","Index",c("Shannon","Observed","Chao1","ACE","Fisher","Simpson","InvSimpson","GiniSimpson","Pielou","Heip","Evar","Coverage","BergerParker")),
          shiny::selectInput("test","Overall test",c("kruskal","wilcox","anova","none")),
          shiny::selectInput("apal","Palette",aq_pal_list()),
          shiny::selectInput("atheme","Theme",c("publication","classic","minimal","nature","bw")),
          shiny::checkboxInput("fill","Fill boxes",TRUE),
          shiny::checkboxInput("point","Show sample points",TRUE),
          shiny::checkboxInput("showp","Show overall p-value",TRUE),
          shiny::sliderInput("psize","Point size",1,6,1.8,step=.2),
          shiny::actionButton("arun","Calculate indices",class="btn-primary")
        ),shiny::mainPanel(.aq_size_ui(function(k) paste0("a",k)), shiny::div(style="overflow:auto",shiny::plotOutput("aplot",height="auto")),shiny::h4("Overall test"),
                       shiny::tableOutput("astats"),shiny::verbatimTextOutput("acode"),
                       shiny::downloadButton("apng","PNG"),shiny::downloadButton("apdf","PDF"),shiny::downloadButton("asvg","SVG"),shiny::downloadButton("atiff","TIFF"),
                       shiny::downloadButton("acsv","Index CSV"),shiny::downloadButton("arscript","R script")))),
      .aq_studio2_ui("beta","Beta diversity"),
      .aq_studio2_ui("decomp","Beta decomposition"),
      .aq_studio2_ui("env","Environment"),
      .aq_studio2_ui("envcor","Env correlation"),
      .aq_studio2_ui("microcor","Microbe–environment"),
      .aq_studio3_ui("mantel","Mantel"),
      .aq_studio3_ui("rda","RDA / CCA"),
      .aq_studio3_ui("vpa","VPA"),
      .aq_studio3_ui("ncm","NCM"),
      .aq_studio3_ui("lefse","LEfSe"),
      .aq_studio4_ui("network","Network"),
      .aq_studio4_ui("null","Null model"),
      .aq_studio4_ui("ddr","Distance decay")
    )
  )
  server <- function(input, output, session) {
    dat <- shiny::reactiveVal(if (example) .aq_gui_example() else data)
    source_code <- shiny::reactiveVal(if (example) 'dat <- aqueco:::.aq_gui_example()' else '# dat is your existing aq_data object')
    msg <- shiny::reactiveVal("Load example data or import CSV files.")
    registry <- new.env(parent=emptyenv())
    comp <- shiny::reactiveVal(NULL)
    alpha <- shiny::reactiveVal(NULL)
    registry$comp <- comp; registry$alpha <- alpha
    replace_data <- function(x, code) {
      comp(NULL); alpha(NULL); dat(x); source_code(code); msg("Data loaded.")
    }
    safe <- function(expr) tryCatch(expr,error=function(e) {
      shiny::showNotification(conditionMessage(e),type="error",duration=10); NULL
    })

    shiny::observeEvent(input$ws_refresh,{
      o <- .aq_workspace_objects()
      shiny::updateSelectInput(session,"ws_data",choices=o$data)
      shiny::updateSelectInput(session,"ws_otu",choices=o$table)
      for(k in c("ws_tax","ws_meta","ws_env"))
        shiny::updateSelectInput(session,k,choices=c("None"="",o$table),selected="")
      shiny::updateSelectInput(session,"ws_tree",choices=c("None"="",o$tree),selected="")
    },ignoreNULL=FALSE)
    shiny::observeEvent(input$ws_load,safe({
      fetch <- function(n,required=FALSE) {
        if(!length(n)||!nzchar(n)) {
          if(required) stop("Select a required R object.")
          return(NULL)
        }
        if(!exists(n,envir=.GlobalEnv,inherits=FALSE)||bindingIsActive(n,.GlobalEnv))
          stop("Object unavailable. Refresh workspace objects.")
        get(n,envir=.GlobalEnv,inherits=FALSE)
      }
      expr <- function(n) if(!length(n)||!nzchar(n)) "NULL" else
        paste0("get(",deparse(n),", envir = .GlobalEnv, inherits = FALSE)")
      if(input$ws_mode=="object") {
        x <- fetch(input$ws_data,TRUE)
        if(!inherits(x,"aq_data")) stop("Select an aq_data object.")
        code <- paste0("dat <- ",expr(input$ws_data))
      } else {
        n <- list(otu=input$ws_otu,taxonomy=input$ws_tax,metadata=input$ws_meta,env=input$ws_env,tree=input$ws_tree)
        x <- aq_import(fetch(n$otu,TRUE),fetch(n$taxonomy),fetch(n$metadata),fetch(n$env),tree=fetch(n$tree))
        code <- paste0("dat <- aqueco::aq_import(",paste(paste0(names(n)," = ",vapply(n,expr,character(1))),collapse=", "),")")
      }
      replace_data(x,paste("# Requires the original objects in the R global environment.",code,sep="\n"))
    }))
    shiny::observeEvent(input$done,shiny::stopApp())
    shiny::observeEvent(input$example,safe(replace_data(.aq_gui_example(),'dat <- aqueco:::.aq_gui_example()')))
    shiny::observeEvent(input$load,safe({
      shiny::req(input$otu)
      read <- function(f) if (is.null(f)) NULL else utils::read.csv(f$datapath,row.names=1,check.names=FALSE)
      tr <- if(is.null(input$tree)) NULL else {
        if(!requireNamespace("ape",quietly=TRUE)) stop("Install ape to read Newick trees.")
        ape::read.tree(input$tree$datapath)
      }
      x <- aq_import(read(input$otu),read(input$tax),read(input$meta),read(input$env),tree=tr)
      files <- list(otu=input$otu,taxonomy=input$tax,metadata=input$meta,env=input$env)
      args <- vapply(files,function(f) if(is.null(f)) "NULL" else
        paste0("read.csv(",deparse(f$name),", row.names=1, check.names=FALSE)"),character(1))
      if(!is.null(input$tree)) args <- c(args,tree=paste0("ape::read.tree(",deparse(input$tree$name),")"))
      replace_data(x,paste0("# Set working directory to the original CSV files.\ndat <- aqueco::aq_import(",paste(paste0(names(args)," = ",args),collapse=", "),")"))
    }))
    shiny::observe({
      x <- dat()
      groups <- if(is.null(x)) character() else names(x$metadata)
      ranks <- if(is.null(x) || is.null(x$taxonomy)) character() else
        Filter(function(r) !is.null(tryCatch(.aq_find_rank(x$taxonomy,r),error=function(e) NULL)),names(.aq_rank_alias))
      selected <- if("Group" %in% groups) "Group" else head(groups,1)
      shiny::updateSelectInput(session,"agroup",choices=groups,selected=selected)
      shiny::updateSelectInput(session,"cgroup",choices=c("None"="",groups),selected=if(length(selected)) selected else "")
      shiny::updateSelectInput(session,"rank",choices=ranks,selected=if("Phylum" %in% ranks) "Phylum" else head(ranks,1))
    })
    output$status <- shiny::renderPrint({cat(msg(),"\n"); if(!is.null(dat())) print(dat())})
    output$diagnostics <- shiny::renderTable({shiny::req(dat()); aq_check(dat())})
    output$preview <- shiny::renderTable({shiny::req(dat()); utils::head(dat()$metadata,18)},rownames=TRUE)
    shiny::observeEvent(input$crun,safe({
      comp(NULL)
      shiny::req(dat(),input$rank)
      tx <- aq_taxa(dat(),level=input$rank)
      group <- if(nzchar(input$cgroup)) input$cgroup else NULL
      args <- list(type=input$ctype,summary=input$csummary,group=group,
                   abundance=input$abundance,top=as.integer(input$top),
                   other=isTRUE(input$other) && input$ctype=="bar",
                   palette=input$cpal,theme=input$ctheme)
      p <- do.call(aq_comp,c(list(data=tx),args))
      comp(list(plot=p,tx=tx,abundance=input$abundance,code=paste(source_code(),
        paste0("tx <- ",.aq_gui_call("aq_taxa",list(data=quote(dat),level=input$rank))),
        paste0("p <- ",.aq_gui_call("aq_comp",c(list(data=quote(tx)),args))),"print(p)",sep="\n")))
    }))
    shiny::observeEvent(input$arun,safe({
      alpha(NULL); shiny::req(dat(),input$agroup)
      alpha(aq_alpha(dat(),index="all"))
    }))
    ar <- shiny::reactive({
      a <- alpha(); shiny::req(a,input$agroup,input$index)
      shiny::validate(shiny::need(input$agroup %in% names(a$data),"Select a valid metadata group."))
      shiny::validate(shiny::need(input$test!="wilcox" || length(unique(stats::na.omit(a$data[[input$agroup]])))==2,
                        "Wilcoxon requires exactly two groups."))
      args <- list(index=input$index,group=input$agroup,palette=input$apal,
                   theme=input$atheme,fill=input$fill,point=input$point,
                   point_size=input$psize,test=input$test,show_p=input$showp)
      result <- do.call(aq_alpha_plot,c(list(data=a),args))
      list(plot=result$plot,statistics=result$statistics,data=a$data,
           code=paste(source_code(),'a <- aqueco::aq_alpha(dat, index="all")',
                      paste0("p <- ",.aq_gui_call("aq_alpha_plot",c(list(data=quote(a)),args))),
                      "print(p)",sep="\n"))
    })
    output$cplot <- shiny::renderPlot({shiny::req(comp()); print(.aq_edit_plot(comp()$plot,input,"c"))},width=function() .aq_preview_size(input,"c","width"),height=function() .aq_preview_size(input,"c","height"))
    output$aplot <- shiny::renderPlot({print(.aq_edit_plot(ar()$plot,input,"a"))},width=function() .aq_preview_size(input,"a","width"),height=function() .aq_preview_size(input,"a","height"))
    output$ccode <- shiny::renderText({shiny::req(comp()); comp()$code})
    output$acode <- shiny::renderText({ar()$code})
    output$astats <- shiny::renderTable({ar()$statistics})
    download_plot <- function(get,ext,prefix) shiny::downloadHandler(
      filename=function() paste0("AqueCo.",ext),
      content=function(file) .aq_save_plot(file,.aq_edit_plot(get()$plot,input,prefix),ext,input,prefix))
    download_code <- function(get) shiny::downloadHandler(filename=function() "AqueCo_analysis.R",
      content=function(file) writeLines(get()$code,file))
    output$cpng <- download_plot(comp,"png","c"); output$cpdf <- download_plot(comp,"pdf","c"); output$csvg <- download_plot(comp,"svg","c"); output$ctiff <- download_plot(comp,"tiff","c")
    output$apng <- download_plot(ar,"png","a"); output$apdf <- download_plot(ar,"pdf","a"); output$asvg <- download_plot(ar,"svg","a"); output$atiff <- download_plot(ar,"tiff","a")
    output$crscript <- download_code(comp); output$arscript <- download_code(ar)
    output$ccsv <- shiny::downloadHandler(filename=function() "composition.csv",
      content=function(file) {x <- comp(); shiny::req(x); utils::write.csv(if(x$abundance=="count") x$tx$count else x$tx$relative,file)})
    for (id in c("beta","decomp","env","envcor","microcor")) .aq_studio2_server(id, dat, source_code, registry)
    for (id in c("mantel","rda","vpa","ncm","lefse")) .aq_studio3_server(id, dat, source_code, registry)
    for (id in c("network","null","ddr")) .aq_studio4_server(id, dat, source_code, registry)

    output$project_save <- shiny::downloadHandler(filename=function() "AqueCo.aqproject",
      content=function(file) {
        shiny::req(dat())
        aq_project_save(list(schema=1L,version=as.character(utils::packageVersion("aqueco")),
          data=dat(),settings=.aq_project_settings(input),
          results=lapply(as.list(registry),function(f) f())),file)
      })
    shiny::observeEvent(input$project_open,safe({
      p <- aq_project_load(input$project_open$datapath)
      replace_data(p$data,"# Load the saved project: dat <- aqueco::aq_project_load('AqueCo.aqproject')$data")
      session$onFlushed(function() {
        for(k in intersect(names(p$results),ls(registry))) registry[[k]](p$results[[k]])
        session$sendCustomMessage("aq_restore",p$settings[setdiff(names(p$settings),"module")])
        if(length(p$settings$module)) shiny::updateTabsetPanel(session,"module",selected=p$settings$module)
        msg("Project restored. Verify selected controls before analysis.")
      },once=TRUE)
    }))
    output$acsv <- shiny::downloadHandler(filename=function() "alpha.csv",
      content=function(file) utils::write.csv(ar()$data,file,row.names=FALSE))
  }
  shiny::shinyApp(ui,server)
}
