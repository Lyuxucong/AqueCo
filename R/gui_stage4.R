
.aq_studio4_ui <- function(id,title) {
  ns <- shiny::NS(id)
  sel <- function(n,l,c=NULL,...) shiny::selectInput(ns(n),l,c,...)
  num <- function(n,l,v,...) shiny::numericInput(ns(n),l,v,...)
  chk <- function(n,l,v=FALSE) shiny::checkboxInput(ns(n),l,v)
  controls <- switch(id,
    network=list(sel("method","Correlation",c("spearman","pearson")),
      num("minsample","Minimum samples per network",10,min=4,step=1),
      num("abundance","Minimum mean relative abundance",.0005,min=0,step=.0001),
      num("prev","Minimum prevalence",.3,min=0,max=1,step=.05),
      num("cor","Absolute correlation cutoff",.6,min=0,max=1,step=.05),
      num("p","Adjusted P cutoff",.05,min=.0001,max=1,step=.01),
      sel("adjust","P adjustment",c("BH","holm","bonferroni","none")),
      sel("plotgroup","Network to display"),sel("type","Plot type",c("network","Zi-Pi","topology")),
      sel("metric","Topology metric",c("Average_degree","Nodes","Edges","Density","Clustering")),
      sel("layout","Layout",c("fr","circle")),chk("isolates","Remove isolates")),
    null=list(sel("measure","Analysis",c("RCbray","betaNTI","betaNRI","Assembly")),
      num("runs","Randomizations",500,min=2,max=10000,step=1),
      num("filter","Minimum mean relative abundance",.0005,min=0,step=.0001),
      chk("weighted","Abundance weighted",TRUE),
      sel("comparison","Assembly comparison",c("within","between","all")),
      sel("type","Null metric plot",c("boxplot","heatmap")),
      chk("threshold","Show conventional thresholds",TRUE),
      shiny::helpText("Phylogenetic metrics and assembly require a matching tree. Pairwise observations are not independent.")),
    ddr=list(sel("distance","Distance",c("environmental","geographic"),multiple=TRUE,selected="environmental"),
      sel("vars","Environmental variables",multiple=TRUE),
      sel("lon","Longitude column"),sel("lat","Latitude column"),
      sel("scope","Scope",c("overall","group","both")),
      chk("standardize","Standardize environmental variables",TRUE),
      num("perm","Permutations",999,min=1,max=99999,step=1),
      chk("compare","Overlay group fits",TRUE),chk("ci","Confidence ribbons",TRUE),chk("points","Pairwise points",TRUE)))
  shiny::tabPanel(title,value=id,shiny::sidebarLayout(
    shiny::sidebarPanel(sel("group","Metadata group"),controls,
      num("seed","Random seed",123,min=0,max=2147483646,step=1),
      shiny::actionButton(ns("run"),"Run analysis",class="btn-primary"),
      shiny::helpText("Long calculations run synchronously. Wait for completion. Plot controls do not rerun the main analysis.")),
    shiny::mainPanel(shiny::verbatimTextOutput(ns("status")),
      shiny::tabsetPanel(
        shiny::tabPanel("Plot",.aq_size_ui(ns),shiny::div(style="overflow:auto",shiny::plotOutput(ns("plot"),height="auto")),
          shiny::downloadButton(ns("png"),"PNG"),shiny::downloadButton(ns("pdf"),"PDF"),shiny::downloadButton(ns("svg"),"SVG"),shiny::downloadButton(ns("tiff"),"TIFF")),
        shiny::tabPanel("Results",sel("table","Table"),shiny::tableOutput(ns("results")),
          shiny::downloadButton(ns("csv"),"Full CSV")),
        shiny::tabPanel("R code",shiny::verbatimTextOutput(ns("code")),shiny::downloadButton(ns("script"),"R script"))))))
}
.aq_studio4_server <- function(id,dat,source_code,registry=NULL) {
  shiny::moduleServer(id,function(input,output,session) {
    result <- shiny::reactiveVal(NULL)
    if(!is.null(registry)) registry[[id]] <- result
    status <- shiny::reactiveVal("Load data and click Run analysis.")
    shiny::observeEvent(dat(),{
      result(NULL); status("Data changed. Click Run analysis.")
      x <- dat(); groups <- names(x$metadata)
      shiny::updateSelectInput(session,"group",choices=c(if(id!="null") c("Pooled / none"=""),groups),
        selected=if(id=="null" && "Group" %in% groups) "Group" else if(id=="null") head(groups,1) else "")
      if(id=="ddr") {
        vars <- if(is.null(x$env)) character() else names(x$env)[vapply(x$env,is.numeric,logical(1))]
        shiny::updateSelectInput(session,"vars",choices=vars,selected=vars)
        for(k in c("lon","lat")) {
          target <- if(k=="lon") "longitude" else "latitude"
          hit <- groups[tolower(groups)==target]
          shiny::updateSelectInput(session,k,choices=groups,selected=if(length(hit)) hit[1] else head(groups,1))
        }
      }
    },ignoreNULL=FALSE)
    shiny::observeEvent(input$run,{
      result(NULL)
      tryCatch({
        x <- dat(); if(is.null(x)) stop("Load data first.")
        g <- if(length(input$group) && nzchar(input$group)) input$group else NULL
        seed <- as.integer(input$seed); set.seed(seed)
        code <- paste(source_code(),paste0("set.seed(",seed,")"),sep="\n")
        call <- function(fn,args) .aq_gui_call(fn,args)
        if(id=="network") {
          if(!requireNamespace("igraph",quietly=TRUE)) stop("Install igraph.")
          counts <- if(is.null(g)) nrow(x$otu) else table(x$metadata[[g]])
          if(any(counts<input$minsample)) stop("Insufficient samples per network. Use pooled analysis or a larger dataset; lowering the threshold does not improve reliability.")
          args <- list(group=g,method=input$method,min_abundance=input$abundance,
            min_prevalence=input$prev,cor_cutoff=input$cor,p_cutoff=input$p,p_adjust=input$adjust,min_samples=as.integer(input$minsample))
          a <- shiny::withProgress(message="Building networks",value=.3,do.call(aq_network,c(list(data=x),args)))
          nets <- if(inherits(a,"aq_network_set")) a else list(All=a)
          combine <- function(field) do.call(rbind,lapply(nets,function(n) {
            d <- as.data.frame(n[[field]]); d$Network <- rep(n$group,nrow(d)); d
          }))
          tables <- list(Topology=aq_net_topology(a),Nodes=combine("nodes"),Edges=combine("edges"),
            Node_metrics=aq_net_node(a),Modules=aq_net_module(a,seed=seed),ZiPi=aq_net_zp(a,modules=aq_net_module(a,seed=seed)))
          code <- paste(code,paste0("a <- ",call("aq_network",c(list(data=quote(dat)),args))),sep="\n")
          shiny::updateSelectInput(session,"plotgroup",choices=names(nets),selected=names(nets)[1])
          result(list(a=a,nets=nets,tables=tables,code=code,seed=seed))
        } else if(id=="null") {
          if(is.null(g)) stop("Select a metadata group.")
          measure <- input$measure
          if(measure!="RCbray" && is.null(x$tree)) stop("Load a matching phylogenetic tree in Data first.")
          args <- list(filter_thres=input$filter,group=g,seed=seed)
          n <- do.call(aq_null,c(list(data=x),args))
          code <- paste(code,paste0("n <- ",call("aq_null",c(list(data=quote(dat)),args))),sep="\n")
          runs <- as.integer(input$runs)
          phy <- list(runs=runs,abundance.weighted=input$weighted,seed=seed,workers=1)
          rc <- list(runs=runs,seed=seed,workers=1)
          a <- shiny::withProgress(message="Running null models",value=.2,{
            if(measure=="Assembly") {
              b <- do.call(aq_beta_nti,c(list(data=n),phy))
              shiny::incProgress(.4)
              c <- do.call(aq_rcbray,c(list(data=n),rc))
              aq_assembly(b,c,group=g,comparison=input$comparison)
            } else if(measure=="RCbray") do.call(aq_rcbray,c(list(data=n),rc))
            else do.call(if(measure=="betaNTI") aq_beta_nti else aq_beta_nri,c(list(data=n),phy))
          })
          if(measure=="Assembly") {
            tables <- list(Summary=a$summary,Pairs=a$pairs)
            code <- paste(code,paste0("b <- ",call("aq_beta_nti",c(list(data=quote(n)),phy))),
              paste0("r <- ",call("aq_rcbray",c(list(data=quote(n)),rc))),
              paste0("a <- ",call("aq_assembly",list(betanti=quote(b),rcbray=quote(r),group=g,comparison=input$comparison))),sep="\n")
          } else {
            tables <- list(Pairs=aq_null_distance(a,group=g),Matrix=data.frame(SampleID=rownames(a$matrix),a$matrix,check.names=FALSE))
            fn <- switch(measure,RCbray="aq_rcbray",betaNTI="aq_beta_nti",betaNRI="aq_beta_nri")
            code <- paste(code,paste0("a <- ",call(fn,c(list(data=quote(n)),if(measure=="RCbray") rc else phy))),sep="\n")
          }
          result(list(a=a,tables=tables,code=code,group=g,measure=measure))
        } else {
          if(!length(input$distance)) stop("Choose a distance type.")
          if("environmental" %in% input$distance && !length(input$vars)) stop("Select environmental variables.")
          if("geographic" %in% input$distance && (!length(input$lon)||!length(input$lat)||identical(input$lon,input$lat))) stop("Select distinct coordinate columns.")
          args <- list(distance=input$distance,group=g,scope=input$scope,
            lon=if(length(input$lon)) input$lon else "Longitude",lat=if(length(input$lat)) input$lat else "Latitude",
            env_variables=input$vars,standardize=input$standardize,permutations=as.integer(input$perm),seed=seed)
          a <- shiny::withProgress(message="Calculating distance decay",value=.3,do.call(aq_ddr,c(list(data=x),args)))
          result(list(a=a,tables=list(Summary=a$summary,Pairs=a$pairs),
            code=paste(code,paste0("a <- ",call("aq_ddr",c(list(data=quote(dat)),args))),sep="\n")))
        }
        shiny::updateSelectInput(session,"table",choices=names(result()$tables),selected=names(result()$tables)[1])
        status("Analysis complete. Results reflect the last Run.")
      },error=function(e){status(conditionMessage(e));shiny::showNotification(conditionMessage(e),type="error",duration=10)})
    })
    plotted <- shiny::reactive({
      x <- result(); shiny::req(x)
      prefix <- x$code
      if(id=="network") {
        if(input$type=="network") {
          shiny::req(input$plotgroup)
          a <- x$nets[[input$plotgroup]]; shiny::req(a)
          fn <- "aq_net_plot"; args <- list(layout=input$layout,remove_isolates=input$isolates,seed=x$seed)
          prefix <- paste(prefix,if(inherits(x$a,"aq_network_set")) paste0("a <- a[[",deparse(input$plotgroup),"]]") else "",sep="\n")
        } else if(input$type=="Zi-Pi") {
          a <- x$tables$ZiPi; fn <- "aq_net_zp_plot"; args <- list()
          prefix <- paste(prefix,paste0("a <- aqueco::aq_net_zp(a, modules = aqueco::aq_net_module(a, seed = ",x$seed,"))"),sep="\n")
        } else {a <- x$tables$Topology;fn <- "aq_net_compare_plot";args <- list(metric=input$metric);prefix <- paste(prefix,"a <- aqueco::aq_net_topology(a)",sep="\n")}
      } else if(id=="null") {
        a <- x$a
        if(x$measure=="Assembly") {fn <- "aq_assembly_plot";args <- list()}
        else {fn <- "aq_null_plot";args <- list(type=input$type,group=x$group,
          threshold=if(input$threshold) if(x$measure=="RCbray") c(-.95,.95) else c(-2,2) else NULL)}
      } else {a <- x$a;fn <- "aq_ddr_plot";args <- list(compare=input$compare,show_ci=input$ci,show_points=input$points)}
      p <- do.call(get(fn,envir=asNamespace("aqueco")),c(list(data=a),args))
      list(plot=p,code=paste(prefix,paste0("p <- ",.aq_gui_call(fn,c(list(data=quote(a)),args))),"print(p)",sep="\n"))
    })
    output$status <- shiny::renderText(status())
    output$plot <- shiny::renderPlot(print(.aq_edit_plot(plotted()$plot,input)),width=function() .aq_preview_size(input,axis="width"),height=function() .aq_preview_size(input,axis="height"))
    output$code <- shiny::renderText(plotted()$code)
    tab <- shiny::reactive({x <- result();shiny::req(x,input$table);x$tables[[input$table]]})
    output$results <- shiny::renderTable(utils::head(tab(),100))
    output$csv <- shiny::downloadHandler(filename=function() paste0(id,"_",input$table,".csv"),
      content=function(file) utils::write.csv(tab(),file,row.names=FALSE))
    output$script <- shiny::downloadHandler(filename=function() paste0(id,".R"),content=function(file) writeLines(plotted()$code,file))
    for(ext in c("png","pdf","svg","tiff")) local({
      e <- ext
      output[[e]] <- shiny::downloadHandler(filename=function() paste0(id,".",e),
        content=function(file) .aq_save_plot(file,.aq_edit_plot(plotted()$plot,input),e,input))
    })
  })
}
