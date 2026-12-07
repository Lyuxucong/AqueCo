
.aq_studio3_ui <- function(id,title) {
  ns <- shiny::NS(id)
  sel <- function(n,l,c=NULL,...) shiny::selectInput(ns(n),l,c,...)
  chk <- function(n,l,v=FALSE) shiny::checkboxInput(ns(n),l,v)
  num <- function(n,l,v,...) shiny::numericInput(ns(n),l,v,...)
  controls <- switch(id,
    mantel=list(sel("vars","Environmental variables",multiple=TRUE),
      sel("level","Taxonomic rank"),sel("distance","Community distance",c("bray","jaccard","euclidean")),
      sel("cor","Environmental correlation",c("pearson","spearman","kendall")),
      num("perm","Permutations",999,min=1,max=99999),chk("labels","Show Mantel labels")),
    rda=list(sel("vars","Environmental variables",multiple=TRUE),
      sel("method","Method",c("RDA","CCA")),sel("level","Taxonomic rank"),
      sel("select","Variable selection",c("forward","none")),
      num("perm","Permutations",999,min=1,max=99999),
      chk("species","Species scores"),chk("ellipse","Confidence ellipse"),chk("labels","Sample labels")),
    vpa=list(shiny::helpText("Choose 2–4 explanatory sets, including optional space. Leave unused sets empty."),
      lapply(1:4,function(i) sel(paste0("set",i),paste("Environmental set",i),multiple=TRUE)),
      chk("space","Include spatial set"),sel("lat","Latitude column"),sel("lon","Longitude column"),
      sel("transform","Environmental transformation",c("scale","none","log1p_scale","log10_scale")),
      num("cutoff","Display cutoff",0,step=.01),
      shiny::sliderInput(ns("opacity"),"Fill opacity",0,1,.35,step=.05)),
    ncm=list(sel("level","Taxonomic rank"),shiny::sliderInput(ns("prev"),"Minimum prevalence",0,1,0,step=.05),
      num("minab","Minimum abundance",0,min=0),chk("ci","Confidence interval",TRUE),
      num("size","Point size",2,min=.1,max=10,step=.1)),
    lefse=list(num("minab","Minimum total abundance",10,min=0),
      num("alpha","Alpha",.05,min=.001,max=1,step=.01),
      sel("adjust","P adjustment",c("none","BH","holm","bonferroni")),
      sel("type","Plot type",c("lda","cladogram")),
      num("threshold","LDA threshold",2,min=0,step=.1),
      num("top","Top features (LDA)",30,min=1,max=500)))
  shiny::tabPanel(title,value=id,shiny::sidebarLayout(
    shiny::sidebarPanel(
      if(id!="vpa") sel("group","Metadata group"),
      controls,
      if(id %in% c("rda","vpa")) sel("palette","Palette",aq_pal_list()),
      if(id %in% c("mantel","rda","ncm")) sel("theme","Theme",c("publication","classic","minimal","nature","bw")),
      shiny::actionButton(ns("run"),"Run analysis",class="btn-primary"),
      shiny::helpText("Analysis settings require Run. Plot settings update after calculation.")),
    shiny::mainPanel(shiny::verbatimTextOutput(ns("status")),
      shiny::tabsetPanel(
        shiny::tabPanel("Plot",.aq_size_ui(ns),shiny::div(style="overflow:auto",shiny::plotOutput(ns("plot"),height="auto")),
          shiny::downloadButton(ns("png"),"PNG"),shiny::downloadButton(ns("pdf"),"PDF"),shiny::downloadButton(ns("svg"),"SVG"),shiny::downloadButton(ns("tiff"),"TIFF")),
        shiny::tabPanel("Results",sel("table","Table"),shiny::tableOutput(ns("results")),
          shiny::downloadButton(ns("csv"),"Full CSV")),
        shiny::tabPanel("R code",shiny::verbatimTextOutput(ns("code")),
          shiny::downloadButton(ns("script"),"R script"))))))
}

.aq_studio3_server <- function(id,dat,source_code,registry=NULL) {
  shiny::moduleServer(id,function(input,output,session) {
    result <- shiny::reactiveVal(NULL)
    if(!is.null(registry)) registry[[id]] <- result
    status <- shiny::reactiveVal("Load data and click Run analysis.")
    optional <- id %in% c("rda","ncm")
    shiny::observeEvent(dat(),{
      result(NULL); status("Data changed. Click Run analysis.")
      x <- dat()
      groups <- names(x$metadata)
      vars <- if(is.null(x$env)) character() else names(x$env)[vapply(x$env,is.numeric,logical(1))]
      if(id!="vpa") shiny::updateSelectInput(session,"group",choices=c(if(optional) c("None"=""),groups),
        selected=if("Group" %in% groups) "Group" else if(optional) "" else head(groups,1))
      if(id %in% c("mantel","rda")) shiny::updateSelectInput(session,"vars",choices=vars,selected=vars)
      if(id %in% c("mantel","rda","ncm")) {
        ranks <- if(is.null(x$taxonomy)) character() else Filter(function(r)
          !is.null(tryCatch(.aq_find_rank(x$taxonomy,r),error=function(e) NULL)),names(.aq_rank_alias))
        shiny::updateSelectInput(session,"level",choices=c("OTU / ASV"="",ranks),selected="")
      }
      if(id=="vpa") {
        for(i in 1:4) shiny::updateSelectInput(session,paste0("set",i),choices=vars,selected=character())
        shiny::updateSelectInput(session,"lat",choices=groups,selected=if("latitude" %in% groups) "latitude" else head(groups,1))
        shiny::updateSelectInput(session,"lon",choices=groups,selected=if("longitude" %in% groups) "longitude" else head(groups,1))
      }
    },ignoreNULL=FALSE)
    table_df <- function(x) {
      if(is.null(x)) return(NULL)
      d <- as.data.frame(x)
      if(nrow(d) && !identical(rownames(d),as.character(seq_len(nrow(d)))))
        d <- data.frame(RowID=rownames(d),d,check.names=FALSE)
      d
    }
    shiny::observeEvent(input$run,{
      result(NULL)
      tryCatch({
        x <- dat(); if(is.null(x)) stop("Load data first.")
        g <- if(length(input$group) && nzchar(input$group)) input$group else NULL
        lev <- if(length(input$level) && nzchar(input$level)) input$level else NULL
        if(id %in% c("mantel","lefse") && is.null(g)) stop("Select a metadata group.")
        if(id %in% c("mantel","rda") && !length(input$vars)) stop("Select environmental variables.")
        if(id=="lefse" && !requireNamespace("microeco",quietly=TRUE)) stop("Install microeco first.")
        sets <- NULL
        if(id=="vpa") {
          sets <- stats::setNames(lapply(1:4,function(i) input[[paste0("set",i)]]),paste0("Set",1:4))
          sets <- Filter(length,sets)
          if(length(sets)+as.integer(input$space)<2 || length(sets)+as.integer(input$space)>4)
            stop("Choose 2 to 4 explanatory sets including optional space.")
          if(anyDuplicated(unlist(sets))) stop("Use distinct variables in each explanatory set.")
          if(isTRUE(input$space) && (!length(input$lat) || !length(input$lon) || identical(input$lat,input$lon)))
            stop("Select distinct latitude and longitude columns.")
        }
        args <- switch(id,
          mantel=list(group=g,env_variables=input$vars,level=lev,community_method=input$distance,
            cor_method=input$cor,permutations=as.integer(input$perm)),
          rda=list(method=input$method,env_variables=input$vars,group=g,level=lev,
            select=input$select,permutations=as.integer(input$perm)),
          vpa=list(groups=sets,include_space=input$space,latitude=if(input$space) input$lat else "latitude",
            longitude=if(input$space) input$lon else "longitude",env_transform=input$transform),
          ncm=list(group=g,level=lev,min_prevalence=input$prev,min_abundance=input$minab),
          lefse=list(group=g,min_total_abundance=input$minab,alpha=input$alpha,p_adjust_method=input$adjust))
        fn <- switch(id,mantel="aq_mantel",rda="aq_rda_cca",vpa="aq_vpa",ncm="aq_ncm",lefse="aq_lefse")
        set.seed(123)
        a <- shiny::withProgress(message="Running analysis",value=.4,
          do.call(get(fn,envir=asNamespace("aqueco")),c(list(data=x),args)))
        tables <- switch(id,
          mantel=list(Mantel=a$results,Environment_correlation=a$env_correlation,Adjusted_p=a$env_p_adjusted),
          rda=list(Sites=a$site_scores,Species=a$species_scores,Environment=a$biplot_scores,
            Global=a$global_test,Terms=a$term_test,Axes=a$axis_test,Explained=a$axis_explained,
            Fit=data.frame(R2=a$r_squared,Adjusted_R2=a$adjusted_r_squared,P=a$p_value),
            Selected=data.frame(Variable=a$selected_variables)),
          vpa=list(Individual=a$individual_fractions,Overall=a$overall_fractions),
          ncm=list(Summary=a$summary,Taxa=a$taxa),
          lefse=list(Differential_features=a$res_diff))
        tables <- lapply(Filter(Negate(is.null),tables),table_df)
        result(list(a=a,tables=tables,code=paste(source_code(),"set.seed(123)",
          paste0("a <- ",.aq_gui_call(fn,c(list(data=quote(dat)),args))),sep="\n")))
        shiny::updateSelectInput(session,"table",choices=names(tables),selected=names(tables)[1])
        status("Analysis complete. Results reflect the last Run.")
      },error=function(e) {status(conditionMessage(e));shiny::showNotification(conditionMessage(e),type="error",duration=10)})
    })
    spec <- shiny::reactive({
      x <- result(); shiny::req(x)
      args <- switch(id,
        mantel=list(show_mantel_label=input$labels,theme=input$theme),
        rda=list(show_species=input$species,show_ellipse=input$ellipse,label_samples=input$labels,
          palette=input$palette,theme=input$theme),
        vpa=list(cutoff=input$cutoff,alpha=input$opacity,colors=aq_pal(input$palette,length(x$a$group_names))),
        ncm=list(facet=TRUE,show_ci=input$ci,point_size=input$size,theme=input$theme),
        lefse=if(input$type=="lda") list(type="lda",threshold=input$threshold,top_n=as.integer(input$top)) else list(type="cladogram"))
      fn <- switch(id,mantel="aq_mantel_plot",rda="aq_rda_cca_plot",vpa="aq_vpa_plot",ncm="aq_ncm_plot",lefse="aq_lefse_plot")
      call <- .aq_gui_call(fn,c(list(data=quote(a)),args))
      list(a=x$a,args=args,fn=fn,code=paste(x$code,if(id=="vpa") call else paste0("p <- ",call,"\nprint(p)"),sep="\n"))
    })
    draw <- function() {
      x <- spec()
      if(id=="mantel" && !requireNamespace("linkET",quietly=TRUE))
        stop("Mantel results are available; install linkET to draw the plot.")
      p <- do.call(get(x$fn,envir=asNamespace("aqueco")),c(list(data=x$a),x$args))
      if(id!="vpa") print(.aq_edit_plot(p,input))
      invisible(NULL)
    }
    output$status <- shiny::renderText(status())
    output$plot <- shiny::renderPlot(draw(),width=function() .aq_preview_size(input,axis="width"),height=function() .aq_preview_size(input,axis="height"))
    output$code <- shiny::renderText(spec()$code)
    tab <- shiny::reactive({x <- result();shiny::req(x,input$table);x$tables[[input$table]]})
    output$results <- shiny::renderTable(utils::head(tab(),100))
    output$csv <- shiny::downloadHandler(filename=function() paste0(id,"_",input$table,".csv"),
      content=function(file) utils::write.csv(tab(),file,row.names=FALSE))
    output$script <- shiny::downloadHandler(filename=function() paste0(id,".R"),
      content=function(file) writeLines(spec()$code,file))
    for(ext in c("png","pdf","svg","tiff")) local({
      e <- ext
      output[[e]] <- shiny::downloadHandler(filename=function() paste0(id,".",e),
        content=function(file) {
          d <- .aq_size(input)
          if(e=="png") {
            if(d$width*d$height*d$dpi^2>5e7) stop("PNG exceeds 50 million pixels; reduce dimensions or DPI.")
            grDevices::png(file,width=d$width,height=d$height,units="in",res=d$dpi)
          } else if(e=="svg") grDevices::svg(file,width=d$width,height=d$height)
          else if(e=="tiff") {
            if(d$width*d$height*d$dpi^2>5e7) stop("TIFF exceeds 50 million pixels.")
            grDevices::tiff(file,width=d$width,height=d$height,units="in",res=d$dpi,compression="lzw")
          } else grDevices::pdf(file,width=d$width,height=d$height)
          on.exit(grDevices::dev.off(),add=TRUE)
          draw()
        })
    })
  })
}
