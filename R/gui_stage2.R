
.aq_studio2_ui <- function(id, title) {
  ns <- shiny::NS(id)
  sel <- function(n,l,c,...) shiny::selectInput(ns(n),l,c,...)
  chk <- function(n,l,v=FALSE) shiny::checkboxInput(ns(n),l,v)
  num <- function(n,l,v,...) shiny::numericInput(ns(n),l,v,...)
  controls <- switch(id,
    beta=list(sel("ordination","Ordination",c("PCoA","NMDS")),
      sel("distance","Distance",c("bray","jaccard","euclidean","manhattan","horn","canberra")),
      sel("transform","Transformation",c("none","hellinger","log","relative")),
      chk("binary","Presence / absence"),num("perm","Permutations",999,min=99,max=9999),
      chk("ellipse","Confidence ellipse"),chk("centroid","Centroids"),chk("label","Sample labels")),
    decomp=list(sel("distance","Index family",c("sorensen","jaccard")),
      shiny::sliderInput(ns("prevalence"),"Minimum prevalence",0,1,0,step=.05),
      chk("mean","Show group means",TRUE)),
    env=list(sel("vars","Environmental variables",NULL,multiple=TRUE),
      sel("test","Overall test",c("kruskal","anova","none")),
      sel("posthoc","Post-hoc",c("both","dunn","wilcox","none")),
      sel("type","Plot",c("boxplot","bar")),sel("error","Bar error",c("SE","SD","CI")),
      chk("point","Sample points",TRUE)),
    envcor=list(sel("vars","Environmental variables",NULL,multiple=TRUE),
      sel("method","Correlation",c("spearman","pearson","kendall")),
      chk("value","Show coefficients",TRUE),chk("sig","Show significance",TRUE)),
    microcor=list(sel("vars","Environmental variables",NULL,multiple=TRUE),
      sel("rank","Taxonomic rank",NULL),sel("method","Correlation",c("spearman","pearson","kendall")),
      sel("abundance","Abundance",c("relative","count")),
      num("top","Top taxa",15,min=1,max=200),
      shiny::sliderInput(ns("prevalence"),"Minimum prevalence",0,1,.1,step=.05),
      chk("value","Show coefficients",TRUE),chk("sig","Show significance",TRUE),
      chk("significant","Only significant pairs")))
  shiny::tabPanel(title,value=id,shiny::sidebarLayout(
    shiny::sidebarPanel(
      sel("group",if(id %in% c("envcor","microcor")) "Stratify by (optional)" else "Group",NULL),
      controls,
      if(id %in% c("beta","decomp","env")) sel("palette","Palette",aq_pal_list()),
      sel("theme","Theme",c("publication","classic","minimal","nature","bw")),
      shiny::actionButton(ns("run"),"Run analysis",class="btn-primary"),
      shiny::helpText("Change analysis settings, then click Run. Plot settings update after calculation.")
    ),
    shiny::mainPanel(shiny::verbatimTextOutput(ns("status")),
      shiny::tabsetPanel(
        shiny::tabPanel("Plot",.aq_size_ui(ns),shiny::div(style="overflow:auto",shiny::plotOutput(ns("plot"),height="auto")),
          shiny::downloadButton(ns("png"),"PNG"),shiny::downloadButton(ns("pdf"),"PDF"),shiny::downloadButton(ns("svg"),"SVG"),shiny::downloadButton(ns("tiff"),"TIFF")),
        shiny::tabPanel("Results",shiny::selectInput(ns("table"),"Table",NULL),
          shiny::tableOutput(ns("results")),shiny::downloadButton(ns("csv"),"Full CSV")),
        shiny::tabPanel("R code",shiny::verbatimTextOutput(ns("code")),
          shiny::downloadButton(ns("script"),"R script"))))))
}

.aq_studio2_server <- function(id,dat,source_code,registry=NULL) {
  shiny::moduleServer(id,function(input,output,session) {
    result <- shiny::reactiveVal(NULL)
    if(!is.null(registry)) registry[[id]] <- result
    status <- shiny::reactiveVal("Load data and click Run analysis.")
    optional <- id %in% c("beta","envcor","microcor")
    shiny::observeEvent(dat(),{
      result(NULL)
      status("Data changed. Click Run analysis.")
      x <- dat()
      groups <- names(x$metadata)
      chosen <- if(id %in% c("envcor","microcor")) "" else if("Group" %in% groups) "Group" else head(groups,1)
      shiny::updateSelectInput(session,"group",choices=c(if(optional) c("None"=""),groups),selected=chosen)
      if(id %in% c("env","envcor","microcor")) {
        vars <- if(is.null(x$env)) character() else names(x$env)[vapply(x$env,is.numeric,logical(1))]
        shiny::updateSelectInput(session,"vars",choices=vars,selected=vars)
      }
      if(id=="microcor") {
        ranks <- if(is.null(x$taxonomy)) character() else Filter(function(r)
          !is.null(tryCatch(.aq_find_rank(x$taxonomy,r),error=function(e) NULL)),names(.aq_rank_alias))
        shiny::updateSelectInput(session,"rank",choices=ranks,selected=if("Genus" %in% ranks) "Genus" else head(ranks,1))
      }
    },ignoreNULL=FALSE)
    shiny::observeEvent(input$run,{
      result(NULL)
      tryCatch({
        x <- dat()
        if(is.null(x)) stop("Load data first.")
        g <- if(length(input$group) && nzchar(input$group)) input$group else NULL
        if(!optional && is.null(g)) stop("Select a metadata group.")
        if(id %in% c("env","envcor","microcor") && !length(input$vars)) stop("Select environmental variables.")
        if(id=="decomp" && !all(vapply(c("betapart","ggtern"),requireNamespace,logical(1),quietly=TRUE)))
          stop("Install betapart and ggtern before running decomposition.")
        args <- switch(id,
          beta=list(method=input$distance,ordination=input$ordination,group=g,
            permutations=as.integer(input$perm),transform=input$transform,binary=input$binary),
          decomp=list(group=g,method=input$distance,prevalence=input$prevalence),
          env=list(group=g,variables=input$vars,test=input$test,posthoc=input$posthoc),
          envcor=list(variables=input$vars,method=input$method,group=g),
          microcor=list(env_variables=input$vars,level=input$rank,abundance=input$abundance,
            method=input$method,group=g,prevalence=input$prevalence,top=as.integer(input$top)))
        fn <- switch(id,beta="aq_beta",decomp="aq_beta_decomp",env="aq_env",
                     envcor="aq_env_cor",microcor="aq_env_microbe_cor")
        # Use a fixed seed for stochastic ordination and permutation tests.
        set.seed(123)
        a <- shiny::withProgress(message="Running analysis",value=.4,
          do.call(get(fn,envir=asNamespace("aqueco")),c(list(data=x),args)))
        tables <- switch(id,
          beta=list(Scores=a$scores,PERMANOVA=if(!is.null(a$permanova)) data.frame(Term=rownames(a$permanova),as.data.frame(a$permanova),check.names=FALSE),
                    Ordination=data.frame(Measure=if(is.null(a$stress)) if(length(a$variance)) paste0("Axis",seq_along(a$variance)) else character() else "Stress",
                    Value=if(is.null(a$stress)) a$variance else a$stress)),
          decomp=list(Pairwise=a$data,Means=a$means),
          env=list(Data=a$data,Overall=a$statistics,Pairwise=a$pairwise),
          envcor=list(Correlations=a$results),
          microcor=list(Correlations=a$results,Abundance=a$abundance))
        tables <- Filter(Negate(is.null),tables)
        result(list(a=a,group=g,tables=tables,code=paste(source_code(),"set.seed(123)",
          paste0("a <- ",.aq_gui_call(fn,c(list(data=quote(dat)),args))),sep="\n")))
        shiny::updateSelectInput(session,"table",choices=names(tables),selected=names(tables)[1])
        status("Analysis complete. Results reflect the last Run.")
      },error=function(e) {status(conditionMessage(e));shiny::showNotification(conditionMessage(e),type="error")})
    })
    plotted <- shiny::reactive({
      x <- result(); shiny::req(x)
      args <- switch(id,
        beta=list(color=x$group,ellipse=input$ellipse,centroid=input$centroid,label=input$label,palette=input$palette),
        decomp=list(show_mean=input$mean,palette=input$palette),
        env=list(type=input$type,bar_error=input$error,point=input$point,palette=input$palette),
        envcor=list(show_value=input$value,show_sig=input$sig),
        microcor=list(show_value=input$value,show_sig=input$sig,only_significant=input$significant))
      args$theme <- input$theme
      fn <- switch(id,beta="aq_beta_plot",decomp="aq_beta_decomp_plot",env="aq_env_plot",
                   envcor="aq_env_cor_plot",microcor="aq_env_microbe_cor_plot")
      p <- do.call(get(fn,envir=asNamespace("aqueco")),c(list(data=x$a),args))
      list(plot=p$plot,code=paste(x$code,paste0("p <- ",.aq_gui_call(fn,c(list(data=quote(a)),args))),"print(p)",sep="\n"))
    })
    output$status <- shiny::renderText(status())
    output$plot <- shiny::renderPlot(print(.aq_edit_plot(plotted()$plot,input)),width=function() .aq_preview_size(input,axis="width"),height=function() .aq_preview_size(input,axis="height"))
    output$code <- shiny::renderText(plotted()$code)
    tab <- shiny::reactive({x <- result(); shiny::req(x,input$table); x$tables[[input$table]]})
    output$results <- shiny::renderTable(utils::head(tab(),100),rownames=FALSE)
    output$csv <- shiny::downloadHandler(filename=function() paste0(id,"_",input$table,".csv"),
      content=function(file) utils::write.csv(tab(),file,row.names=FALSE))
    output$script <- shiny::downloadHandler(filename=function() paste0(id,".R"),
      content=function(file) writeLines(plotted()$code,file))
    for(ext in c("png","pdf","svg","tiff")) local({
      e <- ext
      output[[e]] <- shiny::downloadHandler(filename=function() paste0(id,".",e),
        content=function(file) .aq_save_plot(file,.aq_edit_plot(plotted()$plot,input),e,input))
    })
  })
}
