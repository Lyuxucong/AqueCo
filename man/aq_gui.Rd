\name{aq_gui}
\alias{aq_gui}
\title{Launch AqueCo Studio}
\usage{aq_gui(data = NULL, example = FALSE,
  module = c("data", "comp", "alpha", "beta", "decomp", "env", "envcor",
    "microcor", "mantel", "rda", "vpa", "ncm", "lefse",
    "network", "null", "ddr"),
  viewer = c("auto", "dialog", "pane", "browser"))}
\arguments{
\item{data}{Optional aq_data object.}
\item{example}{Load bundled example data.}
\item{module}{Initial tab.}
\item{viewer}{Window location.}
}
\description{Launch the optional local Shiny interface for data import,
taxonomic composition, diversity, environmental and advanced ecological analyses. Install shiny first.}
\value{Invisibly NULL after closing the application.}
