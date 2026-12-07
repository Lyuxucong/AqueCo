\name{aq_project_save}
\alias{aq_project_save}
\alias{aq_project_load}
\title{Save and load a Studio project}
\usage{
aq_project_save(project, file)
aq_project_load(file)
}
\arguments{
\item{project}{A Studio project list with schema, data, settings and results.}
\item{file}{Path to a trusted AqueCo project file.}
}
\description{Save or read a local RDS project snapshot. Only open trusted files.}
\value{The save function invisibly returns the path. The load function returns the project list.}
