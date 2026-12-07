# AqueCo

**Integrated Analysis and Visualization of Amplicon Microbiome Data**

![Version](https://img.shields.io/badge/version-0.2.0-205e57) ![R](https://img.shields.io/badge/R-%3E%3D%204.1.0-276DC3) ![License](https://img.shields.io/badge/license-MIT-blue)

AqueCo is an R toolkit for reproducible analysis and visualization of 16S and ITS amplicon microbiome data. It combines a modular R programming interface with **AqueCo Studio**, a local Shiny graphical workbench for interactive ecological analysis and figure customization.

Version 0.2.0 represents the intended final feature scope. Future maintenance can focus on correctness, compatibility and documentation rather than new analysis modules. This statement describes feature scope, not certification of statistical or runtime validation.

## Contents

-   [Installation](#installation)
-   [Quick start: AqueCo Studio](#quick-start-aqueco-studio)
-   [Input data](#input-data)
-   [Analysis modules](#analysis-modules)
-   [Quick start: R workflow](#quick-start-r-workflow)
-   [Figure editing and export](#figure-editing-and-export)
-   [Project management](#project-management)
-   [Documentation](#documentation)
-   [Reproducibility and limitations](#reproducibility-and-limitations)
-   [Citation and license](#citation-and-license)

## Installation

R \>= 4.1.0 is required. RStudio is optional. Core external dependencies include `ggplot2`, `vegan` and `rlang`; additional packages enable specialized analyses.

### From a local source archive

Extract the ZIP archive and locate the `aqueco` directory containing `DESCRIPTION`.

``` r
install.packages("remotes")
remotes::install_local("D:/AqueCo/aqueco",
                       dependencies = NA, upgrade = "never")
install.packages("shiny")
library(aqueco)
packageVersion("aqueco")
```

Replace the path with your actual source directory. The expected version is `0.2.0`. Restart R before upgrading an already loaded installation.

### From GitHub

If the repository is accessible and contains the desired version:

``` r
remotes::install_github("Lyuxucong/AqueCo",
                        dependencies = NA, upgrade = "never")
```

The GitHub branch may differ from this archive; verify the installed version.

### Optional dependencies

  -----------------------------------------------------------------------------------
  Purpose                               Packages
  ------------------------------------- ---------------------------------------------
  Studio / RStudio integration          shiny, rstudioapi

  Venn / UpSet                          ggVennDiagram, ComplexUpset

  Beta decomposition                    betapart, ggtern

  Additional plot layouts / rendering   ggExtra, patchwork, ragg

  Mantel visualization                  linkET

  Spatial VPA                           adespatial

  LEfSe and associated visualization    microeco, phyloseq, microbiomeMarker, aplot

  Network analysis                      igraph

  Phylogenetic analyses                 ape, picante

  Geographic distances                  geosphere

  Testing                               testthat
  -----------------------------------------------------------------------------------

Install the packages needed for your selected workflow. Some optional packages may require Bioconductor or their upstream installation instructions. Consult `DESCRIPTION` for the declared dependency list.

## Quick start: AqueCo Studio

``` r
library(aqueco)
aq_gui(example = TRUE)
```

To open the workbench in a browser:

``` r
aq_gui(example = TRUE, viewer = "browser")
```

To start with your own imported object:

``` r
aq_gui(data = dat, module = "alpha")
```

Studio has 16 horizontal tabs, a project toolbar, analysis controls, figure previews and module-specific result/script exports. It runs locally and does not require a remote analysis service.

1.  Open the **Data** tab and load bundled example data, import CSV files, or select objects from the R global environment.
2.  Choose an analysis tab and configure its statistical parameters.
3.  Click **Run analysis** or **Calculate indices**, as appropriate.
4.  Adjust the available plot controls and expand **Advanced figure editor**.
5.  Export figures, result tables or the generated R script where available.
6.  Save the project if you want to resume the session later.

Statistical settings generally require another Run. Plot settings are designed to update from existing results; composition-specific settings are applied on Run.

## Input data

  ---------------------------------------------------------------------------------------------------------------------------------
  Input                   Layout                                                           Requirement
  ----------------------- ---------------------------------------------------------------- ----------------------------------------
  OTU / ASV counts        Taxa in rows, samples in columns                                 Required

  Taxonomy                Taxon IDs in rows, ranks in columns                              Required for taxonomic analyses

  Metadata                Sample IDs in rows, groups and other attributes in columns       Required for grouped analyses

  Environment             Sample IDs in rows, numeric environmental variables in columns   Required for environmental analyses

  Phylogenetic tree       Newick file or `phylo` object                                    Required for phylogenetic null metrics
  ---------------------------------------------------------------------------------------------------------------------------------

Use unique identifiers and consistent sample/taxon names across files. CSV files should have IDs in the first column. `aq_import()` transposes the external taxa-by-sample abundance matrix internally.

``` r
otu <- read.csv("otutab.csv", row.names = 1, check.names = FALSE)
taxonomy <- read.csv("taxonomy.csv", row.names = 1, check.names = FALSE)
metadata <- read.csv("metadata.csv", row.names = 1, check.names = FALSE)
env <- read.csv("env.csv", row.names = 1, check.names = FALSE)

dat <- aq_import(otu, taxonomy, metadata, env)
aq_check(dat)
```

For phylogenetic workflows, supply `tree = ape::read.tree("otus.tree")` to `aq_import()`.

### Bundled example

The archive contains 1,363 ASVs, 18 samples (KO, OE and WT; six per group), seven taxonomy columns and 11 environmental variables. The example is for demonstration, not a benchmark for robust ecological inference.

  File             Description
  ---------------- -------------------------------
  `otutab.csv`     ASV count matrix
  `taxonomy.csv`   Taxonomic annotations
  `metadata.csv`   Sample groups and coordinates
  `env.csv`        Environmental measurements
  `otus.tree`      Newick tree

These files are installed under `extdata` and accessed using `system.file()`, not `data()`.

## Analysis modules

  -------------------------------------------------------------------------------------------------------------------------------------------
  Studio tab              Main R interfaces                                                     Purpose
  ----------------------- --------------------------------------------------------------------- ---------------------------------------------
  Data                    `aq_import`, `aq_data`, `aq_check`                                    Import and validation

  Composition             `aq_taxa`, `aq_comp`                                                  Taxonomic aggregation and composition

  Alpha diversity         `aq_alpha`, `aq_alpha_plot`                                           Within-sample diversity and group tests

  Beta diversity          `aq_beta`, `aq_beta_plot`                                             Distances, NMDS, PCoA and permutation tests

  Beta decomposition      `aq_beta_decomp`, `aq_beta_decomp_plot`                               Turnover and nestedness

  Environment             `aq_env`, `aq_env_plot`                                               Environmental group comparisons

  Env correlation         `aq_env_cor`, `aq_env_cor_plot`                                       Environmental correlation

  Microbe--environment    `aq_env_microbe_cor`, `aq_env_microbe_cor_plot`                       Taxon--environment association

  Mantel                  `aq_mantel`, `aq_mantel_plot`                                         Group-wise Mantel testing

  RDA / CCA               `aq_rda_cca`, `aq_rda_cca_plot`                                       Constrained ordination

  VPA                     `aq_vpa`, `aq_vpa_plot`                                               Variation partitioning

  NCM                     `aq_ncm`, `aq_ncm_plot`                                               Sloan neutral community model

  LEfSe                   `aq_lefse`, `aq_lefse_plot`                                           Differential features, LDA and cladogram

  Network                 `aq_network`, `aq_net_plot`, `aq_net_topology`                        Co-occurrence networks and topology

  Null model              `aq_null`, `aq_beta_nti`, `aq_beta_nri`, `aq_rcbray`, `aq_assembly`   Null metrics and community assembly

  Distance decay          `aq_ddr`, `aq_ddr_plot`                                               Geographic/environmental distance--decay
  -------------------------------------------------------------------------------------------------------------------------------------------

Additional command-line functions include `aq_venn`, `aq_upset`, `aq_net_module`, `aq_net_zp`, `aq_net_keystone`, `aq_net_compare`, `aq_null_distance`, `aq_null_test`, and module-specific export functions. See the function reference for details; not every exported R function has a dedicated Studio tab.

## Quick start: R workflow

### Load example data

``` r
library(aqueco)
read_example <- function(file) {
  read.csv(system.file("extdata", file, package = "aqueco"),
           row.names = 1, check.names = FALSE)
}
dat <- aq_import(
  otu = read_example("otutab.csv"),
  taxonomy = read_example("taxonomy.csv"),
  metadata = read_example("metadata.csv"),
  env = read_example("env.csv")
)
aq_check(dat)
set.seed(123)
```

### Community composition and diversity

``` r
tx <- aq_taxa(dat, level = "Phylum")
p <- aq_comp(tx, type = "bar", group = "Group", top = 10,
             other = TRUE)
print(p)

alpha <- aq_alpha(dat, index = "all")
ap <- aq_alpha_plot(alpha, index = "Shannon", group = "Group")
print(ap$plot)

beta <- aq_beta(dat, method = "bray", ordination = "PCoA",
                group = "Group", permutations = 999)
print(aq_beta_plot(beta, method = "PCoA", color = "Group"))
```

### Environment and ecological processes

``` r
vars <- c("Temperature", "Salinity", "DO")
ec <- aq_env_cor(dat, variables = vars, method = "spearman")
print(aq_env_cor_plot(ec))

ord <- aq_rda_cca(dat, method = "RDA", env_variables = vars,
                  group = "Group", select = "none")
print(aq_rda_cca_plot(ord))

ncm <- aq_ncm(dat, group = "Group")
print(ncm$summary)
print(aq_ncm_plot(ncm, facet = TRUE))
```

For network analysis, use a suitably sized dataset. The bundled example has only six samples per group, below the default network minimum of ten. For phylogenetic analyses, import a matching tree. For detailed workflows, see the documentation below.

## Figure editing and export

Studio provides per-panel figure width, height, units (inch/cm/mm) and raster DPI. The shared editor supports:

-   Main title and X/Y axis titles; clear a title field to restore its original label.
-   Font family, font size, bold title and X-axis label angle.
-   Legend placement, background color and grid visibility.
-   Named colors for existing discrete color/fill scales, for example `KO=#4DBBD5, OE=#E64B35, WT=#00A087`.

Titles do not require an enable switch. The typography/background checkbox can explicitly apply the displayed default style values. The shared editor applies to ggplot objects; VPA uses dedicated base-graphics palette and opacity controls, and other specialized plots may not support every setting.

Studio supports PNG, PDF, SVG and TIFF export. Device support depends on the R installation. Results can be exported as CSV where provided. Generated R scripts do not yet include all advanced editor settings or figure export dimensions.

For command-line customization:

``` r
aq_pal_list()
aq_pal_show("nature", n = 8)
p <- ap$plot + ggplot2::labs(x = "Treatment", y = "Shannon index")
aq_save(p, "alpha.pdf", width = 8, height = 6, dpi = 600)
```

## Project management

Use **Save project** to download a local `.aqproject` snapshot, and **Open trusted project** to restore it. The snapshot stores imported data, input settings, cached analysis results and the package version. Verify restored controls and results before continuing analysis.

``` r
project <- aq_project_load("AqueCo.aqproject")
names(project$results)
dat <- project$data
aq_project_save(project, "MyResearch.aqproject")
```

The format uses RDS serialization. Open only trusted project files. A project is not a substitute for retaining original data and analysis scripts. Full restoration across R/package versions has not been established.

## Documentation

-   [Documentation index](docs/README.md)
-   [Installation and data](docs/02-install-data.md)
-   [Complete workflow](docs/20-complete-workflow.md)
-   [Visualization](docs/19-visualization.md)
-   [Troubleshooting](docs/21-troubleshooting.md)
-   [Reproducibility](docs/22-reproducibility.md)
-   [Function reference](docs/23-function-reference.md)
-   [Quick-start R script](inst/examples/AqueCo_quickstart.R)
-   [Full workflow R script](inst/examples/AqueCo_full_workflow_example.R)

In R, use `help(package = "aqueco")` or `?aq_alpha` to access installed help pages.

## Reproducibility and limitations

Record the exact package version, R session information, input data, filtering thresholds, transformation methods, random seeds, permutation counts and statistical settings.

``` r
packageVersion("aqueco")
sessionInfo()
```

From the source directory, developers can run:

``` r
devtools::load_all()
devtools::test()
devtools::check()
```

The 0.2.0 archive has not been fully verified in an R runtime in the current preparation environment. In particular, GUI reactivity, project restoration and graphics-device compatibility require local verification. The package is not represented here as a CRAN release.

Network associations do not demonstrate biological interactions; Mantel tests, ordination, VPA, neutral models and null models do not by themselves establish causal mechanisms. Pairwise distances are not independent observations. Use adequate sample sizes, suitable permutation designs and independent statistical validation. Null-model calculations may be time-consuming; Studio uses synchronous execution rather than background cancellation.

AqueCo intentionally does not include batch-analysis automation or automatic research-report generation.

## Citation and license

**Author and maintainer:** Xucong Lyu (lvxvcong@outlook.com).

Suggested software citation:

> Lyu, X. AqueCo: Integrated Analysis and Visualization of Amplicon Microbiome Data. R package version 0.2.0.

Include the exact repository tag or source archive used. No DOI is asserted here. The package is distributed under the [MIT license](LICENSE). Verify permissions for redistribution of bundled data independently of the software license.

## Complete user guide

[Complete user guide, including AqueCo Studio](docs/AqueCo_Complete_User_Guide.md)
