# AqueCo: Complete User Guide

**Version:** 0.2.0\
**Maintainer:** Xucong Lyu\
**Repository:** https://github.com/Lyuxucong/AqueCo

> This guide covers reproducible R workflows and the AqueCo Studio graphical interface. Examples should be adapted to the study design and verified in the installed R environment.

## Contents

1.  Introduction and analysis map
2.  Installation and dependencies
3.  Example dataset and input formats
4.  Import, validation, and reusable setup
5.  Taxonomic profiles and community composition
6.  Alpha diversity
7.  Beta diversity and ordination
8.  Beta-diversity decomposition
9.  Shared taxa: Venn and UpSet
10. Environmental comparisons
11. Environmental correlation
12. Environment--microbe correlation
13. Mantel analysis
14. RDA and CCA
15. Variation partitioning
16. LEfSe differential biomarkers
17. Neutral community model
18. Null models and assembly processes
19. Co-occurrence networks
20. Distance--decay relationships
21. Publication-ready figures and exports
22. Reproducibility and interpretation cautions
23. Troubleshooting and FAQ
24. Function signatures and further help
25. Figure plan and Markdown insertion checklist
26. AqueCo Studio: graphical user guide

## 1. Introduction and analysis map

AqueCo is an R package for analysis and visualization of amplicon microbiome data. Its workflow starts from an abundance table, taxonomy table, sample metadata, and optional environmental measurements and phylogenetic tree. Most analyses accept the standardized object returned by `aq_import()`.

**Typical sequence:** validate input → inspect taxonomic composition → compare alpha/beta diversity → test environmental associations → explore differential taxa and ecological processes → build network or spatial analyses where justified → export results.

The examples use the bundled 18-sample demonstration dataset (KO, OE, WT). These group labels are illustrative and should not be interpreted as biological effects without the relevant experiment description.

## 2. Installation and dependencies

**R:** version 4.1.0 or later is declared in the package source.

### 2.1 Basic installation

``` r
install.packages("remotes")
remotes::install_github("Lyuxucong/AqueCo", dependencies = NA)
library(aqueco)
packageVersion("aqueco")
```

The `dependencies = NA` setting installs declared required dependencies rather than all optional packages. Core non-base imports in the package are `ggplot2`, `vegan`, and `rlang`; R also supplies `stats`, `utils`, `grDevices`, and `graphics`.

### 2.2 Optional analysis dependencies

The `DESCRIPTION` lists: `testthat`, `ggVennDiagram`, `ComplexUpset`, `betapart`, `ggtern`, `ggExtra`, `patchwork`, `ragg`, `ape`, `picante`, `microeco`, `igraph`, `phyloseq`, `microbiomeMarker`, `aplot`, `linkET`, `adespatial`, `geosphere`, `shiny`, and `rstudioapi`.

Not every optional package is needed for every function. Some packages come from Bioconductor or GitHub rather than CRAN. For `microbiomeMarker` and `linkET`, consult the upstream installation instructions and compatible versions. Avoid loading all optional packages into the search path: AqueCo should normally be used with `library(aqueco)`.

### 2.3 Verify installation and function availability

``` r
library(aqueco)
help(package = "aqueco")
exists("aq_ncm", where = asNamespace("aqueco"), inherits = FALSE)
sessionInfo()
```

## 3. Example dataset and input formats

The package archive includes five example files in `inst/extdata/`:

  ----------------------------------------------------------------------------------------------------------------------------
  File                    Rows / role                  Key structure
  ----------------------- ---------------------------- -----------------------------------------------------------------------
  `otutab.csv`            ASV abundance table          ASV identifiers in first column; samples in other columns

  `taxonomy.csv`          Taxonomic assignments        ASV identifier, Kingdom through Species

  `metadata.csv`          Sample information           `SampleID`, `Group`, `Date`, `Site`, `Batch`, `latitude`, `longitude`

  `env.csv`               Environmental measurements   `SampleID` and numeric environmental variables

  `otus.tree`             Phylogenetic tree            Newick format
  ----------------------------------------------------------------------------------------------------------------------------

**Critical:** the raw abundance table is **ASVs × samples**, while sample metadata and environment tables are **samples × variables**. All sample IDs must match exactly. The tree is optional for many analyses, but required for phylogenetic methods.

### 3.1 Load bundled files

``` r
files <- c("otutab.csv", "taxonomy.csv", "metadata.csv",
           "env.csv", "otus.tree")
paths <- vapply(files, function(f) system.file("extdata", f, package = "aqueco"), character(1))
stopifnot(all(nzchar(paths)))

otu <- read.csv(paths["otutab.csv"], row.names = 1, check.names = FALSE)
taxonomy <- read.csv(paths["taxonomy.csv"], row.names = 1, check.names = FALSE)
metadata <- read.csv(paths["metadata.csv"], row.names = 1, check.names = FALSE)
env <- read.csv(paths["env.csv"], row.names = 1, check.names = FALSE)

stopifnot(all(colnames(otu) %in% rownames(metadata)))
stopifnot(all(colnames(otu) %in% rownames(env)))
stopifnot(all(rownames(otu) %in% rownames(taxonomy)))
```

If your own files are stored outside the package, replace `paths[...]` with their local paths. Use `check.names = FALSE` to preserve sample IDs exactly. The CSV examples already have sample identifiers as row names after import.

### 3.2 Import and validate

``` r
dat <- aq_import(
  otu = otu,
  taxonomy = taxonomy,
  metadata = metadata,
  env = env
)
aq_check(dat)
str(dat, max.level = 1)
```

The source archive also provides a phylogenetic tree. If needed, first install `ape` and read it with `ape::read.tree(paths["otus.tree"])`; then supply `tree = tree` to `aq_import()` **only if your installed AqueCo version accepts and validates that tree**.

### 3.3 Reusable setup and output directory

``` r
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
group_column <- "Group"
table(metadata$Group)
set.seed(123)
```

## 4. Data validation checklist

Before each analysis, inspect sequencing depth, zeros, sample count per group, missing environmental values, taxonomy coverage, and any data transformations. With only six samples per group in the bundled dataset, statistical power and network estimation may be limited.

``` r
dim(otu)
colSums(otu)
table(metadata$Group)
colSums(is.na(env))
sum(duplicated(colnames(otu)))
sum(duplicated(rownames(otu)))
```

## 5. Taxonomic profiles and community composition

Use `aq_taxa()` to summarize taxonomic abundance and `aq_comp()` to visualize composition. Choose a taxonomic level appropriate for the sequencing marker; genus-level assignments may be incomplete. `summary = "mean"` aggregates by group, while `summary = "sample"` retains sample-level profiles. Review the plot legend and the treatment of unclassified taxa.

``` r
tax_genus <- aq_taxa(dat, level = "Genus", abundance = "relative")
p_comp <- aq_comp(dat, type = "bar", level = "Phylum",
                  summary = "mean", group = "Group", top = 10)
print(p_comp)
aq_save(p_comp, "figures/05_composition_phylum.png",
        width = 9, height = 5, dpi = 300)
```

**Interpretation and checks.** Relative abundance summarizes proportions, not absolute biomass. A bar plot is descriptive and does not itself establish significant differences.

`![5. Taxonomic profiles and community composition](figures/05_composition_phylum.png)`

## 6. Alpha diversity

Alpha diversity describes diversity within samples. `aq_alpha()` calculates indices; `aq_alpha_plot()` compares a selected index across groups. Consider both richness and evenness metrics and specify the statistical test in figure captions. Inspect sequencing depth and the effect of any rarefaction or normalization before interpreting richness.

``` r
alpha <- aq_alpha(dat, index = "all", group = "Group")
print(alpha)
p_alpha <- aq_alpha_plot(alpha, index = "Shannon", group = "Group",
                         test = "kruskal", p_adjust = "BH")
print(p_alpha)
aq_save(p_alpha, "figures/06_alpha_shannon.png", width = 7, height = 5)
```

**Interpretation and checks.** Report the index, sample sizes, test, multiple-testing correction, and whether sequencing depth was standardized.

`![6. Alpha diversity](figures/06_alpha_shannon.png)`

## 7. Beta diversity and ordination

Beta diversity assesses between-sample differences. A Bray--Curtis distance matrix with PCoA or NMDS is commonly used for community composition. The function also supports transformations and permutation-based testing. Interpret ordination as a representation of distance relationships, not a direct proof of treatment causation.

``` r
beta <- aq_beta(dat, method = "bray", ordination = "PCoA",
                group = "Group", permutations = 999)
print(beta)
p_beta <- aq_beta_plot(beta, color = "Group", ellipse = TRUE)
print(p_beta)
aq_save(p_beta, "figures/07_beta_pcoa.png", width = 7, height = 6)
```

**Interpretation and checks.** Check distance choice, explained variation (for PCoA), sample dispersion, and any PERMANOVA output before making claims about group differences.

`![7. Beta diversity and ordination](figures/07_beta_pcoa.png)`

## 8. Beta-diversity decomposition

Decompose presence/absence beta diversity into turnover and nestedness-related components where scientifically justified. `aq_beta_decomp()` offers Sørensen or Jaccard families. This is distinct from abundance-weighted Bray--Curtis ordination.

``` r
bd <- aq_beta_decomp(dat, group = "Group", method = "sorensen")
print(bd)
p_bd <- aq_beta_decomp_plot(bd)
print(p_bd)
aq_save(p_bd, "figures/08_beta_decomposition.png")
```

**Interpretation and checks.** Explain whether data were binarized and report the selected dissimilarity family.

`![8. Beta-diversity decomposition](figures/08_beta_decomposition.png)`

## 9. Shared taxa: Venn and UpSet

Venn plots suit a small number of groups; UpSet plots scale better when there are more intersections. A taxon counted as present must satisfy the chosen prevalence and abundance thresholds. Distinguish taxon presence from relative abundance.

``` r
p_venn <- aq_venn(dat, group = "Group", level = "Genus")
print(p_venn)
p_upset <- aq_upset(dat, group = "Group", level = "Genus", top = 20)
print(p_upset)
```

**Interpretation and checks.** State how presence was defined. Save the returned figure with `aq_save()` or `ggsave()` if it is a ggplot object.

`![9. Shared taxa: Venn and UpSet](figures/09_shared_taxa_upset.png)`

## 10. Environmental comparisons

Compare environmental variables among treatment groups. `aq_env()` supports Kruskal--Wallis or ANOVA and optional post-hoc testing. Confirm units, missingness, distribution, and independence of samples. Avoid treating all variables as independent when they are strongly correlated.

``` r
env_result <- aq_env(dat, group = "Group",
                     variables = c("Temperature", "Salinity", "DO"),
                     test = "kruskal", posthoc = "both")
print(env_result)
p_env <- aq_env_plot(env_result)
print(p_env)
```

**Interpretation and checks.** Report variable units, omnibus test, pairwise adjustment, and group sample sizes.

`![10. Environmental comparisons](figures/10_environment_group_comparison.png)`

## 11. Environmental correlation

Examine correlations among environmental measurements, with Spearman correlation as a robust default for monotonic associations. Correlation does not imply causation. Consider multicollinearity when choosing predictors for constrained ordination.

``` r
ec <- aq_env_cor(dat, variables = c("Temperature", "Salinity",
                                     "DO", "NO3", "NH4"),
                 method = "spearman", p_adjust = "BH")
print(ec)
p_ec <- aq_env_cor_plot(ec)
print(p_ec)
```

**Interpretation and checks.** State the correlation method and whether significance marks reflect adjusted p-values.

`![11. Environmental correlation](figures/11_environment_correlation.png)`

## 12. Environment--microbe correlation

Associate selected environmental variables with taxonomic abundances. Limit the taxonomic level and number of taxa to make the result interpretable. Adjust for multiple testing, and note that compositional data can induce correlations.

``` r
em <- aq_env_microbe_cor(dat,
  env_variables = c("Temperature", "Salinity", "DO"),
  level = "Genus", abundance = "relative",
  method = "spearman", top = 20, p_adjust = "BH")
print(em)
p_em <- aq_env_microbe_cor_plot(em)
print(p_em)
```

**Interpretation and checks.** Check taxon filtering, prevalence, p-value adjustment, and confounding by treatment or sampling location.

`![12. Environment–microbe correlation](figures/12_environment_microbe_heatmap.png)`

## 13. Mantel analysis

A Mantel test compares two distance matrices, typically community dissimilarity and environmental distance. Use it as an exploratory matrix association rather than evidence of mechanism. Repeated sampling, spatial structure, and small sample size can complicate permutation inference.

``` r
mt <- aq_mantel(dat, group = "Group",
                env_variables = c("Temperature", "Salinity", "DO"),
                community_method = "bray", env_method = "euclidean",
                permutations = 999)
print(mt)
p_mt <- aq_mantel_plot(mt)
print(p_mt)
```

**Interpretation and checks.** Describe how each distance matrix was constructed and the permutation scheme.

`![13. Mantel analysis](figures/13_mantel.png)`

## 14. RDA and CCA

RDA and CCA relate multivariate community patterns to explanatory environmental variables. RDA generally fits linear response assumptions; CCA is based on unimodal species response assumptions. Do not choose solely by which plot looks more separated. Check multicollinearity, transformation, permutation tests, and constrained variation.

``` r
rda <- aq_rda_cca(dat, method = "RDA",
  env_variables = c("Temperature", "Salinity", "DO"),
  group = "Group", transform = "hellinger",
  permutations = 999)
print(rda)
p_rda <- aq_rda_cca_plot(rda, show_environment = TRUE,
                         show_ellipse = TRUE)
print(p_rda)
```

**Interpretation and checks.** Report adjusted explained variance, significance tests, scaling, transformation, and predictor selection method.

`![14. RDA and CCA](figures/14_rda_biplot.png)`

## 15. Variation partitioning analysis

VPA partitions explained community variation among sets of predictors. The `groups` argument defines environmental variable groups; its precise accepted structure should be checked with `?aq_vpa` in the installed package before adapting this example. Some fractions are shared or can be negative after adjustment; these are not simple causal percentages.

``` r
# Inspect the installed function documentation first:
?aq_vpa
?aq_vpa_plot

# Example: adapt the named predictor groups to your dataset
vpa_groups <- list(
  Physical = c("Depth", "Temperature", "Salinity"),
  Nutrients = c("PO4", "NO2", "NO3", "NH4")
)
vpa <- aq_vpa(dat, groups = vpa_groups, permutations = 999)
print(vpa)
p_vpa <- aq_vpa_plot(vpa)
print(p_vpa)
```

**Interpretation and checks.** Confirm the expected `groups` structure and the meaning of adjusted R-squared fractions against the installed function help.

`![15. Variation partitioning analysis](figures/15_variation_partitioning.png)`

## 16. LEfSe differential biomarkers

LEfSe screens for taxa with group-associated differences and reports an LDA-based effect-size ranking. Treat this as a discovery analysis; report preprocessing, statistical thresholds, and taxonomic resolution. Be mindful of small group sizes and compositional effects.

``` r
lefse <- aq_lefse(dat, group = "Group",
                  min_total_abundance = 10, alpha = 0.05)
print(lefse)
p_lefse <- aq_lefse_plot(lefse, type = "lda",
                        threshold = 2, top_n = 20)
print(p_lefse)
# Alternative if supported by your installed version:
# p_clade <- aq_lefse_plot(lefse, type = "cladogram")
```

**Interpretation and checks.** Specify the LDA threshold and whether p-values were adjusted. Validate biological conclusions independently.

`![16. LEfSe differential biomarkers](figures/16_lefse_lda.png)`

## 17. Neutral community model (NCM)

The Sloan neutral community model relates mean relative abundance to taxon occurrence frequency. AqueCo can fit the full community or independent group models. Report the fit statistic, `Nm`, and any inferred migration parameter with its definition; do not interpret R² as the percentage of ecological assembly driven by neutrality.

``` r
ncm_all <- aq_ncm(dat)
print(ncm_all$summary)

ncm_group <- aq_ncm(dat, group = "Group")
print(ncm_group$summary)

p_ncm <- aq_ncm_plot(ncm_group, facet = TRUE,
                     show_ci = TRUE, show_class = TRUE)
print(p_ncm)
aq_save(p_ncm, "figures/17_ncm_groups.png",
        width = 11, height = 5, dpi = 300)

aq_ncm_export(ncm_group, file = "results/ncm")
```

**Interpretation and checks.** Above/Neutral/Below refer to deviations from model predictions and interval bounds; they are not direct experimental classifications of selection mechanisms.

`![17. Neutral community model (NCM)](figures/17_ncm_groups.png)`

## 18. Null models and community assembly

Null-model analyses require particular attention to phylogenetic input, randomization assumptions, reproducible seeds, and sample count. The package exports `aq_null()`, `aq_beta_nti()`, `aq_beta_nri()`, `aq_rcbray()`, and `aq_assembly()`. Read their individual help pages before combining outputs, because the assembly classification depends on the specific null-model metrics and cutoffs.

``` r
# Read the help for the exact version installed:
?aq_null
?aq_beta_nti
?aq_rcbray
?aq_assembly

# A tree is needed for phylogenetic null-model metrics.
tree <- ape::read.tree(paths["otus.tree"])
dat_phylo <- aq_import(otu, taxonomy, metadata, env, tree = tree)
null_result <- aq_null(dat_phylo, group = "Group", seed = 123)
print(null_result)
```

**Interpretation and checks.** Do not assign deterministic/stochastic process percentages until the metric definitions and threshold conventions have been verified. The exact call chain for the betaNTI/RCbray assembly classification is documented in the function reference below.

`![18. Null models and community assembly](figures/18_assembly_processes.png)`

## 19. Co-occurrence networks

Correlation-based co-occurrence networks are exploratory associations, not direct observations of microbial interactions. Network inference is sensitive to sample size, abundance filtering, correlation threshold, and multiple-testing correction. The bundled example contains six samples per group, while the `aq_network()` defaults to `min_samples = 10`; therefore **per-group networks cannot be assumed to run with the default settings**. Do not silently reduce the threshold just to produce a figure.

``` r
?aq_network
?aq_net_plot

# For adequately sized real datasets:
# net <- aq_network(dat, group = "Group",
#                   method = "spearman", min_samples = 10)
# p_net <- aq_net_plot(net, layout = "fr",
#                      node_color = "Phylum", node_size = "Degree")
# print(p_net)

# Additional available functions:
# aq_net_topology(), aq_net_node(), aq_net_module(),
# aq_net_zp(), aq_net_keystone(), aq_net_compare(),
# aq_net_compare_plot(), aq_net_export()
```

**Interpretation and checks.** Use sufficiently replicated datasets; describe edges as statistical associations and report network construction thresholds.

`![19. Co-occurrence networks](figures/19_network.png)`

## 20. Distance--decay relationships

Distance--decay analysis examines whether community similarity declines as geographic or environmental separation increases. The example metadata contain lowercase `latitude` and `longitude`, while `aq_ddr()` defaults to uppercase `Latitude` and `Longitude`; pass the column names explicitly.

``` r
ddr <- aq_ddr(dat, distance = "geographic",
              scope = "overall", lon = "longitude",
              lat = "latitude", permutations = 999)
print(ddr)
p_ddr <- aq_ddr_plot(ddr, show_ci = TRUE, show_points = TRUE)
print(p_ddr)
aq_ddr_export(ddr, file = "results/ddr")
```

**Interpretation and checks.** Pairwise comparisons are not independent observations. Interpret model p-values and uncertainty using the package's permutation approach.

`![20. Distance–decay relationships](figures/20_distance_decay.png)` \## 21. Publication-ready figures and exports

AqueCo includes `aq_save()` for exporting figures. For ggplot-compatible figures, `ggplot2::ggsave()` is also available. A common target is 300 dpi PNG for online documentation and 600 dpi TIFF for journal submission, subject to the journal's own requirements.

``` r
# Example: PNG
aq_save(p_ncm, "figures/17_ncm_groups.png",
        width = 11, height = 5, dpi = 300)

# Example: TIFF using ggplot2
ggplot2::ggsave("figures/17_ncm_groups.tiff",
                plot = p_ncm, width = 11, height = 5,
                units = "in", dpi = 600, compression = "lzw")
```

**Avoid publishing generated example figures without checking** that they reflect the actual source data, parameters, and package version. Keep axes and legends in English for consistency with the tutorial.

## 22. Reproducibility and interpretation cautions

-   Record the AqueCo version, R version, operating system, and package versions with `sessionInfo()`.
-   Keep the raw abundance table unchanged and document any filtering, normalization, and transformations.
-   Set seeds for stochastic procedures, but recognize that numerical results can differ across dependency versions.
-   Report sample sizes, multiple-testing correction, confidence intervals, and permutation counts.
-   Avoid equating model fit, correlation, or network edges with causal biological mechanisms.
-   Distinguish exploratory analysis from confirmatory statistical tests.
-   Store both numerical results and the code that produced every figure.

``` r
capture.output(sessionInfo(), file = "results/session_info.txt")
write.csv(metadata, "results/example_metadata_used.csv")
# Record the source package commit or release tag in your analysis notes.
```

## 23. Troubleshooting and FAQ

**Q: `there is no package called ...`**\
A: Install the specific optional dependency required by that analysis. Some dependencies are hosted outside CRAN; consult their official installation documentation.

**Q: `object 'Group' not found`**\
A: Confirm `metadata$Group` exists and sample IDs align with the abundance table.

**Q: `subscript out of bounds` or empty plot**\
A: Inspect object structure, taxonomic rank names, filters, and whether any taxa remain after filtering.

**Q: RDA, VPA, or Mantel fails with missing environmental variables**\
A: Check exact variable names and ensure numerical columns have no nonnumeric text or unexpected missing values.

**Q: NCM group model fails**\
A: Check number of samples per group, zero-abundance taxa, and model convergence.

**Q: Network analysis fails for the bundled data**\
A: The example has only six samples per group; the network default is `min_samples = 10`. Use a dataset with sufficient group replication.

**Q: A package installs on Windows but fails in GitHub Actions**\
A: Cross-platform dependency resolution differs. CI failures during dependency installation are not evidence that an AqueCo statistical function failed, but they still need resolution before claiming cross-platform support.

**Q: Can I manually `library()` every dependency?**\
A: No need. Load `aqueco`; install optional packages only when the relevant function requires them.

## 24. Function signatures and further help

The following signatures describe the R interface. Consult the installed help pages for detailed parameter descriptions.

### `aq_alpha`

``` r
aq_alpha(data, index = "all", group = NULL)
```

### `aq_alpha_export`

``` r
aq_alpha_export(x, file = "alpha_diversity.csv")
```

### `aq_alpha_plot`

``` r
aq_alpha_plot(
  data,
  index = "Shannon",
  group,
  facet = NULL,
  palette = "nature",
  colors = NULL,
  fill = TRUE,
  alpha = 0.7,
  point = TRUE,
  point_size = 1.8,
  test = c("kruskal", "wilcox", "anova", "none"),
  p_adjust = "BH",
  show_p = TRUE,
  theme = "publication"
)
```

### `aq_assembly`

``` r
aq_assembly(betanti, rcbray, group="Group", comparison="within")
```

### `aq_assembly_plot`

``` r
aq_assembly_plot(data, type="stacked", palette="publication")
```

### `aq_beta`

``` r
aq_beta(
  data,
  method = "bray",
  ordination = c("NMDS", "PCoA"),
  group = NULL,
  permutations = 999,
  transform = c("none", "hellinger", "log", "relative"),
  k = 2,
  trymax = 100,
  binary = FALSE,
  formula = NULL
)
```

### `aq_beta_decomp`

``` r
aq_beta_decomp(data, group, method = c("sorensen", "jaccard"), prevalence = 0)
```

### `aq_beta_decomp_plot`

``` r
aq_beta_decomp_plot(
  data,
  point_size = 1.8,
  point_alpha = 0.3,
  show_mean = TRUE,
  mean_size = 4,
  palette = "nature",
  colors = NULL,
  theme = "publication"
)
```

### `aq_beta_nri`

``` r
aq_beta_nri(data, runs=500, abundance.weighted=TRUE, null.model="taxa.labels",
  seed=data$seed, workers=1)
```

### `aq_beta_nti`

``` r
aq_beta_nti(data, runs=500, abundance.weighted=TRUE, null.model="taxa.labels",
  seed=data$seed, workers=1)
```

### `aq_beta_plot`

``` r
aq_beta_plot(
  data,
  method = NULL,
  color = NULL,
  shape = NULL,
  size = 3,
  point_alpha = 0.85,
  palette = "nature",
  colors = NULL,
  centroid = FALSE,
  ellipse = FALSE,
  ellipse_level = 0.95,
  label = FALSE,
  marginal = FALSE,
  test = c("kruskal", "wilcox", "none"),
  theme = "publication"
)
```

### `aq_check`

``` r
aq_check(x)
```

### `aq_comp`

``` r
aq_comp(
  data,
  type = c("bar", "heatmap", "bubble", "venn"),
  level = "Genus",
  summary = c("sample", "mean"),
  group = NULL,
  facet = NULL,
  abundance = "relative",
  top = NULL,
  other = FALSE,
  palette = "nature",
  colors = NULL,
  position = c("stack", "fill"),
  theme = "publication",
  facet_scales = c("free_x", "fixed", "free", "free_y"),
  x_angle = 90,
  x_size = 8,
  x_labels = TRUE,
  heatmap_scale = c("none", "row_z"),
  heatmap_colors = c("#3C5488", "#F7F7F7", "#E64B35"),
  cluster_samples = FALSE,
  cluster_taxa = FALSE,
  bubble_color = c("taxon", "group", "abundance"),
  bubble_size_range = c(1.5, 9),
  alpha = 0.85,
  show_values = FALSE,
  prevalence = 0,
  min_abundance = 0
)
```

### `aq_data`

``` r
aq_data(otu, taxonomy = NULL, metadata = NULL, env = NULL, tree = NULL)
```

### `aq_ddr`

``` r
aq_ddr(data, distance=c("geographic","environmental"), group=NULL, groups=NULL,
  scope=c("overall","group","both"), lon="Longitude", lat="Latitude",
  env_variables=NULL, standardize=TRUE, permutations=999, seed=123)
```

### `aq_ddr_export`

``` r
aq_ddr_export(data, prefix = "DDR")
```

### `aq_ddr_plot`

``` r
aq_ddr_plot(data, distance = NULL, groups = NULL, compare = TRUE,
  show_ci = TRUE, show_points = TRUE)
```

### `aq_env`

``` r
aq_env(
  data,
  group,
  variables = NULL,
  test = c("kruskal", "anova", "none"),
  posthoc = c("both", "dunn", "wilcox", "none"),
  p_adjust = "BH"
)
```

### `aq_env_cor`

``` r
aq_env_cor(
  data,
  variables = NULL,
  method = c("spearman", "pearson", "kendall"),
  group = NULL,
  p_adjust = "BH",
  use = c("pairwise.complete.obs", "complete.obs")
)
```

### `aq_env_cor_plot`

``` r
aq_env_cor_plot(
  data,
  show_value = TRUE,
  show_sig = TRUE,
  label_size = 3,
  low = "#3C5488",
  mid = "#F7F7F7",
  high = "#E64B35",
  theme = "publication"
)
```

### `aq_env_export`

``` r
aq_env_export(x, file = "environment")
```

### `aq_env_microbe_cor`

``` r
aq_env_microbe_cor(
  data,
  env_variables = NULL,
  level = "Genus",
  abundance = c("relative", "count"),
  method = c("spearman", "pearson", "kendall"),
  group = NULL,
  prevalence = 0.1,
  min_abundance = 0,
  top = NULL,
  p_adjust = "BH",
  use = c("pairwise.complete.obs", "complete.obs")
)
```

### `aq_env_microbe_cor_plot`

``` r
aq_env_microbe_cor_plot(
  data,
  show_value = TRUE,
  show_sig = TRUE,
  only_significant = FALSE,
  p_cutoff = 0.05,
  label_size = 3,
  low = "#3C5488",
  mid = "#F7F7F7",
  high = "#E64B35",
  theme = "publication"
)
```

### `aq_env_plot`

``` r
aq_env_plot(
  data,
  type = c("boxplot", "bar"),
  variables = NULL,
  facet = TRUE,
  facet_scales = "free_y",
  bar_error = c("SE", "SD", "CI"),
  point = TRUE,
  point_size = 1.8,
  alpha = 0.75,
  palette = "nature",
  colors = NULL,
  show_p = TRUE,
  show_sig = TRUE,
  pairwise_label = FALSE,
  pairwise_method = c("dunn", "wilcox"),
  pairwise_label_type = c("p", "signif"),
  theme = "publication"
)
```

### `aq_import`

``` r
aq_import(otu, taxonomy = NULL, metadata = NULL, env = NULL, tree = NULL)
```

### `aq_lefse`

``` r
aq_lefse(data, group, min_total_abundance = 10, alpha = 0.05,
  p_adjust_method = "none", ...)
```

### `aq_lefse_export`

``` r
aq_lefse_export(data, file = "LEfSe_results.csv")
```

### `aq_lefse_plot`

``` r
aq_lefse_plot(data, type=c("lda","cladogram"), threshold=2, group_order=NULL,
  colors=NULL, top_n=NULL, top_n_per_group=NULL, tax_level=NULL, short_labels=TRUE,
  ...)
```

### `aq_mantel`

``` r
aq_mantel(
  data,
  group,
  env_variables = NULL,
  level = NULL,
  abundance = c("relative", "count"),
  community_method = "bray",
  env_method = "euclidean",
  permutations = 999,
  p_adjust = "BH",
  prevalence = 0.1,
  min_abundance = 0,
  cor_method = "pearson"
)
```

### `aq_mantel_plot`

``` r
aq_mantel_plot(
  data,
  cor_show_sig = TRUE,
  cor_p_cutoff = 0.05,
  mantel_p_breaks = c(0.01, 0.05),
  mantel_p_labels = c("< 0.01", "0.01 – 0.05", ">= 0.05"),
  mantel_r_breaks = c(0.2, 0.3),
  show_mantel_label = FALSE,
  show_group_labels = TRUE,
  group_label_size = 3.8,
  low = "#3C80B8",
  mid = "#F7F7F7",
  high = "#F04438",
  theme = "publication",
  x_label_angle = 90,
  x_label_size = 10
)
```

### `aq_ncm`

``` r
aq_ncm(
  data,
  group = NULL,
  groups = NULL,
  level = NULL,
  min_prevalence = 0,
  min_abundance = 0,
  N = NULL
)
```

### `aq_ncm_export`

``` r
aq_ncm_export(data, file = "NCM_results")
```

### `aq_ncm_plot`

``` r
aq_ncm_plot(
  data,
  facet = TRUE,
  show_ci = TRUE,
  show_class = TRUE,
  point_size = 2,
  point_alpha = 0.65,
  palette = c(Above = "#D95F5F", Neutral = "#8A8A8A", Below = "#4C91C6"),
  theme = "publication"
)
```

### `aq_net_compare`

``` r
aq_net_compare(data)
```

### `aq_net_compare_plot`

``` r
aq_net_compare_plot(data, metric="Average_degree")
```

### `aq_net_export`

``` r
aq_net_export(data, file="AqueCo_Network")
```

### `aq_net_keystone`

``` r
aq_net_keystone(data)
```

### `aq_net_module`

``` r
aq_net_module(data, seed=123)
```

### `aq_net_node`

``` r
aq_net_node(data)
```

### `aq_net_plot`

``` r
aq_net_plot(data, layout="fr", node_color="Phylum", node_size="Degree", top_n=10,
  edge_color="sign", show_legend=TRUE, remove_isolates=FALSE, seed=123)
```

### `aq_net_topology`

``` r
aq_net_topology(data)
```

### `aq_net_zp`

``` r
aq_net_zp(data, modules=NULL)
```

### `aq_net_zp_plot`

``` r
aq_net_zp_plot(data)
```

### `aq_network`

``` r
aq_network(data, group="Group", groups=NULL, method="spearman",
  min_abundance=0.0005, min_prevalence=0.3, cor_cutoff=0.6, p_cutoff=0.05,
  p_adjust="BH", min_samples=10)
```

### `aq_null`

``` r
aq_null(data, filter_thres=0.0005, group="Group", seed=123, tree=NULL, cache=FALSE)
```

### `aq_null_distance`

``` r
aq_null_distance(data, group="Group", comparison="all")
```

### `aq_null_export`

``` r
aq_null_export(data, file="AqueCo_Null")
```

### `aq_null_plot`

``` r
aq_null_plot(data, type="boxplot", group="Group", add="mean", threshold=NULL,
  test=NULL, cluster=FALSE)
```

### `aq_null_test`

``` r
aq_null_test(data, group="Group")
```

### `aq_pal`

``` r
aq_pal(name = "nature", n = 8, type = c("discrete", "continuous"))
```

### `aq_pal_list`

``` r
aq_pal_list()
```

### `aq_pal_show`

``` r
aq_pal_show(name = "nature", n = 8)
```

### `aq_rcbray`

``` r
aq_rcbray(data, runs=1000, seed=data$seed, workers=1)
```

### `aq_rda_cca`

``` r
aq_rda_cca(
  data,
  method = c("RDA", "CCA"),
  env_variables = NULL,
  group = NULL,
  level = NULL,
  abundance = c("count", "relative"),
  transform = NULL,
  select = "forward",
  permutations = 999,
  p_cutoff = 0.05,
  prevalence = 0,
  min_abundance = 0,
  scaling = 2,
  mode = "publication",
  tests = c("global", "term", "axis")
)
```

### `aq_rda_cca_plot`

``` r
aq_rda_cca_plot(
  data,
  show_environment = TRUE,
  show_species = FALSE,
  show_ellipse = FALSE,
  ellipse_level = 0.95,
  point_size = 3,
  point_alpha = 0.85,
  label_samples = FALSE,
  palette = "nature",
  colors = NULL,
  arrow_multiplier = 1,
  theme = "publication"
)
```

### `aq_save`

``` r
aq_save(plot, filename, width = 8, height = 6, dpi = 600)
```

### `aq_sets_export`

``` r
aq_sets_export(x, file = "aq_intersections.csv")
```

### `aq_taxa`

``` r
aq_taxa(
  data,
  level = "Genus",
  abundance = c("count", "relative"),
  unclassified = c("keep", "drop")
)
```

### `aq_theme_set`

``` r
aq_theme_set(style = "publication", base_size = 12, legend_position = "right")
```

### `aq_upset`

``` r
aq_upset(
  data,
  group,
  level = "Genus",
  prevalence = 0,
  min_abundance = 0,
  top = 20
)
```

### `aq_venn`

``` r
aq_venn(
  data,
  group,
  level = "Genus",
  prevalence = 0,
  min_abundance = 0,
  palette = "nature"
)
```

### `aq_vpa`

``` r
aq_vpa(
  data,
  groups,
  include_space = FALSE,
  latitude = "latitude",
  longitude = "longitude",
  spatial_name = "Space",
  env_transform = c("scale", "none", "log1p_scale", "log10_scale"),
  community_transform = "hellinger",
  min_prevalence = 0,
  min_abundance = 0,
  permutations = 999,
  spatial_autocor = "positive"
)
```

### `aq_vpa_plot`

``` r
aq_vpa_plot(
  data,
  cutoff = 0,
  digits = 2,
  alpha = 0.35,
  colors = NULL,
  cex = 1,
  ...
)
```

### `print.aq_vpa`

``` r
\method{print}{aq_vpa}(x, ...)
```

### `theme_aq`

``` r
theme_aq(
  style = c("publication", "bw", "classic", "minimal", "nature"),
  base_size = 12,
  legend_position = "right"
)
```

### `aq_gui`

``` r
aq_gui(data = NULL, example = FALSE,
       module = c("data", "comp", "alpha", "beta", "decomp", "env",
                  "envcor", "microcor", "mantel", "rda", "vpa", "ncm",
                  "lefse", "network", "null", "ddr"),
       viewer = c("auto", "dialog", "pane", "browser"))
```

### `aq_project_save` and `aq_project_load`

``` r
aq_project_save(project, file)
aq_project_load(file)
```

## 25. Figure plan and Markdown insertion checklist

Use the following directory convention to organize figures and any separate figure checklist. All images should be generated with **AqueCo** from your own fixed example dataset or an explicitly identified, adequately replicated study dataset. No images from the reference tutorial should be copied into AqueCo documentation.

### Figure directory convention

``` text
docs/
  AqueCo_Complete_User_Guide.md
  AqueCo_Figure_Checklist.md
  figures/
    05_composition_phylum.png
    06_alpha_shannon.png
    ...
```

To insert a plot into a Markdown file located in `docs/`, use:

``` markdown
![Group-wise neutral community model](figures/17_ncm_groups.png)
```

The example image links are **placeholders** until you export the corresponding plots. Broken image links are expected before the `figures/` directory is populated.

------------------------------------------------------------------------

## 26. AqueCo Studio: graphical user guide

AqueCo Studio is the local Shiny interface to AqueCo's analysis functions. It provides 16 horizontal tabs, interactive figure controls, result export, R scripts and project snapshots. The command-line workflows in Sections 3--24 remain available.

### 26.1 Installation and launch

``` r
install.packages("shiny")
library(aqueco)
aq_gui(example = TRUE)
```

RStudio integration is optional (`install.packages("rstudioapi")`). Use `aq_gui(example = TRUE, viewer = "browser")` for a browser window, or `aq_gui(data = dat, module = "alpha")` to start from an existing imported object. `viewer` accepts `"auto"`, `"dialog"`, `"pane"` and `"browser"`.

### 26.2 Import data

In **Data**, choose one of three routes:

1.  **Load bundled example**: load the 18-sample demonstration dataset.
2.  **Import CSV**: select OTU / ASV counts, optional taxonomy, metadata, environment and Newick tree files; click **Import CSV**.
3.  **R workspace**: click **Refresh objects**, choose **Existing aq_data** or **Separate R objects**, select the objects and click **Load R objects**.

Use taxa-by-sample counts and matching identifiers as described in Section 3. Inspect diagnostics and the metadata preview before analysis. Install `ape` to read Newick trees.

### 26.3 Analysis tabs and controls

Select a horizontal tab, set the analysis parameters, and click **Run analysis** (or **Calculate indices** for Alpha diversity). The following table links the GUI to the corresponding detailed command-line chapter.

  ----------------------------------------------------------------------------------------------------------------------------------------
  Tab                     Main controls and workflow                                                               Chapter
  ----------------------- ---------------------------------------------------------------------------------------- -----------------------
  Data                    Import, workspace objects, validation                                                    3--4

  Composition             Rank, bar/heatmap/bubble, sample/mean, group, top taxa, abundance, palette               5

  Alpha diversity         Group, index, overall test, points, palette                                              6

  Beta diversity          Group, PCoA/NMDS, distance, transformation, permutations, ellipse                        7

  Beta decomposition      Group, Sørensen/Jaccard, prevalence, group means                                         8

  Environment             Group, variables, overall/post-hoc tests, boxplot/bar                                    10

  Env correlation         Optional stratification, variables, correlation method, significance                     11

  Microbe--environment    Rank, variables, abundance, prevalence, top taxa, correlation                            12

  Mantel                  Group, variables, rank, distance, correlation, permutations                              13

  RDA / CCA               Method, variables, rank, selection, permutations, species scores                         14

  VPA                     Two to four explanatory sets including optional space, transformation, cutoff, opacity   15

  NCM                     Optional group, rank, prevalence, abundance, confidence interval                         17

  LEfSe                   Group, abundance threshold, alpha, P adjustment, LDA/cladogram                           16

  Network                 Pooled/grouped analysis, filtering, correlation/P thresholds, network/Zi-Pi/topology     19

  Null model              RCbray/betaNTI/betaNRI/Assembly, randomizations, filtering, seed                         18

  Distance decay          Environmental/geographic distance, variables or coordinates, scope, permutations         20
  ----------------------------------------------------------------------------------------------------------------------------------------

Venn and UpSet remain available through the R interface (Section 9). Optional dependencies are needed for specialized modules: `betapart` and `ggtern` for decomposition, `linkET` for Mantel plots, `adespatial` for spatial VPA, `microeco` for LEfSe, `igraph` for networks, `ape` and `picante` for phylogenetic metrics, and `geosphere` for geographic distances.

For VPA, select distinct variables across two to four explanatory sets; an optional spatial set counts toward this total. For networks, the default minimum is ten samples per network: the six samples per group in the example are not sufficient for the default grouped analysis. Pooled analysis is available but answers a different question. For phylogenetic null metrics and assembly, load a matching tree. Long calculations run synchronously; wait for completion.

### 26.4 Worked example: Shannon diversity

1.  Launch `aq_gui(example = TRUE)`.
2.  Select **Alpha diversity**.
3.  Set **Group** to `Group`, **Index** to `Shannon`, and **Overall test** to `kruskal`.
4.  Click **Calculate indices**.
5.  Inspect the figure and overall test table.
6.  Expand **Advanced figure editor** and enter `Treatment` as X axis title and `Shannon diversity` as Y axis title.
7.  Export a PDF or PNG and save the index CSV and R script.

Changing advanced title settings is designed to redraw the figure without recalculating diversity. Clear the text to restore the original label. Composition-specific settings require another Run; other statistical settings generally require Run as well.

### 26.5 Advanced figure editor

  ------------------------------------------------------------------------------------------
  Control                                    Usage
  ------------------------------------------ -----------------------------------------------
  Width / Height / Units                     Physical export size in inch, cm or mm

  DPI (PNG)                                  Raster resolution; also used for TIFF

  Title / X axis title / Y axis title        Enter custom text; blank restores original

  Apply typography and background settings   Explicitly apply the displayed theme settings

  Font family / Font size                    sans, serif or mono; text size

  Bold titles / X label angle                Title weight and X tick label rotation

  Legend                                     Original, right, left, top, bottom or none

  Show grid / Background color               Grid visibility and background color

  Named discrete colors                      `KO=#4DBBD5, OE=#E64B35, WT=#00A087`
  ------------------------------------------------------------------------------------------

The shared editor applies to ggplot objects. Named colors apply only to existing discrete color/fill scales and must match the scale labels. VPA uses base graphics and its own palette and opacity settings; specialized plots may not respond to every shared control.

Use PNG or TIFF for raster output and PDF or SVG for vector output where supported by the graphics device. Raster exports exceeding 50 million pixels are rejected. For example, 8 × 6 inches at 600 DPI is 28.8 million pixels.

### 26.6 Results and reproducible scripts

Most analysis tabs contain **Plot**, **Results**, and **R code** sub-tabs. Choose a result table and use **Full CSV** to export it; previews are limited to 100 rows. Composition and Alpha diversity have their own inline result and export controls. Composition CSV contains the full aggregated taxon matrix; Alpha CSV contains calculated indices.

Generated R scripts record analysis calls but may require the original CSV paths or workspace objects. Advanced editor styles and export dimensions are not fully included in these scripts. Preserve the data and document any additional figure edits.

### 26.7 Save and restore projects

Click **Save project** to download an `.aqproject` file. It stores imported data, input settings, cached results and package version. Use **Open trusted project** to restore a snapshot, then verify restored controls and results before continuing.

``` r
project <- aq_project_load("AqueCo.aqproject")
dat <- project$data
names(project$results)
aq_project_save(project, "MyResearch.aqproject")
```

Projects use RDS serialization. Open only trusted files and retain original data and scripts separately. Cross-version restoration is not guaranteed.

### 26.8 Troubleshooting Studio

  ---------------------------------------------------------------------------------------------------------
  Symptom                             Action
  ----------------------------------- ---------------------------------------------------------------------
  Studio does not start               Install shiny; restart R; try viewer = "browser"

  No plot                             Load data, select valid controls and run the analysis

  Title does not change               Check whether the plot is a ggplot object; clear/re-enter the label

  Colors do not change                Check exact discrete scale labels and valid R color names

  Missing dependency                  Install the package required by the selected module

  Network sample error                Use an adequately replicated dataset or consider pooled analysis

  Null model tree error               Import a matching Newick tree

  Project restoration incomplete      Verify controls and rerun the affected analysis

  Export fails                        Reduce dimensions/DPI or check graphics device support
  ---------------------------------------------------------------------------------------------------------

Studio is intended for interactive individual analyses, not batch automation or automatic research-report generation. The final feature scope does not imply that all runtime combinations or statistical assumptions have been independently validated.
