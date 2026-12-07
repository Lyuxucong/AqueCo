## 26. AqueCo Studio: graphical user guide

AqueCo Studio is the local Shiny interface to AqueCo's analysis functions. It provides 16 horizontal tabs, interactive figure controls, result export, R scripts and project snapshots. The command-line workflows in Sections 3–24 remain available.

### 26.1 Installation and launch

```r
install.packages("shiny")
library(aqueco)
aq_gui(example = TRUE)
```

RStudio integration is optional (`install.packages("rstudioapi")`). Use `aq_gui(example = TRUE, viewer = "browser")` for a browser window, or `aq_gui(data = dat, module = "alpha")` to start from an existing imported object. `viewer` accepts `"auto"`, `"dialog"`, `"pane"` and `"browser"`.

### 26.2 Import data

In **Data**, choose one of three routes:

1. **Load bundled example**: load the 18-sample demonstration dataset.
2. **Import CSV**: select OTU / ASV counts, optional taxonomy, metadata, environment and Newick tree files; click **Import CSV**.
3. **R workspace**: click **Refresh objects**, choose **Existing aq_data** or **Separate R objects**, select the objects and click **Load R objects**.

Use taxa-by-sample counts and matching identifiers as described in Section 3. Inspect diagnostics and the metadata preview before analysis. Install `ape` to read Newick trees.

### 26.3 Analysis tabs and controls

Select a horizontal tab, set the analysis parameters, and click **Run analysis** (or **Calculate indices** for Alpha diversity). The following table links the GUI to the corresponding detailed command-line chapter.

| Tab | Main controls and workflow | Chapter |
|---|---|---|
| Data | Import, workspace objects, validation | 3–4 |
| Composition | Rank, bar/heatmap/bubble, sample/mean, group, top taxa, abundance, palette | 5 |
| Alpha diversity | Group, index, overall test, points, palette | 6 |
| Beta diversity | Group, PCoA/NMDS, distance, transformation, permutations, ellipse | 7 |
| Beta decomposition | Group, Sørensen/Jaccard, prevalence, group means | 8 |
| Environment | Group, variables, overall/post-hoc tests, boxplot/bar | 10 |
| Env correlation | Optional stratification, variables, correlation method, significance | 11 |
| Microbe–environment | Rank, variables, abundance, prevalence, top taxa, correlation | 12 |
| Mantel | Group, variables, rank, distance, correlation, permutations | 13 |
| RDA / CCA | Method, variables, rank, selection, permutations, species scores | 14 |
| VPA | Two to four explanatory sets including optional space, transformation, cutoff, opacity | 15 |
| NCM | Optional group, rank, prevalence, abundance, confidence interval | 17 |
| LEfSe | Group, abundance threshold, alpha, P adjustment, LDA/cladogram | 16 |
| Network | Pooled/grouped analysis, filtering, correlation/P thresholds, network/Zi-Pi/topology | 19 |
| Null model | RCbray/betaNTI/betaNRI/Assembly, randomizations, filtering, seed | 18 |
| Distance decay | Environmental/geographic distance, variables or coordinates, scope, permutations | 20 |

Venn and UpSet remain available through the R interface (Section 9). Optional dependencies are needed for specialized modules: `betapart` and `ggtern` for decomposition, `linkET` for Mantel plots, `adespatial` for spatial VPA, `microeco` for LEfSe, `igraph` for networks, `ape` and `picante` for phylogenetic metrics, and `geosphere` for geographic distances.

For VPA, select distinct variables across two to four explanatory sets; an optional spatial set counts toward this total. For networks, the default minimum is ten samples per network: the six samples per group in the example are not sufficient for the default grouped analysis. Pooled analysis is available but answers a different question. For phylogenetic null metrics and assembly, load a matching tree. Long calculations run synchronously; wait for completion.

### 26.4 Worked example: Shannon diversity

1. Launch `aq_gui(example = TRUE)`.
2. Select **Alpha diversity**.
3. Set **Group** to `Group`, **Index** to `Shannon`, and **Overall test** to `kruskal`.
4. Click **Calculate indices**.
5. Inspect the figure and overall test table.
6. Expand **Advanced figure editor** and enter `Treatment` as X axis title and `Shannon diversity` as Y axis title.
7. Export a PDF or PNG and save the index CSV and R script.

Changing advanced title settings is designed to redraw the figure without recalculating diversity. Clear the text to restore the original label. Composition-specific settings require another Run; other statistical settings generally require Run as well.

### 26.5 Advanced figure editor

| Control | Usage |
|---|---|
| Width / Height / Units | Physical export size in inch, cm or mm |
| DPI (PNG) | Raster resolution; also used for TIFF |
| Title / X axis title / Y axis title | Enter custom text; blank restores original |
| Apply typography and background settings | Explicitly apply the displayed theme settings |
| Font family / Font size | sans, serif or mono; text size |
| Bold titles / X label angle | Title weight and X tick label rotation |
| Legend | Original, right, left, top, bottom or none |
| Show grid / Background color | Grid visibility and background color |
| Named discrete colors | `KO=#4DBBD5, OE=#E64B35, WT=#00A087` |

The shared editor applies to ggplot objects. Named colors apply only to existing discrete color/fill scales and must match the scale labels. VPA uses base graphics and its own palette and opacity settings; specialized plots may not respond to every shared control.

Use PNG or TIFF for raster output and PDF or SVG for vector output where supported by the graphics device. Raster exports exceeding 50 million pixels are rejected. For example, 8 × 6 inches at 600 DPI is 28.8 million pixels.

### 26.6 Results and reproducible scripts

Most analysis tabs contain **Plot**, **Results**, and **R code** sub-tabs. Choose a result table and use **Full CSV** to export it; previews are limited to 100 rows. Composition and Alpha diversity have their own inline result and export controls. Composition CSV contains the full aggregated taxon matrix; Alpha CSV contains calculated indices.

Generated R scripts record analysis calls but may require the original CSV paths or workspace objects. Advanced editor styles and export dimensions are not fully included in these scripts. Preserve the data and document any additional figure edits.

### 26.7 Save and restore projects

Click **Save project** to download an `.aqproject` file. It stores imported data, input settings, cached results and package version. Use **Open trusted project** to restore a snapshot, then verify restored controls and results before continuing.

```r
project <- aq_project_load("AqueCo.aqproject")
dat <- project$data
names(project$results)
aq_project_save(project, "MyResearch.aqproject")
```

Projects use RDS serialization. Open only trusted files and retain original data and scripts separately. Cross-version restoration is not guaranteed.

### 26.8 Troubleshooting Studio

| Symptom | Action |
|---|---|
| Studio does not start | Install shiny; restart R; try viewer = "browser" |
| No plot | Load data, select valid controls and run the analysis |
| Title does not change | Check whether the plot is a ggplot object; clear/re-enter the label |
| Colors do not change | Check exact discrete scale labels and valid R color names |
| Missing dependency | Install the package required by the selected module |
| Network sample error | Use an adequately replicated dataset or consider pooled analysis |
| Null model tree error | Import a matching Newick tree |
| Project restoration incomplete | Verify controls and rerun the affected analysis |
| Export fails | Reduce dimensions/DPI or check graphics device support |

Studio is intended for interactive individual analyses, not batch automation or automatic research-report generation. The final feature scope does not imply that all runtime combinations or statistical assumptions have been independently validated.
