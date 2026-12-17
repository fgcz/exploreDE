# Changelog

## exploreDE 0.99.3

- CRISPR guide counts map every guide to its gene where `gene_name`
  repeats the guide id, as ezRun writes MAGeCK counts without
  annotation. “Per gene (summed)” summed nothing there: Each guide was
  its own gene (p29779, 30,755 guides as 30,755 “genes” instead of
  2,856). The gene is now read from the guide id unless the gene column
  names a gene. Ids whose locus holds transcript ids
  (`Chd9_-_90828565.23-ENSMUST…_ENSMUST…_SEQ`) parse too; the pattern
  missed 108 such guides.
- Boxplots and Heatmaps have a third CRISPR “Feature level”, “Per gene
  (all guides)”: Picking, typing or matching a gene adds each of its
  guides, plotted one by one, as “Search by: Gene Symbol” adds every
  site of a protein.

## exploreDE 0.99.2

- Multi DE links resolve on Windows: Absolute paths with a drive letter
  and backslashes (`C:\Users\...`) are recognised and matched against
  the data roots, as given and normalised, so a root given by its 8.3
  short name (`RUNNER~1`) also matches a link with the long name. `..`
  written with backslashes is refused too. R CMD check failed on Windows
  with two tests in `test-multi_de_links.R`.

## exploreDE 0.99.1

- Bioconductor review
  ([\#271](https://github.com/fgcz/exploreDE/issues/271)):
  - README and vignette install the optional packages with
    `BiocManager::install("exploreDE", dependencies = TRUE)`.
  - The vignette says up front that exploreDE fits no model and runs no
    test, and transforms counts for display only; after each screenshot,
    a sentence says what the demo data shows.
  - The landing page’s “Load your own data” box drops its BETA badge.
  - No deprecation warnings when the app draws its plots: the Boxplots
    bar chart with dots used `aes_string()`, and the mean bars of both
    boxplot tabs and the density lines of the Ordination paired plot
    used `size` for line width (ggplot2), and the Volcano Plots and
    Contrast Scatter tabs set the widget size in
    [`layout()`](https://rdrr.io/r/graphics/layout.html) (plotly). The
    DE table no longer warns that DT ignores its row-selection argument.
  - No other warnings either: The Multi DE bubble plot colours each
    pathway label by its contrast as ggtext markdown (plain labels
    without ggtext), instead of a colour vector that ggplot2 does not
    support. The volcano and MA plots label only the labelled features,
    and draw the fold-change threshold lines only when they lie within
    the axis.
  - [`se_from_h5ad()`](https://fgcz.github.io/exploreDE/reference/se_from_h5ad.md)
    has a runnable example; biocViews include Metabolomics.
- Features are called the same on every tab, by one rule per kind of
  feature (proteomics at protein, peptide and site level, metabolomics):
  - Every plot, picker, hover and download takes a feature’s name from
    one table per dataset, the new `ExploreDataset$feature_labels()`.
    Tabs built their own: Heatmaps and the volcano inverted the
    gene-symbol search lists, the boxplots read the selected contrast’s
    table, and DE QC and Count QC each had their own fallback.
  - A protein is its gene symbol, without one its accession
    (`sp|O75533|SF3B1_HUMAN` reads `O75533`). A protein group is its
    leading accession and the number of further members, `Q86WB0 +1`,
    and so by gene symbol too, `MYH9 +2`. A peptide is
    `GART TVAPMPPAQDHK`: long sequences keep both ends
    (`FVSSSSSGGYGG...AGNEK`) and a modification written as a mass is a
    star (`EGLVVQM*EAR`). A phosphosite is `MAPK3 Y204`, several sites
    of one feature `MAPK3 T202/Y204`, and `P27361_Y204` without a
    symbol. Metabolites take their name. Contaminants and decoys keep
    their marked ids (`Y-FGCZCont00090`, `rev_A4UGR9_Y535`). Genes,
    transcripts and guides are named by their ids, as before.
  - Labels are unique. Features that would share one are told apart by
    the accession: `glnA (A0QND6)`, `TMPO S177 (P42166)`,
    `TAOK3 (Q9H2K8 +1)`. In workunit 355373, 47 proteins shared their
    gene symbol with another (three `glnA`), and heatmap rows, volcano
    labels and the picker could not tell them apart.
  - “Label features by” (Gene Symbol, Protein ID, Feature ID) is one
    setting for the whole app: Changing it on one tab changes it on all,
    and a saved session restores it. Boxplots and the Multi DE boxplot
    have it too. Their facets showed “symbol, id” only once a contrast
    was selected, the id otherwise, and did not follow the setting; a
    phosphosite’s id can run to thousands of characters.
  - Pickers list features by label and find them by any of their names:
    label, feature id, gene symbol, accession, protein id or peptide
    sequence. Text boxes take the same names, also a list of labels, and
    a gene symbol or protein id still adds all its peptides or sites;
    patterns match them too. “Search by: Feature” (was “Feature ID”)
    therefore finds a feature by its gene symbol, as the labels show it;
    “Gene Symbol” and “Protein ID” list whole genes and proteins as
    before.
  - “Search by” opens on Gene Symbol wherever the features have gene
    symbols (proteomics at every level, transcripts), else on Feature
    (genes, Count QC, CRISPR, metabolomics). It opened on Feature. Its
    Gene Symbol and Protein ID lists are built from the label table, so
    the Multi DE tabs list the symbols of every dataset compared;
    `ExploreDataset$proteomics_choices()` is gone.
  - The feature bucket shows its features in the app-wide label mode,
    with the id as tooltip. Changing the mode relabels every tab’s
    bucket in place, keeping each tab’s order and exclusions.
  - Hovering a volcano point shows the label, the feature id and the
    gene, protein, peptide and site. Tables and downloads have a `label`
    column next to the feature id, and `gene_symbol`, `protein`,
    `peptide` and `site` where the table lacks them: the DE table, the
    volcano tables, the heatmap, ratio heatmap, boxplot and
    feature-value downloads, the ordination loadings, and the Multi DE
    table, boxplot and tile downloads. The heatmap downloads had the
    feature id only.
  - Multi DE names the features of linked datasets too, and keeps labels
    unique across the datasets compared: A record carries its dataset’s
    label table. The tile plot and the Multi DE boxplot looked features
    up in the loaded dataset only. The Multi DE table lists the features
    of every contrast; it listed those of the first.
  - A prolfquapp ≥ 2.10 result without contrasts keeps its gene symbols
    and protein ids (read from `rowData$annotation`). Its features were
    named by row name only.
  - `ExploreDataset$feature_display()` is gone (nothing used it);
    `features()$display_name` stays, and `feature_labels()` has the
    unique labels.
- Multi DE takes several `.h5ad` files on gStore, as it takes SUSHI
  result directories:
  - `?data=` can name several datasets, as repeated parameters
    (`?data=a&data=b`) or separated by commas (`?data=a,b`). The first
    opens in the tabs, the contrasts of the others join Multi DE. A
    single `data=` works as before.
  - For proteomics and `.h5ad` datasets, Multi DE’s Data Selection adds
    `.h5ad` files on gStore by path (`p12345/.../file.h5ad`) or by their
    fgcz-sushi or fgcz-gstore link, next to the upload. Manual Import
    takes such links too.
  - Every path or link passes the same checks as other Multi DE links
    (no `..`, under the gStore roots, the user’s project access), and
    the file is then loaded as an upload is.
  - A saved session records these files by their gStore path and
    contrast (`source: link` with `contrast`), and opens them again.
  - The Selected Datasets table lists every dataset; it showed only the
    first 10.
- Multi DE with many contrasts (e.g. four `.h5ad` files with nine
  contrasts each, several methods per pair of groups):
  - Choose what to compare: Data Selection offers File, Contrast (the
    pair of groups), and Method boxes over every contrast loaded;
    “Compare these” keeps the matching ones (“Wald only, every file”;
    “WT_tuft vs cKO_tuft, every method, one file”). An empty box means
    all. Contrasts taken out, by the boxes or by “Remove Selected”, can
    be chosen again; “Clear All” forgets them.
  - Once another file joins, the loaded dataset’s own contrasts are
    named `<file>_<contrast>` as the other files’ are, instead of the
    bare contrast name.
  - The Selected Datasets table shows each name once (not as row names
    and a Name column), with File, Contrast (test vs reference), and
    Method columns. It can be searched, filtered by column, and sorted.
  - Plots, the colour list, the order list, and the Multi DE table’s
    column headers show a label built from the file, the pair of groups,
    and the method, e.g. “timstof spectronaut · WT tuft vs cKO tuft ·
    SAINTexpress”. A part every contrast shares is left out: The parts
    every file name shares (`o43844_`, `_pep2`), and the method when all
    are compared by one. The keys (`<file>_<contrast>`) stay as the
    values, input ids, and saved names.
  - With more than 31 contrasts, the Upset/Venn tab says to choose
    fewer. It stopped the whole session (“Only support number of sets
    \<= 31”), as soon as 36 contrasts loaded.
  - “Update Names” changes the label, not the key, so colours and saved
    sessions keep their names. A saved session records a label given
    this way (`label`, spec `exploreDE-session/2`); a session saved
    before keeps a renamed dataset’s name as its label.
- One `.h5ad` can hold several methods for the same two groups,
  e.g. prolfqua’s lm, limma (unpaired and paired), and SAINTexpress on
  one AP-MS experiment:
  - New `build_explore_h5ad(contrasts = )`: For each contrast, its
    `factor`, `test` and `reference` groups (checked to be levels of the
    factor), `model`, and optional
    `thresholds = list(fdr = , log2fc = )`. Its name is then free text.
    `reference` may list several groups, SAINTexpress’s pooled controls
    (stored as `reference_groups`). Without `contrasts`, contrasts are
    named `<test>_vs_<reference>` as before, with the same error
    otherwise.
  - The app reads a contrast’s groups from the file, never from its
    name: The Multi DE boxplot brackets use the stored groups; the
    proteomics DE table no longer splits the name.
  - Wherever a contrast is chosen, it reads “WT_tuft vs cKO_tuft
    (SAINTexpress)” when its name doesn’t already say what it compares.
    Values, titles, and file names keep the contrast name. Multi DE’s
    Selected Datasets table adds a Contrast column for such contrasts,
    and each Multi DE record carries its method.
  - Each contrast’s thresholds select its up and down features for
    pathway analysis; a contrast without them uses FDR 0.05 and
    \|log2FC\| 0, as before.
  - A proteomics or metabolomics file that recorded “DESeq2” as the
    method (earlier writers did so for every table, e.g. the o43844
    files) reads as method unknown, so the app never calls a proteomics
    table DESeq2.
  - SAINTexpress tables need no `de_columns`: The dictionary maps
    `log2_EFCs`, `BFDR`, and `SaintScore` (tested with SAINT’s own
    column names).
- prolfquapp 2.11 (`lm_impute`): Proteins estimated from the detection
  limit are shown as such:
  - Imputed features are read from the DE table’s `estimate_type`
    (`"lod_imputed"`). prolfquapp 2.11 writes `modelName = "lm_impute"`
    on every row, so the old rule (a `modelName` not starting with
    “Linear”) called every protein imputed: Unticking the volcano’s
    “Include imputed features?” removed every protein, and the DE QC
    p-value histogram called every protein “Imputed”. Files from older
    prolfqua (`Linear_Model_moderated` / `Imputed_Mean_moderated`) are
    read as before.
  - The proteomics DE table has an Estimate column (“Measured” /
    “Imputed at detection limit”); its Model column then shows the one
    model.
  - New “Show detection limit” on the Boxplots and the Multi DE boxplot,
    offered when a contrast has imputed estimates. It draws the
    detection limit as a dashed line, each run not quantified as a
    hollow point on it, and the runs quantified under each group
    (“1/2”). It is drawn on the intensities the model used, without
    Z-scores or batch correction. “Not quantified”, not “not detected”:
    prolfquapp also drops quantities below a floor (Spectronaut
    precursor quantities below 4).
  - The detection limit is the one the model used. A value the analysis
    recorded wins: prolfquapp ≥ 2.13 writes it to
    `DE_<workunit>_analysis_record.json` (the `build_model` step’s
    `lod`), and exploreDE reads it from next to an `AnnData.h5ad` or
    `SummarizedExperiment.rds` opened from a path. Without the record
    (prolfquapp 2.11–2.12) it is computed with prolfqua 1.8’s rule
    (`.lod_from_group_stats()`, `prob = 0.5`) on the intensities over
    the contrast’s factor, once per dataset: 2.247 and 2.617 on the two
    normalisations of workunits 356036 and 356038, matching the fold
    changes of their imputed proteins. prolfqua 1.14 changed the rule,
    so a computed LOD would be wrong for newer results: On a prolfquapp
    2.13 / prolfqua 1.21 run of the same data (robscale), the recorded
    LOD is 0.416 and the 1.8 rule gives 1.687. The toggle’s tooltip
    gives the value and where it came from. `imputedData` is never shown
    as what the model used.
  - The text does not say what the model did with runs measured below
    the limit, as that depends on the prolfqua version (raised to the
    limit before 1.17.1, unchanged since). The caption reads “The value
    the model used for runs without a measurement”. Runs measured below
    the limit are crossed only when exploreDE computed the limit with
    prolfqua 1.8’s rule (prolfquapp 2.11–2.12), whose model raised them
    to it, so the cross marks a value the model did not use. With a
    supplied or recorded limit (newer prolfqua, which uses them as
    measured) they are ordinary points, and the caption has no “Crosses”
    line.
  - [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
    keeps `estimate_type` in the DE table and stores the detection limit
    in `uns["de"][<slot>]["detection_limit"]`, with
    `detection_limit_source` (spec sections 5 and 7.3). New
    `contrasts = list(<name> = list(..., detection_limit = ))`: The LOD
    the model used (e.g. from the analysis record), stored as given
    (source `"supplied"`) instead of a computed one
    (`"computed (prolfqua 1.8 rule)"`).
  - prolfquapp ≥ 2.11 `AnnData.h5ad` files open (their `varm` entries
    are data frames). exploreDE stopped on them with “varm matrix has N
    columns but varm_columns names 0”.
- Multi DE tells apart SUSHI runs of the same name (SUSHI adds the time
  a run started): Data Selection shows chips for the parameters that
  differ between them, read from each run’s `parameters.tsv`. Samples
  are shown by what their names share in that run (`thal`, `cere`,
  `cortex`, `hippo` for p42020’s runs), other parameters by their value
  (`long_noncoding`, `protein_coding+long_noncoding`); hovering a chip
  names the parameter. The chips follow the contrast’s name in every
  Multi DE plot and table, and the Selected Datasets table has a Run
  column. Runs of the same contrast were named “… 2wks”, “… 2wks 1”, “…
  2wks 2”.
- Multi DE datasets take a tag beside their name, e.g. the dataset’s
  comment in SUSHI (which the app cannot read): It follows the name
  everywhere, in place of the run’s chips, and saved sessions keep it.
- The Selected Datasets table shows renamed datasets: After “Update
  Names” it kept the old names until the page was resized. It scrolls
  sideways instead of running past its box.
- Multi DE no longer stops the app when a contrast chosen has no
  enriched pathways (nothing significant, so its ORA table is empty):
  The pathway bubble plot added a column to that empty table. Loading
  two SUSHI EdgeR results of p42020, one without significant genes,
  ended the session.
- New Multi DE tab Contrast Scatter: One contrast’s log2 ratios against
  another’s, one point per feature (for SAINTexpress, log2_EFCs and
  BFDR), coloured by significance class (both, one, or neither contrast
  at the chosen FDR and log2 cut-offs) or by the lower of the two FDRs,
  with Pearson and Spearman correlation, labels for chosen features, and
  the table behind it. “Show features in one contrast only” draws the
  features one contrast does not report (SAINT reports only the proteins
  seen with that bait) hollow at 0 on its axis; otherwise they are left
  out and counted. An Interactive tab beside the static plot names each
  feature on hover, with both contrasts’ log2 ratios and FDRs (“not
  reported” for a contrast without it). Its colours are settable: the
  four class colours, and the Lower FDR palette, from the least
  significant to the most or reversed. Click and drag over the static
  plot to label the features under the box and list them below the plot;
  “Keep brushed labels” adds them to the features to label, “Clear
  labels” removes all. “Number of max overlapping labels” (10) leaves
  out labels overlapping more, as on the volcano, and the download draws
  the labels the screen drew, at the screen’s size.
- Multi DE, DE Tile Plots and Upset/Venn with SAINTexpress next to
  methods that have p-values (e.g. limma or lm): Tile Plots default to
  FDR, so every contrast is judged alike. “Raw” judges a contrast
  without raw p-values on its FDR, and says which; Tile Plots had drawn
  no stars for it, as its missing p-values counted as 1. With
  SAINTexpress alone, only FDR is offered, as before.
- New Multi DE tab Dot Plot: A dot per feature and contrast, as
  ProHits-Viz draws them. With SAINTexpress results (avgAbd),
  “ProHits-Viz encoding” colours by abundance (capped), sizes by the
  abundance relative to the feature’s highest across the contrasts, and
  draws the border by BFDR tier. prolfquapp’s avgAbd is log2 (on
  workunit 355373, the bait runs’ mean log2 intensity less a constant),
  so the relative abundance is 2^(avgAbd - highest), not avgAbd /
  highest as for ProHits-Viz’s spectral counts.
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  now keeps avgAbd as the DE column `abundance` (spec §5), so `.h5ad`
  files get the same encoding. Without avgAbd, or unticked, colour is
  the log2 ratio and size -log10 FDR. Features are the top N of each
  contrast (by FDR, then \|log2 ratio\|) or a list of your own; features
  and contrasts can be clustered. The border is the FDR tier (black,
  grey, light grey; explained in the tab’s Info); its colours and width
  can be set, or it can be turned off. Grid lines can be both, rows,
  columns, or none, with their colour and width. The log2 ratio colours
  (low, 0, high) can be set; they diverge around 0, so SAINTexpress log2
  ratios, nearly all above 0, are mostly the high colour.
- Volcano and MA plot downloads have the labels the screen shows, where
  it shows them. ggrepel decides which labels to leave out (“Number of
  max overlapping labels”) and where to put the rest only when the plot
  is drawn, from the canvas size and the device’s fonts, so a download
  (another size, PDF, SVG, or another resolution) left out other labels:
  Raising the maximum added labels on screen but not the same ones in
  the file. The screen’s labels are now recorded as drawn and drawn
  again in the download. The downloads are the size shown on screen
  (width / 72 inches; they were width / 80), and the MA plot download
  has the MA plot’s own proportions (it took the volcano’s). The MA plot
  on screen follows the width and height settings; it read them once,
  when the dataset loaded.
- Proteomics: The Summary tab’s contrast table lists the contrasts the
  dataset has results for. It printed `metadata(se)$contrasts` as
  stored, and a SAINTexpress result stores prolfquapp’s linear-model
  contrasts there, not the ones SAINT scored: A run with five baits and
  five control groups (workunit 355373) listed 45 contrasts for 5
  results. A SAINT contrast now reads “ vs pooled controls ()”, or “ vs
  ” with one control group.
- SAINTexpress with several control groups: The DE QC tab offers the
  bait and each control group to compare. It offered the bait and a
  missing (NA) reference group.
- A SUSHI twoGroups result written as an `.h5ad` (ezRun’s
  `writeAnnData`) opens as the SUSHI result itself does. Checked on two
  real SUSHI DESeq2 results and in a new test on the demo:
  - [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
    stores every pathway term by default, so users filter at their own
    threshold, as for genes. `enrichment_padj_max` now defaults to
    `NULL`; give it to cut as before.
  - New `enrichment_fdr` argument: the FDR thresholds at which the app
    calls a pathway significant (SUSHI’s `fdrThreshORA` and
    `fdrThreshGSEA`), recorded without dropping any term. Without it the
    app uses `enrichment_padj_max`, else 0.05, as before.
  - Factor names keep their case: “Condition \[Factor\]” is shown as
    “Condition”, not “condition”. Other sample columns lose their SUSHI
    tags too (“Tube \[Characteristic\]” is “Tube”, “Read Count” is
    “Read_Count”).
  - A SUSHI contrast `diff--over--undiff` is shown as `diff_vs_undiff`,
    so saved sessions and Multi DE names are the same from either file.
  - The GO BP, MF and CC annotation columns are stored once. They were
    carried twice, so the feature table had two columns of each name.
  - The DE table has the feature type again (“Type” in the DE Table
    tab).
- `build_explore_h5ad(mirror = se)` stores the whole
  SummarizedExperiment in the `.h5ad` (`uns["se"]`, spec section 11),
  and the new
  [`se_from_h5ad()`](https://fgcz.github.io/exploreDE/reference/se_from_h5ad.md)
  rebuilds it: Every assay, `colData` and `rowData` column, and
  `metadata()` element at its path, with its class and attributes,
  including DESeq2, edgeR, and clusterProfiler objects, functions, and
  the environments they captured. The rebuilt SE is
  [`identical()`](https://rdrr.io/r/base/identical.html) to the
  original, except that environments come back with the same contents
  rather than the same address (as through qs2 or RDS). Checked on SUSHI
  twoGroups results of DESeq2, edgeR glm, edgeR exactTest, and limma.
  Values exploreDE’s own slots already hold are not stored twice.
  - When a DE table is the rowData itself (SUSHI), its statistic columns
    (`log2Ratio`, `pValue`, `fdr`, `usedInTest`) are kept in the DE
    table only, not copied into `var`.
  - New `compression` argument;
    [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
    writes gzip-compressed datasets by default (a SUSHI DESeq2 result:
    25.6 MB instead of 34.4 MB without the mirror, 51.4 MB with it).
- Metabolomics results open as their own data type: an `.h5ad` with
  `uns["omics_type"] = "metabolomics"` and `feature_id_kind = "feature"`
  (one row per feature from the processing software, e.g. Compound
  Discoverer, annotated or not) loads as data type “metabolomics”, with
  its intensities read as proteomics intensities are (log2 scale,
  missing values kept), and `build_explore_h5ad(omics = "metabolomics")`
  writes one, taking the feature names from a `Name` column (Compound
  Discoverer). Proteomics-only options (peptide filters, imputed
  features, gene and protein search, prolfqua citations) are not
  offered; Multi DE lists the contrasts as metabolomics and does not mix
  them with proteomics files; ?data= links to metabolomics files report
  to their own telemetry app, `exploreDE_metabolomics`. The pathway tabs
  stay hidden, as GO and KEGG need gene ids. The spec
  (`inst/spec/exploreDE-h5ad-1.0.md`) has a metabolomics profile; the
  schema stays `exploreDE/1.0`.
- A `?data=` link can point at an exploreDE `.h5ad` on gStore (for
  example one written by
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)),
  whatever its folder is called. It passes the same project access check
  as a SUSHI result and is read and checked as an upload is; a file that
  can’t be opened shows a message. An `.h5ad` that is not on gStore
  falls through to the other routes.

## exploreDE 0.99.0

- Submitted to Bioconductor. The version restarts at 0.99.0, the number
  Bioconductor gives a new package; the changes below were developed as
  3.10.0. Witold Wolski is the maintainer.
- The vignette installs exploreDE from Bioconductor
  (`BiocManager::install("exploreDE")`).
- The app opens about a second faster: checking whether the KEGG views
  can be offered no longer loads pathview, which now loads when a KEGG
  view is first opened.
- VST is computed once per dataset: switching a tab to VST again, or a
  second plot on VST, no longer recomputes it (0.3 s on the demo, much
  longer on large datasets).
- [`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md)
  opens a `SummarizedExperiment` or AnnData object as well as a path:
  `exploreDE(se)`. The object is written to a temporary file that the
  app opens; a SummarizedExperiment that is not a SUSHI or prolfqua
  result opens as a Count QC dataset.
- [`?"exploreDE-package"`](https://fgcz.github.io/exploreDE/reference/exploreDE-package.md)
  gives an overview of the package’s functions and vignettes.
  [`vignette("exploreDE")`](https://fgcz.github.io/exploreDE/articles/exploreDE.md)
  has a section on how exploreDE builds on Bioconductor and how it
  differs from iSEE, pcaExplorer, ideal, GeneTonic and debrowser; both
  vignettes use BiocStyle.
- `inst/examples/README.md` lists the source of each example dataset:
  the RNA-seq demo is a trimmed SUSHI DESeq2 result, the proteomics
  example six runs of the public LFQ benchmark PXD028735.
- New vignette
  [`vignette("exploreDE")`](https://fgcz.github.io/exploreDE/articles/exploreDE.md):
  starting the app, a tour of its tabs with screenshots of the demo
  dataset, and opening a dataset in R with
  [`new_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/new_explore_dataset.md).
  The README describes installing from GitHub until the Bioconductor
  release.
- The app run from the installed package
  ([`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md),
  or [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html) on
  `system.file("app", package = "exploreDE")`) no longer spends most of
  its time in garbage collection. It put the package’s objects on the
  search path together with the namespace’s `.__NAMESPACE__.` record,
  and with the byte-code compiler on, R then ran a full garbage
  collection on nearly every allocation: loading the demo dataset took
  about 5 times as long as from the source tree, and several minutes on
  a slow machine. The namespace’s own records are now left out.
- Several `.h5ad` files can be compared in one session. The landing page
  takes more than one file: the first that loads opens in the tabs, and
  the contrasts of all of them are loaded into the Multi DE tabs, the
  loaded dataset’s under their own names and the other files’ as
  `<file>_<contrast>`. Multi DE’s Data Selection tab has an “Upload
  files” panel that adds more files later, also to a SUSHI dataset; a
  file of another omics class, or without contrasts, is refused with a
  message.
  [`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md)
  takes a vector of paths the same way. Saved sessions record these
  datasets by file label and contrast, and restore them when the same
  files have been added again (the files themselves are never saved).
- Heatmaps redraw without computing the counts again when only colours,
  labels, fonts or layout change. Every change recomputed the count
  method (VST runs DESeq2) and the batch correction on all features, and
  repeated their messages.
- Heatmap table downloads list features under their full ids, so
  “Include DE statistics” fills in every row. The DE heatmap cut ids to
  15 characters, which left the statistics empty for longer ids and
  merged ids that share their first 15 characters. A heatmap that shows
  no features downloads an empty table instead of the last one it drew,
  and a dataset whose DE heatmap starts empty can download its table
  once it has features.
- Heatmaps: a GO term or KEGG pathway with one gene left after its
  filters, or a single kept sample, draws instead of ending the session;
  the expression filter now applies to a single-gene term too.
- Count QC shows feature descriptions without the
  `[Source:HGNC Symbol;Acc:...]` suffix, as RNA-seq does.
- Multi DE reads a dataset’s count methods once for all its contrasts
  and keeps one copy of them. It computed VST, FPKM and TPM again for
  every contrast and held a copy per contrast, so a dataset with many
  contrasts loaded slowly and took that many times the memory.
- Heatmaps: a “Sample ratios” setting defines log2 ratios between any
  two sets of samples (the difference of their mean log2 values on the
  chosen count method, always taken on the log2 scale, with no
  statistics; a ratio keeps the count method and batch setting it was
  added with), and a “Ratios” heatmap shows the features with the most
  variable or the largest ratios across the ratios chosen, next to each
  contrast’s log2 fold change. Ratios are not kept in saved sessions.
- Boxplots, Volcano Plots and the Custom heatmap can select features by
  pattern, next to the feature picker and the paste box: `*` and `?` are
  wildcards (`Hsp*`, `*rik`; every other character is literal, so
  `sp|P02768|ALBU_HUMAN` matches as typed), or, with “Regular
  expression” ticked, the pattern is one (`^Hsp[0-9]`, `Gm1|Gm2`). It is
  matched ignoring case against the names the tab’s picker offers
  (feature IDs, gene symbols or protein IDs), applied when the box loses
  focus, and the matches join the shared feature bucket like a pasted
  list, at most 1000 matching names; the box says how many matched.
- The ORA tab shows the results of every contrast that has them. It was
  set up only when the first contrast had ORA results, so when that
  contrast had none (no enriched terms, or no enrichment run for it) the
  tab stayed empty for every other contrast too. An `.h5ad` also took
  its enrichment kinds from its first contrast only, so a file with ORA
  results in a later contrast alone showed none and loaded no pathway
  results into Multi DE. Switching to a contrast without results now
  clears the ORA and GSEA tables instead of leaving the previous
  contrast’s table in place, the “no results” message opens only on the
  tab concerned and says when another contrast has results, and the ORA
  results file covers every ontology stored, not only GO BP/MF/CC.
- Security: an `.h5ad` can no longer run code when its pathway tabs
  open. The reader decoded `uns$enrichment_native` with
  [`unserialize()`](https://rdrr.io/r/base/serialize.html), which runs
  code embedded in the file; that block is now ignored, and
  [`export_h5ad_to_parquet()`](https://fgcz.github.io/exploreDE/reference/export_h5ad_to_parquet.md)
  no longer copies it. Files written before 2026-09-25 that carry their
  ORA/GSEA results only in that block show no enrichment; rebuild them
  with
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md).
- Security: a `?data=` link whose path contains “zip” no longer loads a
  fixed 2023 proteomics dataset over `ssh` before the access check; that
  leftover debugging branch is removed.
- Security: Multi DE “Browse Projects” lists a project’s analysis
  folders only for users with access to it. A link the user was denied
  no longer leaves its project browsable after loading the demo or an
  upload.
- Security: the landing page and Multi DE’s “Upload files” panel take
  `.h5ad` files only. An uploaded `.rds` was opened with
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html), which can run code
  that the file carries. `exploreDE("file.rds")` still opens a local
  `.rds`.
- Security: the Multi DE Upset/Venn tab shows the features of a selected
  intersection as text. It inserted the feature ids as HTML, so a
  dataset whose ids contained markup could run script in the viewer’s
  browser. The “Analyse at Enrichr website” link is gone; it called a
  function the app never defined and did nothing.
- [`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md)
  no longer turns on
  [`shiny::reactiveConsole()`](https://rdrr.io/pkg/shiny/man/reactiveConsole.html),
  which stayed on in the calling R session after the app closed and hid
  errors from reading reactive values outside a reactive context.
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  aligns every count matrix to the samples by column name. A second
  matrix (for example `tpm`) with its samples in another order was
  stored under the wrong sample labels; a matrix with different samples
  is now an error.
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  keeps the values of duplicated feature ids. Every duplicate after the
  first was stored as an all-NA row, although the warning said the ids
  were made unique.
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  stops when two count matrices map to the same layer (for example `raw`
  and `counts`) or two contrast names to the same storage key (for
  example `B_vs_A` and `b-vs-a`). Before, one of them was silently
  dropped.
- DE Table: the significance calculator and the “selected” and
  “filtered” downloads always use the selected contrast. Each contrast
  change registered another copy of their handlers, so after switching,
  a copy for an earlier contrast could answer, and selected row numbers
  could be applied to the earlier contrast’s table.
- Breaking: an `.h5ad` must carry `uns` `schema_version`
  (`"exploreDE/1.0"`), `omics_type` and `feature_id_kind`, as the spec
  requires; a file without them is refused with a message naming the
  missing key. Before, defaults were filled in: a proteomics file with a
  missing or misspelt `omics_type` loaded as RNA-seq (VST and
  normalisation computed on log2 intensities), and any AnnData loaded as
  exploreDE/1.0. Files written by
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  carry all three.
- Breaking:
  [`new_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/new_explore_dataset.md)
  and the constructors of the `ExploreDataset*` classes no longer take a
  `config` argument. Nothing in the package passed one; for an `.h5ad`
  or a Parquet directory a supplied config made loading fail and skipped
  the check that the file is exploreDE/1.0.
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  stores every assay of a `SummarizedExperiment` under its name, with
  its `colData` and `rowData`: a prolfqua result’s `rawData` and
  `transformedData` become the layers `intensities_raw` and
  `intensities`. It kept only the first assay, unannounced, so a
  proteomics object’s raw intensities were stored as its log2
  intensities. Several assays need names; `coldata` and `rowdata`, when
  given, replace the object’s own.
- Breaking:
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  no longer takes a `gene_symbol` argument. For symbols, name the
  `rowdata` column with `rowdata_columns = list(symbol_col = ...)`.
- Breaking:
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  requires contrast names of the form `<test>_vs_<reference>`, with both
  groups levels of one `coldata` factor, and records that factor as
  `factor_used`. Before, it stored any name split at `_vs_` as the
  groups (`contrast1` gave the reference group “NA”).
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  writes proteomics layers under the spec’s names: a single matrix as
  `intensities`, raw ones (`raw`, `counts`) as `intensities_raw`.
  Before, the single matrix became `counts`. `uns$de` records
  `model = "DESeq2"` only for DESeq2 results, instead of for every
  table, and `enrichment_filter$padj_max` only for pathway tables that
  were filtered.
- [`validate_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/validate_explore_dataset.md)
  also fails on DE tables without `effect_log2fc` or `score_fdr`, and on
  a raw or primary assay that is not offered. With `strict = FALSE` it
  no longer throws when
  [`samples()`](https://rdrr.io/pkg/Biobase/man/class.MIAME.html) fails,
  and records a failing `assay_names()` instead of skipping the check.
- Multi DE Manual Import loads the datasets when all twelve link boxes
  are filled; before, nothing loaded. An import file whose first cell is
  empty no longer ends the session.
- Proteomics results whose `protein_Id` has gaps (SAINT, for example)
  load: a missing id is replaced by the row name. Before, one missing id
  stopped the dataset from loading, and two or more could replace every
  feature id by its row name. A table without a `protein_Id` column is
  refused with a message that lists its columns.
- Batch correction is skipped, with a message, when the batch or design
  column has missing values. A missing value in the design column
  stopped the tab with “number of rows of matrices must match”.
- Proteomics data without transformed intensities (an `.h5ad` with raw
  intensities only, or a `SummarizedExperiment` without
  `transformedData`) is no longer taken to be on the log2 scale: batch
  correction asks for “Log2” first instead of running on the raw
  intensities shown in their place, and sample ratios take their log2.
  `eds$assay_is_log2()` says which assays are on the log2 scale; each
  backend records it when it loads.
- `eds$raw_assay_name()` and `eds$raw_assay()` of proteomics data give
  the raw intensities (`intensities_raw`) when the data has them; they
  gave the transformed intensities.
- Boxplots, Multi DE Boxplots and Heatmaps log raw proteomics
  intensities when “Log2” is ticked (the Heatmaps’ default); they logged
  RNA-seq counts only and plotted, or refused to batch-correct, raw
  intensities on their linear scale.
- Replicability shows “Log2 Counts?” again, for every count method. It
  appeared only for count methods named “TPM”, “FPKM”, “Normalised” or
  “Raw”, names the selector no longer uses; a count method already on
  the log2 scale (log2 counts, VST, transformed intensities) is not
  logged a second time when it is ticked.
- Ordination: “Log2 counts?” (on by default) logs raw proteomics
  intensities before batch correction. It logged RNA-seq counts only, so
  raw intensities were batch-corrected and ordinated on their linear
  scale, and FGCZ staff’s “Preprocessing order” had no Log2 step for
  them. The “Batch correction requires log-scale data” message no longer
  appears when no batch correction is chosen.
- Ordination (PCA, PCoA, NMDS) leaves out features with missing values
  instead of samples. Proteomics data has missing values in every
  sample, so when “Use top n features” covered all features (the default
  for datasets with fewer than 500), no plot appeared.
- Ordination: FGCZ staff see the “Preprocessing order” settings again;
  everybody saw the staff-only message instead.
- Ordination and Heatmaps say when “Minimum number of peptides”
  (default 2) leaves too few features, as for a prolfquapp result whose
  proteins all have one peptide. Ordination showed an empty plot behind
  a spinner: its point-selection table, drawn without columns, made the
  browser drop the rest of the update. The Heatmaps’ “No features found”
  message did not name the filter.
- The README says how the `?data=` LDAP check identifies the user
  (`SHINYPROXY_USERNAME`, one ShinyProxy container per user), and that
  without it every gStore link is refused.
- Every backend builds its DE table the same way: SAINT `.h5ad` results
  are sorted by FDR, as SAINT `SummarizedExperiment`s are (they kept
  feature order), and an RNA-seq `SummarizedExperiment` without a
  `usedInTest` column marks as tested the features with a p-value, as
  `.h5ad` files do (it had no such column).
- Multi DE opens canonical proteomics `.h5ad` files and Parquet
  directories: their contrasts are loaded into the Multi DE tabs, as for
  a prolfquapp result; before, the tabs stayed empty. All proteomics
  data now goes through the same converter, so the Multi-Contrast
  Boxplot offers the intensities as `intensities` / `intensities_raw`
  instead of the result’s own assay names (`transformedData`,
  `imputedData`, …).
- Multi DE “DE Tile Plots” draw when all plotted contrasts have the same
  log2 fold changes, for example one contrast loaded from two copies of
  a file; they stopped with “invalid ‘yscale’ in viewport”. Such columns
  are left unclustered.
- Multi DE KEGG Pathway Plots and the DE Tile Plots’ KEGG tab recognise
  the species as the single-dataset KEGG views do, from the reference
  build’s species (`Homo_sapiens/...`, `Mus_musculus/...`,
  `Rattus_norvegicus/...`): rat data gets them too, and a build whose
  name merely contains “mm” or “hg” (macaque’s `Mmul_10`, for example)
  is no longer taken for mouse or human. A KEGG pathway fetch reports
  only a failed download as “Failed to fetch KEGG pathway”; a
  gene-mapping error shows as itself.
- Heatmaps: the DE, Custom, GO and KEGG table downloads include the
  contrast’s log2 ratio, p-value and FDR only when “Include DE
  statistics” is ticked. RNA-seq downloads always included them,
  whatever the box said.
- An `.h5ad` whose sample table has a column such as `organism part` but
  no `organism` no longer shows that column’s value (a tissue, say) as
  the organism and reference in the Results Summary.
- [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  without `ref_build` writes no `reference_genome`; it wrote the text
  “NA”, which the app then showed as the reference build. Files written
  before keep it until rebuilt.
- The Results Summary’s settings table of a SUSHI result leaves out a
  setting the result does not record (analysis, method, reference, …)
  instead of failing to show.
- An RNA-seq `SummarizedExperiment` without feature lengths
  (`featWidth`) no longer offers FPKM and TPM, which could not be
  computed; an isoform-level one without `gene_name` loads with its row
  names as feature ids instead of failing. CountQC results already did
  both.
- [`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md)
  and
  [`new_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/new_explore_dataset.md)
  refuse an `.RData` file that is not a SUSHI `...-EzResult.RData` with
  a message; it ran until R’s stack overflowed.
- A prolfqua `SummarizedExperiment` without contrasts opens as
  proteomics data with all its proteins. It was taken for a CountQC
  result and offered a VST of raw counts it does not have; built
  directly as `ExploreDatasetSE_Proteomics` it had no features.
- A proteomics `?data=` link to a file that does not exist on pStore (or
  with pStore out of reach) shows “This link can’t be opened” with the
  reason. The session used to end on a grey screen.
- Count QC plot downloads use the figure width and height set at the
  time of the download. The first download fixed the size for every
  later one.
- KEGG Pathway views show why a pathway map could not be drawn, and a
  failed KEGG image download fails visibly. The error went only to the
  server log: the user saw no image, or got an empty file.
- Colours / Labels: importing a colour template sets the colours again.
  The import ended the session with “updateColourInput() has been moved
  to the ‘colourpicker’ package”: the app called shinyjs’s retired
  function of that name, attached after colourpicker.
- Results Summary, Methods download: when the document cannot be built,
  the download fails with the error instead of saving an empty file. For
  an RNA-seq `.h5ad` the tab says that methods text needs a SUSHI
  result, instead of offering a button that gave an empty file.
- Loading a saved session reports a Multi DE dataset whose file exists
  but cannot be read as “Could not be read”, with the error, instead of
  “Not found or not accessible”.
- The GSEA table shows again after switching back from a contrast
  without GSEA results. It stayed on the “No GSEA results” message for
  the rest of the session, and with GSEA results on a second contrast
  only it never appeared.
- Select features by pattern: a regular expression is matched with R’s
  default engine instead of Perl’s. Some patterns, such as `(.+)+X$`,
  made the Perl engine search for over a minute on a few thousand
  protein IDs, holding up every session served by that R process;
  Perl-only syntax such as lookarounds is no longer accepted.
- Saved sessions no longer contain the upload boxes’ last file (its name
  and the server’s temporary path); loading such a session tried to set
  the upload box again and again.
- Select features by pattern: the limit of 1000 counts features, not
  names. With protein IDs or gene symbols each name can stand for many
  peptides or sites, so `*` added 5000 peptides of 1000 proteins; the
  box now says how many features matched when the limit applies.
- `exploreDE(c(...))` opens the first file that loads and compares the
  files after it in Multi DE, as the landing page does; one message
  lists the files that could not be loaded. When the first file failed,
  the app stayed on the landing page and dropped the others.
- Loading a saved session brings back the loaded dataset’s own contrasts
  in Multi DE, also in a fresh session where Multi DE does not hold them
  yet; they were reported as “Not found or not accessible”.
- The Multi DE “Integrated DE Table” shows each contrast’s p-value. It
  looked for a `pvalue` column, while the results carry `pValue`, so the
  column was never there.
- Multi DE results added through Browse Projects or Manual Import are
  read like the dataset in the main tabs, with the sample table taken
  from the result itself. Before, it came from `../input_dataset.tsv`,
  and a result without that file got an empty sample table.
- An RNA-seq `SummarizedExperiment` whose p-value column is named
  `P Value` lists its features by p-value, as one named `pValue` or
  `P.Value` does.
- An `.h5ad` written by another tool, with gene symbols in a `gene_name`
  or `gene_symbol` column instead of `label_gene_symbol`, labels its
  features with those symbols; before, the labels were the feature ids,
  while the gene picker offered the symbols.
- DE QC offers the GC content and gene width plots for `.h5ad` files
  that carry feature lengths and GC content. Files written by
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  store them as `label_featwidth` and `label_gc`, which the DE table
  never picked up, so only the standard view was offered.
- The DESCRIPTION declares every package the app uses: pathview,
  enrichplot, KEGGREST, ggvenn, cowplot, colorspace, scales and tidyr
  were missing, so on a fresh install the app failed at startup
  (pathview) or when reaching the Venn diagram (ggvenn). The two
  `shinyalert` pop-ups are now Shiny’s own modal and notification, so
  shinyalert is no longer needed.
- Installing exploreDE no longer pulls in tidyverse, patchwork,
  shinylogs, SingleCellExperiment, plyr, reshape2, gplots, gridExtra or
  writexl. The app attached the first four but never called them; the
  other five did small jobs that dplyr, tidyr, cowplot, openxlsx and
  base R already do.
- pathview, KEGGREST, glmpca, ggtext, gridtext, png and BiocManager are
  optional (Suggests). Without pathview, the KEGG tabs and the KEGG
  inputs of the Heatmap and tile tabs are hidden; without glmpca,
  Ordination does not offer GLM-PCA; without ggtext and gridtext, custom
  level labels show as plain text. The README gives the install line; a
  deployment that should keep these features must install them.
- Heatmap and Ordination treat peptide and phospho datasets like protein
  datasets when choosing the batch-correction defaults: with two
  factors, the design is locked to the group factor, as Boxplot and
  Correlation already did. Before, the design defaulted to “None”, so
  batch correction did not protect the group effect. All four tabs now
  use one rule.
- Batch correction is no longer applied to raw (linear) proteomics
  intensities as if they were log2: the tabs say that log-scale data is
  needed, as they do for raw RNA-seq counts. Only the transformed
  intensities count as log2.
- The proteomics Volcano download file names carry the contrast, and the
  colour-template file name the dataset’s design label. Both used to
  take a value set by the ORA tab.
- The version follows Bioconductor’s numbering, where an even middle
  number marks a release.
- anndataR is installed from Bioconductor: the DESCRIPTION no longer has
  a `Remotes:` field pointing to GitHub, and requires anndataR \>= 1.2.3
  (Bioconductor 3.23), the version the deployed app reads with. A file
  that is not valid HDF5 is read once before the error is shown, not
  three times.
- The demo dataset (`inst/examples/genomics/deResult.rds`) is 4.4 MB
  instead of 34 MB. It shows the same samples, features, DE table and
  ORA/GSEA results; removed are parts the app never reads: the DESeq2
  object, the gene sets of GO terms that are in no result table, and
  duplicate annotation columns. `inst/scripts/trim_demo_deResult.R`
  records the trimming.
- Every exported function and class has a help-page example that runs on
  the shipped example datasets, and says what it returns. The
  DESCRIPTION gives the package’s URL, bug tracker, Bioconductor
  categories, and the maintainer’s ORCID.
- exploreDE has a hex sticker (`man/figures/logo.png`, drawn by
  `inst/scripts/make_hex_logo.R`): a volcano plot whose point density
  draws a cat face. The README opens with what exploreDE is.
- The hex sticker now has dotted cat eyes, ears and whiskers, a
  background-coloured mouth, and subdued grey “re” lettering. The README
  links the sticker to the full-size PNG.
- The sticker colours every point, the cat’s eyes, ears and whiskers
  included, by the volcano’s cutoffs: blue or orange beyond a log2 fold
  change of ±1 and above the FDR 0.05 line, grey elsewhere. The eyes,
  ears and whiskers are jittered, so they read as scattered points like
  the rest of the volcano.
- Documentation website at <https://fgcz.github.io/exploreDE/>
  (pkgdown): the README, the help pages, the bring-your-own-data
  vignette and this changelog, rebuilt on every push to `main`.
- Help pages show code and links as such: backticks and `[function()]`
  references in the documentation were printed literally before.
- `ExploreDataset` objects print the same summary as before, now from a
  [`format()`](https://rdrr.io/r/base/format.html) method: `format(eds)`
  returns its lines, and the `eds$print()` method is gone (`print(eds)`
  works as before).

## exploreDE 3.9.0

### Breaking changes

- Saved sessions are `.json` only (format `exploreDE-session/2`). The
  `.rds` session format is removed: An uploaded `.rds` is refused with a
  message asking the user to save again as `.json`. Reading an `.rds`
  can run code; reading JSON can’t. Save / Load Session is out of beta.
- Only the documented API is exported:
  [`exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md),
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md),
  [`new_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/new_explore_dataset.md),
  [`validate_explore_dataset()`](https://fgcz.github.io/exploreDE/reference/validate_explore_dataset.md),
  and the `ExploreDataset*` classes. The 89 app helpers
  (`generateParams()`, `step_*()`, `banana_*()`, `save_state_*()`, …)
  are internal, so `exploreDE::<helper>()` no longer works; the app gets
  them by sourcing `R/` or, when installed, from the package namespace.

### New features

- Open an `.h5ad` from a link: `?data=<percent-encoded https URL>`, from
  an allowed source (APB Export jobs and public pStore by default; set
  `EXPLOREDE_URL_SOURCES` to change them). Plain `https://` only, no
  redirects, up to 1 GB, then the same checks as an upload.
- JSON session files also save and restore the Multi DE datasets, in
  order, with their settings.
- Per-tab contrast selectors throughout the app, kept in sync.
- `.h5ad` DE tables can say which features entered the test: Optional
  `used_in_test` column (spec §5).
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  picks up a `usedInTest` / `used_in_test` column from the DE table
  through the column dictionary, so files built from SUSHI results show
  the same tested features as the SUSHI original. Without it, “tested”
  still means a non-`NA` p-value.
- Reads the prolfquapp DEA’s `AnnData.h5ad` and prolfquapp ≥ 2.10
  `SummarizedExperiment` results.
- Container RAM/CPU badge in the header.
- GO behaves like KEGG: The GO parts of the app (tile plot selector,
  heatmap GO sub-tab) appear only when the features carry GO annotation
  columns, and any subset of `GO BP` / `GO MF` / `GO CC` works. The
  Pathway Tile Plots tab shows when GO annotation or a supported KEGG
  species is available, so human/mouse/rat data without GO columns now
  get KEGG tiles.

### Bug fixes

- An `.h5ad` without `uns["de"]` loads as counts-only; before, `uns$de`
  partial-matched `uns$design` and the file failed to load. Pathway
  tables are read with `[[` for the same reason.
- Multi DE: Dataset paths outside the data roots (or containing `..`)
  are refused, and each dataset gets its own LDAP project check.
- An empty feature bucket no longer prints “display:none;”.
- GO tile plots and the GO heatmap work on `.h5ad` files: GO membership
  is read from the features, not the DE table (which `.h5ad` files don’t
  give GO columns). Before, they failed with “object ‘GO BP’ not found”.
- GO tile plots skip features without a log2 fold change and draw no
  stars for an `NA` p-value, instead of failing (“NA/NaN/Inf in foreign
  function call”, “missing value where TRUE/FALSE needed”).
- GO tabs follow the changed `twoGroups` output of ezRun; small ORA/GSEA
  and volcano fixes.
- `rhdf5` is a declared dependency, so `.h5ad` files load on a fresh
  install; before, anndataR failed with “HDF5AnnData requires the rhdf5
  package”.
- The app gets the package’s functions, internal helpers included, when
  it runs from the installed package, however it is started
  ([`exploreDE::exploreDE()`](https://fgcz.github.io/exploreDE/reference/exploreDE.md),
  or [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html) on
  `system.file("app", package = "exploreDE")`). Before, it needed
  [`library(exploreDE)`](https://fgcz.github.io/exploreDE/) first
  (‘could not find function “legend_offset_ui”’), and internal helpers
  such as the prolfquapp `.h5ad` reader were never available.
- The ORA and GSEA tabs keep their settings apart. Before, for an
  uploaded `.h5ad`, the GSEA tab overwrote the ORA FDR threshold, and
  the ORA table failed with “length(cuts) must be equal to
  length(values) - 1”.
- The Volcano and DE Table tabs work for an `.h5ad` whose features have
  no `description` column (the description falls back to the gene name,
  as for SUSHI results). Before, the volcano failed with “undefined
  columns selected”.
- Species without KEGG support (anything but human, mouse and rat):
  Changing the contrast no longer ends the session with “EXPR must be a
  length 1 vector”. An `.h5ad` with two or more contrasts hung on load.
- Level labels with Greek letters, or with a space between two tags,
  keep their formatting when a PDF device is open on Linux. Before, the
  label check measured them on that device, failed, and fell back to
  plain text.

### Documentation

- Written format specs in `inst/spec/`: `exploreDE-h5ad-1.0.md` (the
  `.h5ad` layout, proteomics profile including precursor level,
  prolfquapp dialects, and a minimal Python writer) and
  `exploreDE-session-2.md` (session files).
- README, the bring-your-own-data vignette, and the AI skill now cover
  writing files outside R, opening files from a link, and saving
  sessions.
- The help pages of the `ExploreDataset*` classes describe every public
  method and its arguments.

### Removed

- The App Data tab (deprecated).
- `devtools` as a dependency: installing exploreDE no longer installs
  it. `dendextend` and `rlang`, which the package code calls, move from
  Suggests to Imports.

## exploreDE 3.8.0

- Project Jambon: One column dictionary with ordered patterns;
  enrichment rebuilt from tidy tables on load;
  [`build_explore_h5ad()`](https://fgcz.github.io/exploreDE/reference/build_explore_h5ad.md)
  documented in the bring-your-own-data vignette and an AI skill;
  `exploreDE(file)` opens a file directly, and the demo ships with the
  package; ezRun dropped.
- Level labels, heatmap legend sliders, feature bucket fixes, and “DEG”
  → “DE” throughout the interface.
