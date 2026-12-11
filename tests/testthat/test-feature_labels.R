# Feature labels (R/feature_labels.R): what a feature is called on plots, in
# pickers, hovers and downloads, per feature kind. The examples follow real
# prolfquapp results; multi-site phospho ids are made up after their pattern
# (ACC_S123_T125~PEPTIDE, or modAA / posInProtein holding several values),
# since no result at hand has any.

labels_of <- function(...) feature_label_table(...)$label

# ---- parts ------------------------------------------------------------------

test_that("protein_accession gives the leading member's accession and keeps decoy and contaminant marks", {
  expect_identical(
    protein_accession(c("P11216", "P11216;P11217;Q9XYZ1", "sp|O75533|SF3B1_HUMAN", "tr|A0QND7|A0QND7_MYCS2;sp|P1|X")),
    c("P11216", "P11216", "O75533", "A0QND7")
  )
  expect_identical(
    protein_accession(c(
      "contam_sp|P00761|TRYP_PIG",
      "rev_sp|P1|X_HUMAN",
      "REV_P12345",
      "Y-FGCZCont00090",
      "Cont_Q3SZ57"
    )),
    c("contam_P00761", "rev_P1", "REV_P12345", "Y-FGCZCont00090", "Cont_Q3SZ57")
  )
  expect_identical(protein_accession(c(NA, "zz|FGCZCont0001|", "P1 extra")), c(NA, "FGCZCont0001", "P1"))
})

test_that("site_short reads residue and position from their columns, else from the site id", {
  expect_identical(site_short(residue = c("S", "T"), position = c(385, 20)), c("S385", "T20"))
  # prolfquapp: ACC_site~peptides
  expect_identical(
    site_short("O60664_S385~SPETGSGPGK;SPETGSGPGKR", accession = "O60664"),
    "S385"
  )
  # the residue and position columns win over the id
  expect_identical(site_short("O60664_S385~PEP", "T", "9", "O60664"), "T9")
})

test_that("site_short joins the sites of a multi-site feature", {
  expect_identical(site_short(residue = "S;T", position = "123;125"), "S123/T125")
  expect_identical(site_short("P27361_T202_Y204~IADPEHDHTGFLtEyVATR", accession = "P27361"), "T202/Y204")
  expect_identical(site_short("P27361_T202Y204", accession = "P27361"), "T202/Y204")
  # FragPipe: start_end_number_sites
  expect_identical(site_short("P27361_190_208_2_T202Y204", accession = "P27361"), "T202/Y204")
})

test_that("site_short does not take an accession for a site", {
  # O00555 looks like a residue and a position: without its accession in
  # front the id is kept whole
  expect_identical(site_short("O00555_S147~PEP", accession = "Q1"), "O00555_S147")
  expect_identical(site_short("O00555_S147~PEP", accession = "O00555"), "S147")
  expect_identical(site_short(c(NA, "")), c(NA_character_, NA_character_))
  expect_identical(site_short("S13"), "S13")
})

test_that("peptide_short keeps both ends of a long sequence and shortens written-out modifications", {
  expect_identical(peptide_short("TVAPMPPAQDHK"), "TVAPMPPAQDHK")
  expect_identical(peptide_short("IITHPNFNGNTLDNDIMLIK"), "IITHPNFNGNTLDNDIMLIK")
  long <- "FVSSSSSGGYGGGYGGVLTASDGLLAGNEK"
  expect_identical(peptide_short(long), "FVSSSSSGGYGG...AGNEK")
  expect_identical(nchar(peptide_short(long)), 20L)
  expect_identical(peptide_short("n[42.0106]AEEVEEERLK"), "n*AEEVEEERLK")
  expect_identical(peptide_short("EGLVVQM[15.9949]EAR"), "EGLVVQM*EAR")
  expect_identical(peptide_short("AAM(ox)K"), "AAM*K")
  expect_identical(peptide_short(NA_character_), NA_character_)
})

# ---- proteins ---------------------------------------------------------------

test_that("a protein is labelled by its gene symbol, without one by its accession", {
  tab <- feature_label_table(
    c("P11216", "sp|P06737|PYGL_HUMAN", "Q9XYZ1", "A0A024"),
    "protein",
    symbol = c("PYGB", "PYGL", NA, "")
  )
  expect_identical(tab$label, c("PYGB", "PYGL", "Q9XYZ1", "A0A024"))
  expect_identical(tab$label_protein, c("P11216", "P06737", "Q9XYZ1", "A0A024"))
  expect_identical(rownames(tab), tab$feature_id)
  expect_identical(tab$symbol, c("PYGB", "PYGL", NA, NA))
})

test_that("a protein group is its leading accession or symbol and the number of further members", {
  tab <- feature_label_table(
    c("Q86WB0;C9J0I9", "Q9BZF1;F8VQX7;F8VUA7", "A0A1W2PNV4;O15143"),
    "protein",
    symbol = c("ZC3HC1", "OSBPL8", NA)
  )
  expect_identical(tab$label, c("ZC3HC1 +1", "OSBPL8 +2", "A0A1W2PNV4 +1"))
  expect_identical(tab$label_protein, c("Q86WB0 +1", "Q9BZF1 +2", "A0A1W2PNV4 +1"))
  expect_identical(tab$accession, c("Q86WB0", "Q9BZF1", "A0A1W2PNV4"))
})

test_that("proteins sharing a gene symbol are told apart by their accession", {
  # workunit 355373: three proteins named glnA
  tab <- feature_label_table(
    c("A0QND6", "A0QYE8", "A0R083", "A0R079"),
    "protein",
    symbol = c("glnA", "glnA", "glnA", "dapB")
  )
  expect_identical(tab$label, c("glnA (A0QND6)", "glnA (A0QYE8)", "glnA (A0R083)", "dapB"))
  expect_false(anyDuplicated(tab$label) > 0)
})

test_that("groups sharing symbol and leading accession show their members, long groups a number", {
  short <- feature_label_table(
    c("P31943;G8JLB6", "P31943;P55795", "A0A1;O15143", "A0A1;Q92747"),
    "protein",
    symbol = c("HNRNPH1", "HNRNPH1", NA, NA)
  )
  expect_identical(short$label, c("HNRNPH1 (P31943;G8JLB6)", "HNRNPH1 (P31943;P55795)", "A0A1;O15143", "A0A1;Q92747"))
  expect_identical(short$label_protein, c("P31943;G8JLB6", "P31943;P55795", "A0A1;O15143", "A0A1;Q92747"))

  members <- function(last) paste(c("A0A075B6G3", sprintf("A0A5H1ZRP%d", 1:6), last), collapse = ";")
  long <- feature_label_table(c(members("P11532"), members("H0Y304")), "protein", symbol = c("DMD", "DMD"))
  expect_identical(long$label, c("DMD (A0A075B6G3 +7)", "DMD (A0A075B6G3 +7) #2"))
  expect_identical(long$label_protein, c("A0A075B6G3 +7", "A0A075B6G3 +7 #2"))
  expect_lt(max(nchar(long$label)), 30)
})

test_that("contaminants and decoys without a symbol keep their marked ids", {
  tab <- feature_label_table(
    c("Y-FGCZCont00090", "Y-FGCZCont00124;Y-FGCZCont00007", "REV_P12345", "rev_A4UGR9", "Cont_Q3SZ57", "ADD000"),
    "protein",
    symbol = c(NA, NA, NA, NA, "", NA)
  )
  expect_identical(
    tab$label,
    c("Y-FGCZCont00090", "Y-FGCZCont00124 +1", "REV_P12345", "rev_A4UGR9", "Cont_Q3SZ57", "ADD000")
  )
  # a decoy does not take the label of its target
  both <- feature_label_table(c("P12345", "REV_P12345"), "protein", symbol = c("GENE1", "GENE1"))
  expect_identical(both$label, c("GENE1 (P12345)", "GENE1 (REV_P12345)"))
})

test_that("a symbol that only repeats the id is no symbol", {
  tab <- feature_label_table(c("P1", "P2"), "protein", symbol = c("P1", "GENE2"))
  expect_identical(tab$symbol, c(NA, "GENE2"))
  expect_identical(tab$label, c("P1", "GENE2"))
})

# ---- peptides ---------------------------------------------------------------

test_that("a peptide is labelled by gene symbol and sequence, long sequences shortened", {
  tab <- feature_label_table(
    c("P22102_TVAPMPPAQDHK", "Y-FGCZCont00090_FVSSSSSGGYGGGYGGVLTASDGLLAGNEK", "Q99755;A2A3N6_EPLSSETQYSVDTR"),
    "peptide",
    symbol = c("GART", NA, "PIP5K1A"),
    protein = c("P22102", "Y-FGCZCont00090", "Q99755;A2A3N6"),
    peptide = c("TVAPMPPAQDHK", "FVSSSSSGGYGGGYGGVLTASDGLLAGNEK", "EPLSSETQYSVDTR")
  )
  expect_identical(
    tab$label,
    c("GART TVAPMPPAQDHK", "Y-FGCZCont00090 FVSSSSSGGYGG...AGNEK", "PIP5K1A EPLSSETQYSVDTR")
  )
  expect_identical(
    tab$label_protein,
    c("P22102 TVAPMPPAQDHK", "Y-FGCZCont00090 FVSSSSSGGYGG...AGNEK", "Q99755 EPLSSETQYSVDTR")
  )
  # the whole sequence stays in the table, for hovers, downloads and search
  expect_identical(tab$peptide[2], "FVSSSSSGGYGGGYGGVLTASDGLLAGNEK")
})

test_that("peptides whose short forms coincide are told apart by longer ones", {
  # the same sequence with and without an oxidation far from both ends, and
  # two long peptides sharing start and end
  tab <- feature_label_table(
    c("a", "b", "c", "d"),
    "peptide",
    symbol = "Atp1a4",
    protein = "sp|Q9WV27|AT1A4_MOUSE",
    peptide = c(
      "VLGFCFLNLPSNFSKGFQFNTDELNFPM[15.9949]ENLCFAGLISMIDPPR",
      "VLGFCFLNLPSNFSKGFQFNTDELNFPMENLCFAGLISMIDPPR",
      "AAAAAAAAAAAAKCCCCCCCCDDDDDR",
      "AAAAAAAAAAAAKEEEEEEEEDDDDDR"
    )
  )
  expect_identical(
    tab$label,
    c(
      "Atp1a4 VLGFCFLNLPSNFSKGFQFNTDELNFPM*ENLCFAGLISMIDPPR",
      "Atp1a4 VLGFCFLNLPSNFSKGFQFNTDELNFPMENLCFAGLISMIDPPR",
      "Atp1a4 AAAAAAAAAAAAKCCCCCCCCDDDDDR",
      "Atp1a4 AAAAAAAAAAAAKEEEEEEEEDDDDDR"
    )
  )
  # two modifications of one residue differ only in the written-out mass
  mods <- feature_label_table(
    c("a", "b"),
    "peptide",
    symbol = "G",
    protein = "P1",
    peptide = c("AAM[15.9949]K", "AAM[31.9898]K")
  )
  expect_identical(mods$label, c("G AAM[15.9949]K", "G AAM[31.9898]K"))
})

test_that("one peptide of two proteins of one gene names the protein", {
  tab <- feature_label_table(
    c("P42166_SELVANNVTLPAGEQR", "P42167_SELVANNVTLPAGEQR"),
    "peptide",
    symbol = "TMPO",
    protein = c("P42166", "P42167"),
    peptide = "SELVANNVTLPAGEQR"
  )
  expect_identical(tab$label, c("TMPO SELVANNVTLPAGEQR (P42166)", "TMPO SELVANNVTLPAGEQR (P42167)"))
  expect_identical(tab$label_protein, c("P42166 SELVANNVTLPAGEQR", "P42167 SELVANNVTLPAGEQR"))
})

test_that("an explicit accession column is used where the protein id is not an accession", {
  # prolfquapp "withModified_proteinID": protein and peptide in one id
  tab <- feature_label_table(
    "O75223~SEQUENCEK",
    "peptide",
    symbol = "GGCT",
    accession = "O75223",
    peptide = "SEQUENCEK"
  )
  expect_identical(tab$label, "GGCT SEQUENCEK")
  expect_identical(tab$label_protein, "O75223 SEQUENCEK")
})

# ---- phosphosites -----------------------------------------------------------

test_that("a site is labelled by gene symbol, residue and position; without a symbol by accession_site", {
  tab <- feature_label_table(
    c("f1", "f2", "f3"),
    "phospho",
    symbol = c("SF3B1", "MAPK3", NA),
    protein = c("sp|O75533|SF3B1_HUMAN", "P27361", "P00761"),
    site = c("O75533_S129~TMIIsPER;TMIIsPERLDPFADGGK", "P27361_Y204~IADPEHDHTGFLTEyVATR", "P00761_S100~PEP"),
    residue = c("S", "Y", "S"),
    position = c(129, 204, 100)
  )
  expect_identical(tab$label, c("SF3B1 S129", "MAPK3 Y204", "P00761_S100"))
  expect_identical(tab$label_protein, c("O75533_S129", "P27361_Y204", "P00761_S100"))
  expect_identical(tab$site, c("S129", "Y204", "S100"))
})

test_that("multi-site features list their sites", {
  tab <- feature_label_table(
    c("f1", "f2"),
    "phospho",
    symbol = "MAPK3",
    protein = "P27361",
    site = c("P27361_T202_Y204~IADPEHDHTGFLtEyVATR", "P27361_T202~IADPEHDHTGFLtEYVATR")
  )
  expect_identical(tab$label, c("MAPK3 T202/Y204", "MAPK3 T202"))
  expect_identical(tab$label_protein, c("P27361_T202/Y204", "P27361_T202"))
})

test_that("one site of two proteins of one gene names the protein; decoys keep their mark", {
  # workunits 355954, 355074: TMPO S177 of P42166 and P42167
  tab <- feature_label_table(
    c("P42166_P42166_S177~X", "P42167_P42167_S177~X", "rev_A4UGR9_rev_A4UGR9_Y535~X"),
    "phospho",
    symbol = c("TMPO", "TMPO", NA),
    protein = c("P42166", "P42167", "rev_A4UGR9"),
    site = c("P42166_S177~X", "P42167_S177~X", "rev_A4UGR9_Y535~X"),
    residue = c("S", "S", "Y"),
    position = c(177, 177, 535)
  )
  expect_identical(tab$label, c("TMPO S177 (P42166)", "TMPO S177 (P42167)", "rev_A4UGR9_Y535"))
})

test_that("a peptide or site nothing is known of is labelled by its id", {
  # prolfquapp < 2.10 phospho: decoy rows without any annotation
  tab <- feature_label_table(
    c("rev_O00555_rev_O00555_S147~GssHGGtPPR_NA", "P1_S5"),
    "phospho",
    symbol = c(NA, "G1"),
    protein = c(NA, "P1"),
    site = c(NA, "P1_S5~PEP")
  )
  expect_identical(tab$label, c("rev_O00555_rev_O00555_S147~GssHGGtPPR_NA", "G1 S5"))
  expect_identical(tab$label_protein, c("rev_O00555_rev_O00555_S147~GssHGGtPPR_NA", "P1_S5"))
})

# ---- other kinds ------------------------------------------------------------

test_that("genes, transcripts and guides are their own labels", {
  for (kind in c("gene", "isoform", "guide", "sgrna")) {
    tab <- feature_label_table(
      c("GAPDH", "ST6GALNAC6_ENSG1", "ST6GALNAC6_ENSG2"),
      kind,
      symbol = c("GAPDH", "ST6GALNAC6", "ST6GALNAC6")
    )
    expect_identical(tab$label, tab$feature_id)
    expect_identical(tab$label_protein, tab$feature_id)
  }
  expect_identical(unname(feature_label_modes(tab)), "feature_id")
})

test_that("metabolomics features take their name, the id where names repeat or lack", {
  tab <- feature_label_table(
    c("CD0001", "CD0002", "CD0003", "CD0004"),
    "feature",
    symbol = c("Citrate", "Leucine", "Leucine", NA)
  )
  expect_identical(tab$label, c("Citrate", "Leucine (CD0002)", "Leucine (CD0003)", "CD0004"))
  expect_identical(tab$label_protein, tab$feature_id)
  expect_identical(feature_label_modes(tab), c(Name = "gene_name", "Feature ID" = "feature_id"))
})

test_that("labels are unique for every kind, whatever repeats", {
  ids <- sprintf("F%02d", 1:12)
  for (kind in c("protein", "peptide", "phospho", "feature", "gene")) {
    tab <- feature_label_table(
      ids,
      kind,
      symbol = rep(c("A", "A", NA), 4),
      protein = rep(c("P1", "P1;P2", "P1"), each = 4),
      peptide = rep(c("PEPTIDEK", "PEPTIDEK", "OTHERK", NA), 3),
      site = rep(c("P1_S1~X", "P1_S1~X", NA, "P1_T2~X"), 3)
    )
    expect_false(anyDuplicated(tab$label) > 0, label = paste(kind, "labels by symbol"))
    expect_false(anyDuplicated(tab$label_protein) > 0, label = paste(kind, "labels by protein"))
    expect_false(anyNA(tab$label) || anyNA(tab$label_protein))
  }
})

test_that("an empty table has the columns", {
  tab <- feature_label_table(character(0), "protein")
  expect_identical(nrow(tab), 0L)
  expect_true(all(
    c("feature_id", "kind", "symbol", "accession", "protein", "peptide", "site", "label") %in% colnames(tab)
  ))
  expect_identical(unname(feature_label_modes(tab)), "feature_id")
})

# ---- from a dataset's feature table, modes, merging -------------------------

test_that("feature_labels_from_features finds the annotation columns of both backends", {
  se_cols <- data.frame(
    row.names = c("P1_S5", "P2_T9"),
    protein_Id = c("sp|P1|A_HUMAN", "P2"),
    gene_name = c("G1", NA),
    site = c("P1_S5~PEP", "P2_T9~PEP"),
    modAA = c("S", "T"),
    posInProtein = c(5, 9),
    peptide_Id = c("PEP", "PEP")
  )
  tab <- feature_labels_from_features(se_cols, "phospho")
  expect_identical(tab$label, c("G1 S5", "P2_T9"))
  expect_identical(tab$peptide, c("PEP", "PEP"))

  h5ad_cols <- data.frame(
    row.names = c("Cont_Q3SZ57", "Q02257"),
    label_gene_symbol = c(NA, "Jup"),
    label_protein_id = c("Cont_Q3SZ57", "Q02257"),
    label_idcolumn = c("Cont_Q3SZ57", "Q02257")
  )
  expect_identical(feature_labels_from_features(h5ad_cols, "protein")$label, c("Cont_Q3SZ57", "Jup"))
  # no annotation at all, or no kind: the ids
  expect_identical(feature_labels_from_features(data.frame(row.names = c("a", "b")), NULL)$label, c("a", "b"))
})

test_that("feature_label_modes offers what the features have, the most telling first", {
  both <- feature_label_table(c("P1;P2", "P3"), "protein", symbol = c("G1", "G3"))
  expect_identical(
    feature_label_modes(both),
    c("Gene Symbol" = "gene_name", "Protein ID" = "protein_Id", "Feature ID" = "feature_id")
  )
  # plain accessions: the protein label is the id
  expect_identical(
    feature_label_modes(feature_label_table(c("P1", "P3"), "protein", symbol = c("G1", "G3"))),
    c("Gene Symbol" = "gene_name", "Feature ID" = "feature_id")
  )
  expect_identical(feature_label_modes(feature_label_table(c("P1", "P3"), "protein")), c("Feature ID" = "feature_id"))
  expect_identical(feature_label_modes(NULL), c("Feature ID" = "feature_id"))
})

test_that("a protein group's gene symbol label adds its count; its peptides and sites do not", {
  tab <- feature_label_table(
    c("P1;P2;P3", "P1;P2;P3_PEPK", "P4"),
    c("protein", "peptide", "protein"),
    symbol = c("Myh9", "Myh9", "Myh10"),
    protein = c("P1;P2;P3", "P1;P2;P3", "P4"),
    peptide = c(NA, "PEPK", NA)
  )
  expect_identical(tab$label, c("Myh9 +2", "Myh9 PEPK", "Myh10"))
  expect_identical(tab$label_protein, c("P1 +2", "P1 PEPK", "P4"))
})

test_that("feature_search_modes offers protein ids below proteins and gene symbols, the default", {
  pep <- feature_label_table(
    c("P1_a", "P1_b", "P2_c"),
    "peptide",
    symbol = c("G1", "G1", NA),
    protein = c("P1", "P1", "P2"),
    peptide = c("a", "b", "c")
  )
  expect_identical(
    feature_search_modes(pep),
    c(Feature = "feature_id", "Protein ID" = "protein_Id", "Gene Symbol" = "gene_name")
  )
  expect_identical(feature_search_default(pep), "gene_name")
  # proteins: their ids are the feature ids
  prot <- feature_label_table(c("P1", "P2"), "protein", symbol = c("G1", NA))
  expect_identical(feature_search_modes(prot), c(Feature = "feature_id", "Gene Symbol" = "gene_name"))
  # no symbols (the proteomics example, CountQC, CRISPR, metabolomics): by feature
  for (tab in list(
    feature_label_table(c("P1", "P2"), "protein"),
    feature_label_table(c("GAPDH", "ACTB"), "gene", symbol = c("GAPDH", "ACTB")),
    feature_label_table(c("g1", "g2"), "guide"),
    feature_label_table(c("CD1", "CD2"), "feature", symbol = c("Citrate", NA)),
    NULL
  )) {
    expect_identical(feature_search_modes(tab), c(Feature = "feature_id"))
    expect_identical(feature_search_default(tab), "feature_id")
  }
})

test_that("feature_search_names lists each name once, in the order of the ids given", {
  tab <- feature_label_table(
    c("ENST1", "ENST2", "ENST3", "SOLO"),
    "isoform",
    symbol = c("G1", "G1", "G2", "SOLO")
  )
  # a single-transcript gene named by its id is still found by its symbol
  expect_identical(tab$symbol, c("G1", "G1", "G2", "SOLO"))
  expect_identical(tab$label, tab$feature_id)
  expect_identical(feature_search_names(tab, "gene_name"), c("G1", "G2", "SOLO"))
  expect_identical(feature_search_names(tab, "gene_name", c("ENST3", "SOLO", "ENST1", "gone")), c("G2", "SOLO", "G1"))
  expect_identical(resolve_features("G1", tab), c("ENST1", "ENST2"))
  expect_null(feature_search_names(tab, "protein_Id"))
  expect_null(feature_search_names(tab, "feature_id"))
  expect_null(feature_search_names(tab, NULL))
  expect_null(feature_search_names(NULL, "gene_name"))
})

test_that("feature_labels_merge keeps labels unique across datasets and annotates by the first that has a feature", {
  a <- feature_label_table(c("P1", "P2"), "protein", symbol = c("G1", "G2"))
  b <- feature_label_table(
    c("P1;P9", "P2", "P3_PEPK"),
    c("protein", "protein", "peptide"),
    symbol = c("G1", "other", "G3"),
    protein = c(NA, NA, "P3"),
    peptide = c(NA, NA, "PEPK")
  )
  merged <- feature_labels_merge(list(a, NULL, b))
  expect_identical(merged$feature_id, c("P1", "P2", "P1;P9", "P3_PEPK"))
  # P1;P9 is a group: G1 +1, which tells it from P1 (G1) already
  expect_identical(merged$label, c("G1", "G2", "G1 +1", "G3 PEPK"))
  expect_identical(rownames(merged), merged$feature_id)

  expect_identical(feature_labels_merge(list(a, a)), a)
  expect_identical(feature_labels_merge(list(a)), a)
  expect_null(feature_labels_merge(list(NULL)))
})

test_that("feature_labels_merge keeps the sites of phospho features", {
  a <- feature_label_table("f1", "phospho", symbol = "G1", protein = "P1", site = "P1_S5~PEP")
  b <- feature_label_table("P1", "protein", symbol = "G1")
  merged <- feature_labels_merge(list(a, b))
  expect_identical(merged$label, c("G1 S5", "G1"))
  expect_identical(merged$label_protein, c("P1_S5", "P1"))
})

# ---- lookups ----------------------------------------------------------------

sites <- feature_label_table(
  c("P27361_P27361_T202~X", "P27361_P27361_Y204~X", "Q1;Q2"),
  c("phospho", "phospho", "protein"),
  symbol = c("MAPK3", "MAPK3", NA),
  protein = c("P27361", "P27361", NA),
  peptide = c("IADPEHDHTGFLtEYVATR", "IADPEHDHTGFLTEyVATR", NA),
  site = c("P27361_T202~X", "P27361_Y204~X", NA)
)

test_that("feature_label gives the label of a mode, the id for unknown features and the feature_id mode", {
  ids <- c("Q1;Q2", "P27361_P27361_T202~X", "unknown")
  expect_identical(feature_label(ids, sites), c("Q1 +1", "MAPK3 T202", "unknown"))
  expect_identical(feature_label(ids, sites, "protein_Id"), c("Q1 +1", "P27361_T202", "unknown"))
  expect_identical(feature_label(ids, sites, "feature_id"), ids)
  expect_identical(feature_label(ids, NULL), ids)
  expect_identical(feature_label(character(0), sites), character(0))
  expect_identical(feature_label(NULL, sites), character(0))
})

test_that("feature_label cuts long labels and keeps them unique", {
  expect_identical(
    feature_label(c("P27361_P27361_T202~X", "P27361_P27361_Y204~X", "Q1;Q2"), sites, "feature_id", width = 12),
    c("P27361_P2...", "P27361_P2... #2", "Q1;Q2")
  )
})

test_that("feature_hover carries label, id, gene, protein, peptide and site", {
  hover <- feature_hover(c("P27361_P27361_T202~X", "Q1;Q2", "unknown"), sites)
  expect_identical(
    hover[1],
    "<b>MAPK3 T202</b><br>ID: P27361_P27361_T202~X<br>Gene: MAPK3<br>Protein: P27361<br>Peptide: IADPEHDHTGFLtEYVATR<br>Site: T202"
  )
  expect_identical(hover[2], "<b>Q1 +1</b><br>ID: Q1;Q2")
  expect_identical(hover[3], "<b>unknown</b>")
  expect_identical(feature_hover("a", NULL), "<b>a</b>")
  # in the Feature ID mode the label is the id, the gene still shows
  expect_match(
    feature_hover("P27361_P27361_T202~X", sites, "feature_id"),
    "^<b>P27361_P27361_T202~X</b><br>Gene: MAPK3"
  )
  # long ids are cut
  long <- feature_label_table(strrep("A", 300), "protein", symbol = "G")
  expect_lt(nchar(feature_hover(long$feature_id, long)), 120)
})

test_that("feature_label_columns adds label and annotation behind the id column", {
  df <- data.frame(feature_id = c("Q1;Q2", "P27361_P27361_T202~X"), s1 = 1:2)
  out <- feature_label_columns(df, sites)
  expect_identical(colnames(out), c("feature_id", "label", "gene_symbol", "protein", "peptide", "site", "s1"))
  expect_identical(out$label, c("Q1 +1", "MAPK3 T202"))
  expect_identical(out$gene_symbol, c(NA, "MAPK3"))
  expect_identical(out$site, c(NA, "T202"))
  # the Feature ID mode still exports the default label; Protein ID its own
  expect_identical(feature_label_columns(df, sites, "feature_id")$label, out$label)
  expect_identical(feature_label_columns(df, sites, "protein_Id")$label, c("Q1 +1", "P27361_T202"))
  # another id column
  melted <- data.frame(Name = "s1", Feature = "P27361_P27361_T202~X", Counts = 1)
  expect_identical(
    colnames(feature_label_columns(melted, sites, id_col = "Feature")),
    c("Name", "Feature", "label", "gene_symbol", "protein", "peptide", "site", "Counts")
  )
})

test_that("feature_label_columns repeats nothing the table has and adds nothing where ids say it all", {
  de <- data.frame(
    feature_id = "P27361_P27361_T202~X",
    gene_name = "MAPK3",
    protein_Id = "P27361",
    peptide_Id = "X",
    site = "full"
  )
  expect_identical(
    colnames(feature_label_columns(de, sites)),
    c("feature_id", "label", "gene_name", "protein_Id", "peptide_Id", "site")
  )
  genes <- feature_label_table(c("GAPDH", "ACTB"), "gene")
  df <- data.frame(feature_id = c("GAPDH", "ACTB"), s1 = 1:2)
  expect_identical(feature_label_columns(df, genes), df)
  expect_identical(feature_label_columns(df, NULL), df)
  expect_identical(feature_label_columns(df[0, ], sites), df[0, ])
  expect_identical(feature_label_columns(data.frame(x = 1), sites), data.frame(x = 1))
})

test_that("feature_choices lists features by label, to be found by any of their names", {
  ch <- feature_choices(sites)
  expect_identical(colnames(ch), c("value", "label", "keys"))
  expect_identical(ch$value, sites$feature_id)
  expect_identical(ch$label, c("MAPK3 T202", "MAPK3 Y204", "Q1 +1"))
  # label and keys together hold every name, each once
  expect_identical(ch$keys[1], "P27361_P27361_T202~X P27361_T202 MAPK3 P27361 IADPEHDHTGFLtEYVATR")
  expect_identical(ch$keys[3], "Q1;Q2")
  sub <- feature_choices(sites, c("Q1;Q2", "unknown"), "feature_id")
  expect_identical(sub$value, c("Q1;Q2", "unknown"))
  expect_identical(sub$label, c("Q1;Q2", "unknown"))
  expect_identical(sub$keys, c("Q1 +1", ""))
  expect_identical(feature_choices(NULL, c("a", "b")), data.frame(value = c("a", "b"), label = c("a", "b"), keys = ""))
  expect_identical(feature_choice_options()$searchField, c("label", "keys"))
})

test_that("feature_names holds every name the features go by", {
  expect_true(all(
    c("Q1;Q2", "Q1 +1", "MAPK3 T202", "P27361_T202", "MAPK3", "P27361", "Q1", "IADPEHDHTGFLtEYVATR") %in%
      feature_names(sites)
  ))
  expect_false(anyNA(feature_names(sites)))
})
