# ============================================================================
# resolve_features / resolve_feature_text — feature ids for the names a user
# picked, typed or pasted, looked up in the dataset's label table.
# ============================================================================

peptides <- feature_label_table(
  c("P1_PEPA", "P1_PEPB", "P2;P3_PEPC", "GENE_B"),
  c("peptide", "peptide", "peptide", "protein"),
  symbol = c("GENE_A", "GENE_A", "GENE_B", NA),
  protein = c("sp|P1|A_HUMAN", "sp|P1|A_HUMAN", "P2;P3", NA),
  peptide = c("PEPA", "PEPB", "PEPC", NA)
)

test_that("a feature id stands for itself, also when other features go by that name", {
  expect_identical(resolve_features(c("P1_PEPB", "P1_PEPA"), peptides), c("P1_PEPB", "P1_PEPA"))
  # "GENE_B" is a feature id and the symbol of another feature
  expect_identical(resolve_features("GENE_B", peptides), "GENE_B")
  expect_identical(resolve_features("gene_b", peptides), c("P2;P3_PEPC", "GENE_B"))
})

test_that("a gene symbol, accession or protein id gives all its features, ignoring case", {
  expect_identical(resolve_features("GENE_A", peptides), c("P1_PEPA", "P1_PEPB"))
  expect_identical(resolve_features("gene_a", peptides), c("P1_PEPA", "P1_PEPB"))
  expect_identical(resolve_features("P1", peptides), c("P1_PEPA", "P1_PEPB"))
  expect_identical(resolve_features("sp|P1|A_HUMAN", peptides), c("P1_PEPA", "P1_PEPB"))
  expect_identical(resolve_features("P2;P3", peptides), "P2;P3_PEPC")
})

test_that("a label or a peptide sequence gives its feature", {
  expect_identical(resolve_features("GENE_A PEPB", peptides), "P1_PEPB")
  expect_identical(resolve_features("P1 PEPA", peptides), "P1_PEPA")
  expect_identical(resolve_features("pepc", peptides), "P2;P3_PEPC")
})

test_that("names are resolved in their order, once, and unknown ones returned as entered", {
  expect_identical(
    resolve_features(c("P2", "nothing", "GENE_A", "P1_PEPA", "", NA), peptides),
    c("P2;P3_PEPC", "nothing", "P1_PEPA", "P1_PEPB")
  )
  expect_identical(resolve_features(character(0), peptides), character(0))
  expect_identical(resolve_features(NULL, peptides), character(0))
})

test_that("without a label table the names are returned as entered", {
  expect_identical(resolve_features(c("a", "b", "a", ""), NULL), c("a", "b"))
})

test_that("resolve_feature_text splits at commas, line breaks and spaces, but keeps a label whole", {
  expect_identical(resolve_feature_text("GENE_A P2", peptides), c("P1_PEPA", "P1_PEPB", "P2;P3_PEPC"))
  expect_identical(resolve_feature_text("P1_PEPA,P2/x\n\tGENE_B", peptides), c("P1_PEPA", "P2;P3_PEPC", "x", "GENE_B"))
  # "GENE_A PEPB" is one label, not the gene and a peptide
  expect_identical(resolve_feature_text("GENE_A PEPB", peptides), "P1_PEPB")
  expect_identical(resolve_feature_text("GENE_A PEPB\nP1 PEPA, pepc", peptides), c("P1_PEPB", "P1_PEPA", "P2;P3_PEPC"))
  # labels separated by spaces only
  expect_identical(resolve_feature_text("gene_a pepb  P1 PEPA pepc", peptides), c("P1_PEPB", "P1_PEPA", "P2;P3_PEPC"))
  # a gene followed by something that is no label of it: the gene's features
  expect_identical(resolve_feature_text("GENE_A nothing", peptides), c("P1_PEPA", "P1_PEPB", "nothing"))
})

test_that("resolve_feature_text keeps multi-site and disambiguated labels and ids with a slash whole", {
  sites <- feature_label_table(
    c("f1", "f2", "a/b", "f4", "f5"),
    c("phospho", "phospho", "protein", "phospho", "phospho"),
    symbol = c("MAPK3", "MAPK3", NA, "TMPO", "TMPO"),
    protein = c("P27361", "P27361", NA, "P42166;Q1", "P42167"),
    site = c("P27361_T202_Y204~X", "P27361_T202~X", NA, "P42166_S177~X", "P42167_S177~X")
  )
  expect_identical(resolve_feature_text("MAPK3 T202/Y204", sites), "f1")
  expect_identical(resolve_feature_text("MAPK3 T202, a/b", sites), c("f2", "a/b"))
  expect_identical(resolve_feature_text("P27361_T202/Y204", sites), "f1")
  expect_identical(resolve_feature_text("MAPK3", sites), c("f1", "f2"))
  expect_identical(sites$label[4:5], c("TMPO S177 (P42166 +1)", "TMPO S177 (P42167)"))
  expect_identical(
    resolve_feature_text("tmpo s177 (p42166 +1) MAPK3 T202 TMPO S177 (P42167) a/b", sites),
    c("f4", "f2", "f5", "a/b")
  )
})

test_that("resolve_feature_text takes empty input and no label table", {
  expect_identical(resolve_feature_text(NULL, peptides), character(0))
  expect_identical(resolve_feature_text("", peptides), character(0))
  expect_identical(resolve_feature_text(NA_character_, peptides), character(0))
  expect_identical(resolve_feature_text(" \n ", peptides), character(0))
  expect_identical(resolve_feature_text("a b,c\nd/e", NULL), c("a", "b", "c", "d", "e"))
})
