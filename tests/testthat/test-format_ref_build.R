test_that("format_ref_build formats a GENCODE human reference build path", {
  out <- format_ref_build("Homo_sapiens/GENCODE/GRCh38.p13/Annotation/Release_42-2023-01-30")
  expect_match(out, "GENCODE")
  expect_match(out, "human")
  expect_match(out, "GRCh38\\.p13")
  expect_match(out, "Release 42")
})

test_that("format_ref_build formats a GENCODE mouse reference build path", {
  out <- format_ref_build("Mus_musculus/GENCODE/GRCm39/Annotation/Release_M31-2023-01-30")
  expect_match(out, "GENCODE")
  expect_match(out, "mouse")
  expect_match(out, "GRCm39")
  expect_match(out, "Release M31")
})

test_that("format_ref_build returns a non-path string unchanged", {
  expect_equal(format_ref_build("GRCh38.p13"), "GRCh38.p13")
  expect_equal(format_ref_build("the reference genome"), "the reference genome")
})

test_that("format_ref_build converts species underscores to spaces for unknown species", {
  out <- format_ref_build("Rattus_norvegicus/Ensembl/Rnor_6.0/Annotation/Release_104")
  expect_match(out, "Rattus norvegicus")
})

test_that("format_ref_build omits the release suffix when not present", {
  out <- format_ref_build("Homo_sapiens/GENCODE/GRCh38.p13/Annotation")
  expect_false(grepl("Release", out))
})
