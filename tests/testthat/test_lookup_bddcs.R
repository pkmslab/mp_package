# Examples come from the bundled reference table (inst/extdata/bddcs_lookup.csv).

test_that("exact matches work, ignoring case and using synonyms", {
  expect_equal(lookup_bddcs("Acarbose"), 1L)
  expect_equal(lookup_bddcs("ACARBOSE"), 1L)
  expect_equal(lookup_bddcs("  acarbose "), 1L)
  expect_equal(lookup_bddcs("Paracetamol"), 1L)   # half of "Acetaminophen; Paracetamol"
  expect_equal(lookup_bddcs("Warfarin"), 2L)
})

test_that("an exact match wins over longer partial matches", {
  # "Dabigatran" (class 3) must not be mixed up with "Dabigatran Etexilate" (class 1)
  expect_equal(lookup_bddcs("Dabigatran"), 3L)
  expect_equal(lookup_bddcs_detail("Dabigatran")$match_type, "exact")
})

test_that("a name inside a longer reference name matches partially", {
  # reference table lists "Abacavir Sulfate" and "Sertraline Hydrochloride"
  expect_equal(lookup_bddcs("Abacavir"), lookup_bddcs("Abacavir Sulfate"))
  expect_equal(lookup_bddcs("Sertraline"), 1L)

  d <- lookup_bddcs_detail("sertraline")
  expect_equal(d$match_type, "partial")
  expect_equal(d$matched, "Sertraline Hydrochloride")
})

test_that("several partial matches with the same class are accepted", {
  # three isosorbide entries, all class 1
  expect_equal(lookup_bddcs("Isosorbide"), 1L)
  expect_equal(lookup_bddcs_detail("Isosorbide")$match_type, "partial")
})

test_that("partial matches with conflicting classes return NA, not a guess", {
  # "Morphine hydrochloride" (1) and "Morphine 6-Glucuronide" (3)
  d <- lookup_bddcs_detail("Morphine")
  expect_true(is.na(d$class))
  expect_equal(d$match_type, "ambiguous")
  expect_true(all(c("Morphine hydrochloride", "Morphine 6-Glucuronide") %in% d$matched))
  expect_true(is.na(lookup_bddcs("Morphine")))
})

test_that("partial matching uses whole words only", {
  # "mono" is inside "Mononitrate" but is not a word of its own
  expect_true(is.na(lookup_bddcs("mono")))
})

test_that("very short names and bare salt words are never matched partially", {
  expect_true(is.na(lookup_bddcs("pro")))
  expect_true(is.na(lookup_bddcs("Hydrobromide")))
  expect_equal(lookup_bddcs_detail("Hydrobromide")$match_type, "none")
})

test_that("unknown names give NA", {
  expect_true(is.na(lookup_bddcs("Notadrugname")))
  expect_equal(lookup_bddcs_detail("Notadrugname")$match_type, "none")
})

test_that("bad input is rejected", {
  expect_error(lookup_bddcs(c("a", "b")), "single non-empty")
  expect_error(lookup_bddcs(""), "single non-empty")
  expect_error(lookup_bddcs(NA_character_), "single non-empty")
})
