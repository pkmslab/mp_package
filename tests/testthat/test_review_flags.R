# summarize_review_flags() with minimal fake step outputs (no network, no Python)

base_inputs <- function(chembl_status = "ok") {
  list(
    resolved   = list(cas = "1-1-1", chembl_status = chembl_status),
    props      = list(mw = 1, logp = 1, psa = 1, hbd = 1, hba = 1),
    pka_result = list(
      pka_acid = NA_real_, pka_base = NA_real_,
      all_sites = data.frame(kept = logical(0), direction = character(0))
    ),
    fu_result  = list(n_values = 1L, fu_median = 0.5, flagged = FALSE)
  )
}

run_flags <- function(inp, bddcs_class, bddcs_detail = NULL) {
  summarize_review_flags(inp$resolved, inp$props, inp$pka_result,
                         inp$fu_result, bddcs_class, bddcs_detail)
}

test_that("a PubChem only result caused by a ChEMBL failure is flagged", {
  flags <- run_flags(base_inputs("unreachable"), 1L)
  expect_true(any(grepl("ChEMBL did not respond", flags)))

  flags_ok <- run_flags(base_inputs("ok"), 1L)
  expect_false(any(grepl("ChEMBL did not respond", flags_ok)))

  flags_nomatch <- run_flags(base_inputs("no_match"), 1L)
  expect_false(any(grepl("ChEMBL did not respond", flags_nomatch)))
})

test_that("a partial BDDCS match is flagged with the matched name", {
  flags <- run_flags(
    base_inputs(), 1L,
    list(class = 1L, match_type = "partial", matched = "Sertraline Hydrochloride")
  )
  expect_true(any(grepl("partial name match \\(Sertraline Hydrochloride\\)", flags)))
})

test_that("an ambiguous BDDCS match is flagged and asks for manual entry", {
  flags <- run_flags(
    base_inputs(), NA_integer_,
    list(class = NA_integer_, match_type = "ambiguous",
         matched = c("Morphine hydrochloride", "Morphine 6-Glucuronide"))
  )
  expect_true(any(grepl("several reference entries", flags)))
  expect_true(any(grepl("Enter the class manually", flags)))
})

test_that("no BDDCS match keeps the original wording", {
  flags <- run_flags(
    base_inputs(), NA_integer_,
    list(class = NA_integer_, match_type = "none", matched = character(0))
  )
  expect_true(any(grepl("BDDCS class not found", flags)))
})

test_that("an exact BDDCS match adds no BDDCS flag", {
  flags <- run_flags(
    base_inputs(), 1L,
    list(class = 1L, match_type = "exact", matched = "Acarbose")
  )
  expect_false(any(grepl("BDDCS", flags)))
})
