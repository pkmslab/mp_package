# Not found drugs, the optional SMILES argument, and the Fu review note.
# Nothing here touches the network or Python: every step is replaced by a fake.

feature_columns <- c("Drug", "SMILES", "CAS", "ChEMBL_ID", "MW", "LogP", "PSA",
                     "HBD", "HBA", "pKa_acid", "pKa_base", "Fu", "Type",
                     "LogD74", "Fraction_neutral", "BDDCS_class")

not_found <- function(input) stop(compound_not_found_condition(input))


# resolve_compound(): the two kinds of "could not resolve"

test_that("a compound in neither database signals a classed error", {
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) NULL,
    query_pubchem_by_name = function(name) NULL
  )
  expect_error(suppressMessages(resolve_compound("madeupdrug")),
               class = "mp_compound_not_found")
  expect_error(suppressMessages(resolve_compound("madeupdrug")),
               "either ChEMBL or PubChem")
})

test_that("a ChEMBL outage is NOT reported as 'not found'", {
  unreachable <- structure(list(error = "HTTP 504", status = 504L, attempts = 3L),
                           class = "chembl_unreachable")
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) unreachable,
    query_pubchem_by_name = function(name) NULL
  )
  outcome <- tryCatch(
    suppressMessages(resolve_compound("madeupdrug")),
    mp_compound_not_found = function(e) "not found",
    error = function(e) "other error"
  )
  expect_equal(outcome, "other error")
})

# extract_mp_features(): not found


test_that("a drug that is not found gives a one-row table of NAs", {
  testthat::local_mocked_bindings(resolve_compound = not_found)

  msgs <- testthat::capture_messages(tab <- extract_mp_features("madeupdrug"))

  expect_equal(nrow(tab), 1)
  expect_equal(names(tab), feature_columns)
  expect_equal(tab$Drug, "madeupdrug")
  expect_true(all(is.na(tab[, setdiff(feature_columns, "Drug")])))
  expect_true(any(grepl("was not found in ChEMBL or PubChem", msgs)))
  expect_true(any(grepl("smiles =", msgs)))
})

test_that("a CAS number that is not found is kept in the CAS column", {
  testthat::local_mocked_bindings(resolve_compound = not_found)
  tab <- suppressMessages(extract_mp_features("12-34-5"))
  expect_equal(tab$CAS, "12-34-5")
})

test_that("the empty table can be filled in and passed to predict_mp()", {
  testthat::local_mocked_bindings(resolve_compound = not_found)
  tab <- suppressMessages(extract_mp_features("madeupdrug"))

  tab$MW <- 300; tab$LogP <- 2; tab$PSA <- 50; tab$HBD <- 1; tab$HBA <- 3
  tab$pKa_acid <- 4; tab$Fu <- 0.3; tab$LogD74 <- -1; tab$Type <- "acid"
  tab$BDDCS_class <- 2

  r <- predict_mp(tab)
  expect_equal(r$Drug, "madeupdrug")
  expect_false(is.na(r$Phase_Distribution))
  expect_false(is.na(r$Meskin_Lien))
})

test_that("predict_mp() does not invent an XGBoost value for an empty table", {
  testthat::local_mocked_bindings(resolve_compound = not_found)
  tab <- suppressMessages(extract_mp_features("madeupdrug"))

  r <- predict_mp(tab)
  expect_true(all(is.na(r[, c("XGBoost", "Phase_Distribution", "Log_PD",
                              "Koshimichi", "Meskin_Lien")])))
  expect_match(r$notes, "XGBoost not computed")
})


# extract_mp_features(): the optional smiles argument


# Fake pipeline steps. `seen` records what the pKa step was given.
mock_pipeline <- function(seen) {
  list(
    extract_physical_properties = function(resolved) {
      list(mw = 100, logp = 1, psa = 20, hbd = 1L, hba = 2L, sources = NULL)
    },
    extract_pka = function(smiles, ...) {
      seen$smiles <- smiles
      list(pka_acid = NA_real_, pka_base = 9,
           all_sites = data.frame(kept = TRUE, direction = "BASE",
                                  stringsAsFactors = FALSE))
    },
    calculate_fraction_neutral = function(pka_result, pH) 0.5,
    calculate_logd = function(logp, pka_result, pH) 0.7,
    lookup_bddcs_detail = function(name) {
      list(class = NA_integer_, match_type = "none", matched = character(0))
    }
  )
}

test_that("smiles is used when the drug is not found", {
  seen <- new.env()
  m <- mock_pipeline(seen)
  testthat::local_mocked_bindings(
    resolve_compound = not_found,
    extract_physical_properties = m$extract_physical_properties,
    extract_pka = m$extract_pka,
    calculate_fraction_neutral = m$calculate_fraction_neutral,
    calculate_logd = m$calculate_logd,
    lookup_bddcs_detail = m$lookup_bddcs_detail
  )

  msgs <- testthat::capture_messages(
    tab <- extract_mp_features("madeupdrug", smiles = "CCN")
  )

  expect_equal(seen$smiles, "CCN")
  expect_equal(tab$Drug, "madeupdrug")
  expect_equal(tab$SMILES, "CCN")
  expect_equal(tab$MW, 100)
  expect_equal(tab$Type, "BASE")
  expect_true(is.na(tab$Fu))
  expect_true(any(grepl("SMILES you supplied", msgs)))
})

test_that("smiles is ignored when the drug is found", {
  seen <- new.env()
  m <- mock_pipeline(seen)
  found <- list(smiles = "CC(=O)O", cas = "64-19-7", chembl_id = NA_character_,
                pubchem_cid = "176", source = "pubchem",
                matched_name = "acetic acid", chembl_status = "no_match")
  testthat::local_mocked_bindings(
    resolve_compound = function(input) found,
    extract_physical_properties = m$extract_physical_properties,
    extract_pka = m$extract_pka,
    calculate_fraction_neutral = m$calculate_fraction_neutral,
    calculate_logd = m$calculate_logd,
    lookup_bddcs_detail = m$lookup_bddcs_detail
  )

  msgs <- testthat::capture_messages(
    tab <- extract_mp_features("acetic acid", smiles = "CCN")
  )

  expect_equal(seen$smiles, "CC(=O)O")      # the found structure, not the supplied one
  expect_equal(tab$SMILES, "CC(=O)O")
  expect_true(any(grepl("`smiles` was ignored", msgs)))
})

test_that("a bad smiles argument is rejected before anything is looked up", {
  expect_error(extract_mp_features("aspirin", smiles = 5), "single non-empty")
  expect_error(extract_mp_features("aspirin", smiles = ""), "single non-empty")
  expect_error(extract_mp_features("aspirin", smiles = c("C", "CC")), "single non-empty")
})


# Review notes


fu_flag_inputs <- function(values) {
  list(
    resolved   = list(cas = "1-1-1", chembl_status = "ok", source = "chembl",
                      matched_name = "X"),
    props      = list(mw = 1, logp = 1, psa = 1, hbd = 1, hba = 1),
    pka_result = list(
      pka_acid = NA_real_, pka_base = NA_real_,
      all_sites = data.frame(kept = logical(0), direction = character(0))
    ),
    fu_result  = list(n_values = length(values), fu_values = values,
                      fu_median = stats::median(values), flagged = FALSE)
  )
}

test_that("several Fu values are listed, with the median named", {
  inp <- fu_flag_inputs(c(0.30, 0.12, 0.15))
  flags <- summarize_review_flags(inp$resolved, inp$props, inp$pka_result,
                                  inp$fu_result, 1L,
                                  list(class = 1L, match_type = "exact", matched = "X"))
  fu_flag <- flags[grepl("Fu measurements found", flags)]

  expect_length(fu_flag, 1)
  expect_match(fu_flag, "0.12, 0.15, 0.3")
  expect_match(fu_flag, "median \\(0.15\\)")
  expect_match(fu_flag, "set the Fu column to any of these")
  expect_false(grepl("select_fu_value", fu_flag))
})

test_that("a single Fu value adds no Fu list note", {
  inp <- fu_flag_inputs(0.2)
  flags <- summarize_review_flags(inp$resolved, inp$props, inp$pka_result,
                                  inp$fu_result, 1L,
                                  list(class = 1L, match_type = "exact", matched = "X"))
  expect_false(any(grepl("Fu measurements found", flags)))
})

test_that("a user-supplied structure is flagged", {
  inp <- fu_flag_inputs(0.2)
  inp$resolved$source <- "user_smiles"
  flags <- summarize_review_flags(inp$resolved, inp$props, inp$pka_result,
                                  inp$fu_result, 1L,
                                  list(class = 1L, match_type = "exact", matched = "X"))
  expect_true(any(grepl("SMILES you supplied", flags)))
})

test_that("the Fu list is shortened when there are many values", {
  expect_equal(format_fu_options(c(0.5, 0.25, 0.25)), "0.25, 0.5")
  long <- format_fu_options(seq(0.01, 0.12, by = 0.01))   # 12 distinct values
  expect_match(long, "\\.\\.\\. \\(2 more\\)")
})
