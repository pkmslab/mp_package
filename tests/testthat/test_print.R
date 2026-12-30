# How the tables look when printed. Values are only rounded for display.

make_features <- function(flags = character(0), drug = "SERTRALINE") {
  tab <- empty_feature_table(drug)
  tab$SMILES <- "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21"
  tab$CAS <- "79617-96-2"; tab$ChEMBL_ID <- "CHEMBL809"
  tab$MW <- 306.2411; tab$LogP <- 5.18123; tab$PSA <- 12.03; tab$HBD <- 1L; tab$HBA <- 1L
  tab$pKa_base <- 9.43471; tab$Fu <- 0.001; tab$Type <- "BASE"
  tab$LogD74 <- 3.141299; tab$Fraction_neutral <- 0.009147428
  as_mp_features(tab, flags)
}

shown <- function(x) capture.output(print(x))
has <- function(out, text) any(grepl(text, out, fixed = TRUE))

test_that("one drug prints as labelled groups with shortened, rounded values", {
  tab <- make_features("something to check")
  out <- shown(tab)

  expect_true(has(out, "SERTRALINE  |  CAS 79617-96-2  |  CHEMBL809"))
  expect_true(has(out, "MW 306.2 | LogP 5.18 | PSA 12.0 | HBD 1 | HBA 1"))
  expect_true(has(out, "Type BASE | pKa acid NA | pKa base 9.43"))
  expect_true(has(out, "Fraction neutral 0.0091 | LogD74 3.14"))
  expect_true(has(out, "Fu 0.001 | BDDCS class NA"))
  expect_true(has(out, "Review notes:"))
  expect_true(has(out, "- something to check"))
  expect_true(has(out, "View(table)"))

  smiles_line <- out[grepl("^SMILES", out)]
  expect_true(grepl("\\.\\.\\.$", smiles_line))
  expect_lte(nchar(smiles_line), 12 + 60)
})

test_that("printing never changes the stored values", {
  tab <- make_features()
  smiles_before <- tab$SMILES
  invisible(shown(tab))
  expect_equal(tab$LogP, 5.18123)
  expect_equal(tab$Fraction_neutral, 0.009147428)
  expect_identical(tab$SMILES, smiles_before)
  expect_gt(nchar(tab$SMILES), 60)
})

test_that("no notes and missing values print sensibly", {
  expect_true(has(shown(make_features()), "No review notes."))

  empty <- as_mp_features(empty_feature_table("madeupdrug"), "x")
  out <- shown(empty)
  expect_true(has(out, "madeupdrug  |  CAS NA  |  NA"))
  expect_true(has(out, "MW NA | LogP NA | PSA NA | HBD NA | HBA NA"))
})

test_that("several drugs print as a compact table with notes per drug", {
  a <- make_features("note for a", drug = "DRUG_A")
  b <- make_features(character(0), drug = "DRUG_B")
  tab <- combine_feature_tables(list(a, b))
  out <- shown(tab)

  expect_true(has(out, "Drug"))
  expect_true(has(out, "Frac_neutral"))
  expect_true(has(out, "DRUG_A"))
  expect_true(has(out, "DRUG_B"))
  expect_false(has(out, "79617-96-2"))                 # CAS hidden
  expect_false(has(out, "CN[C@H]1CC"))                 # SMILES hidden
  expect_true(has(out, "DRUG_A:"))
  expect_true(has(out, "- note for a"))
  expect_false(has(out, "DRUG_B:"))                    # no notes, no heading
  expect_true(has(out, "View(table)"))
})

test_that("a table with columns removed falls back to plain printing", {
  tab <- make_features()
  small <- tab[, c("Drug", "Fu")]
  out <- shown(small)
  expect_true(has(out, "SERTRALINE"))
  expect_true(has(out, "0.001"))
})

test_that("predictions print rounded, with notes below the table", {
  pred <- structure(
    data.frame(Drug = "x", XGBoost = 0.123456, Phase_Distribution = 12.3456,
               Log_PD = NA_real_, Koshimichi = 0.000123456, Meskin_Lien = 1.5,
               notes = "Fu missing: some methods not computed",
               stringsAsFactors = FALSE),
    class = c("mp_predictions", "data.frame")
  )
  out <- shown(pred)

  expect_true(has(out, "0.123"))
  expect_true(has(out, "12.3"))
  expect_true(has(out, "0.000123"))
  expect_false(has(out, "0.123456"))
  expect_true(has(out, "Notes:"))
  expect_true(has(out, "- x: Fu missing: some methods not computed"))
  expect_equal(pred$XGBoost, 0.123456)                  # stored value unchanged
})

test_that("predict_mp() returns a table that prints this way", {
  row <- data.frame(Drug = "test", MW = 180.16, LogP = 1.31, PSA = 63.6, HBD = 1,
                    HBA = 3, pKa_acid = 3.5, pKa_base = NA, Fu = 0.2,
                    LogD74 = -1.5, Type = "acid", BDDCS_class = 3,
                    stringsAsFactors = FALSE)
  r <- predict_mp(row)
  expect_s3_class(r, "mp_predictions")
  expect_true(is.data.frame(r))
  expect_equal(names(r), c("Drug", "XGBoost", "Phase_Distribution", "Log_PD",
                           "Koshimichi", "Meskin_Lien", "notes"))
  expect_true(has(shown(r), "test"))
})
