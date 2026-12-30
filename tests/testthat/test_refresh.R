# Editing LogP or a pKa keeps LogD74, Type and Fraction_neutral up to date.

PH <- 7.4

# A basic drug: pKa_base 9.4, LogP 3
base_drug <- function(drug = "DRUG") {
  fn <- 1 / (1 + 10^(9.4 - PH))
  tab <- data.frame(
    Drug = drug, SMILES = "CCN", CAS = NA_character_, ChEMBL_ID = "X",
    MW = 300, LogP = 3, PSA = 40, HBD = 1, HBA = 2,
    pKa_acid = NA_real_, pKa_base = 9.4, Fu = 0.2, Type = "BASE",
    LogD74 = 3 + log10(fn), Fraction_neutral = fn, BDDCS_class = 1,
    stringsAsFactors = FALSE
  )
  as_mp_features(tab, character(0), pH = PH)
}

fn_base <- function(pka) 1 / (1 + 10^(pka - PH))

test_that("an unedited table is left alone", {
  tab <- base_drug()
  res <- derive_updates(tab)
  expect_equal(res$table$LogD74, tab$LogD74)
  expect_length(res$notes[[1]], 0)
})

test_that("editing LogP updates LogD74 and says so", {
  tab <- base_drug()
  tab$LogP <- 4.5
  res <- derive_updates(tab)

  expect_equal(res$table$LogD74, 4.5 + log10(fn_base(9.4)))
  expect_equal(res$table$Type, "BASE")
  expect_equal(res$table$Fraction_neutral, fn_base(9.4))
  expect_match(res$notes[[1]], "Edited LogP 3 -> 4.5")
  expect_match(res$notes[[1]], "Recalculated: LogD74")
})

test_that("editing a pKa updates Type, Fraction_neutral and LogD74", {
  tab <- base_drug()
  tab$pKa_base <- 8
  tab$pKa_acid <- 4
  res <- derive_updates(tab)

  expected_fn <- fn_base(8) * (1 / (1 + 10^(PH - 4)))
  expect_equal(res$table$Type, "ZWITTERION")
  expect_equal(res$table$Fraction_neutral, expected_fn)
  expect_equal(res$table$LogD74, 3 + log10(expected_fn))
  expect_match(res$notes[[1]], "pKa_base 9.4 -> 8")
  expect_match(res$notes[[1]], "Type BASE -> ZWITTERION")
})

test_that("removing both pKa values makes the drug neutral", {
  tab <- base_drug()
  tab$pKa_base <- NA_real_
  res <- derive_updates(tab)
  expect_equal(res$table$Type, "NEUTRAL")
  expect_equal(res$table$Fraction_neutral, 1)
  expect_equal(res$table$LogD74, 3)
})

test_that("a LogD74 typed by hand is kept", {
  tab <- base_drug()
  tab$LogP <- 4.5
  tab$LogD74 <- 1.23
  res <- derive_updates(tab)
  expect_equal(res$table$LogD74, 1.23)
  expect_match(res$notes[[1]], "Typed by hand, so kept as it is: LogD74")
  expect_false(grepl("Recalculated", res$notes[[1]]))
})

test_that("a Type typed by hand is kept when a pKa changes", {
  tab <- base_drug()
  tab$pKa_base <- 8
  tab$Type <- "acid"
  res <- derive_updates(tab)
  expect_equal(res$table$Type, "acid")
  expect_equal(res$table$Fraction_neutral, fn_base(8))
  expect_match(res$notes[[1]], "kept as it is: Type")
})

test_that("a table without the record of original values is used as it is", {
  tab <- base_drug()
  attr(tab, "original_values") <- NULL
  tab$LogP <- 4.5
  res <- derive_updates(tab)
  expect_equal(res$table$LogD74, tab$LogD74)
  expect_length(res$notes[[1]], 0)

  # same after selecting rows, which drops the hidden record
  two <- combine_feature_tables(list(base_drug("A"), base_drug("B")))
  one <- two[2, ]
  one$LogP <- 4.5
  expect_equal(derive_updates(one)$table$LogD74, one$LogD74)
})

test_that("only the edited row changes in a several-drug table", {
  tab <- combine_feature_tables(list(base_drug("A"), base_drug("B")))
  tab$LogP[2] <- 5
  res <- derive_updates(tab)

  expect_length(res$notes[[1]], 0)
  expect_match(res$notes[[2]], "Edited LogP 3 -> 5")
  expect_equal(res$table$LogD74[1], tab$LogD74[1])
  expect_equal(res$table$LogD74[2], 5 + log10(fn_base(9.4)))
})

test_that("an empty table filled in by hand gets its calculated columns", {
  tab <- as_mp_features(empty_feature_table("mystery"), "x")
  tab$LogP <- 2
  tab$pKa_base <- 9
  res <- derive_updates(tab)
  expect_equal(res$table$Type, "BASE")
  expect_equal(res$table$Fraction_neutral, fn_base(9))
  expect_equal(res$table$LogD74, 2 + log10(fn_base(9)))

  # LogP alone, with no pKa information, cannot give a LogD74
  tab2 <- as_mp_features(empty_feature_table("mystery"), "x")
  tab2$LogP <- 2
  expect_true(is.na(derive_updates(tab2)$table$LogD74))
})

test_that("refresh_features() updates the table and records the note", {
  tab <- base_drug()
  tab$LogP <- 4.5
  out <- refresh_features(tab)

  expect_s3_class(out, "mp_features")
  expect_equal(out$LogD74, 4.5 + log10(fn_base(9.4)))
  expect_match(attr(out, "review_flags")[[1]], "Edited LogP", all = FALSE)

  # a second call has nothing left to do
  expect_message(again <- refresh_features(out), "Nothing to update")
  expect_equal(again$LogD74, out$LogD74)
  expect_equal(length(attr(again, "review_flags")[[1]]), 1)
})

test_that("refresh_features() says when nothing was edited, and checks its input", {
  expect_message(refresh_features(base_drug()), "Nothing to update")
  expect_error(refresh_features("aspirin"), "data frame")
})

test_that("predict_mp() uses the updated values and mentions the edit", {
  tab <- base_drug()
  tab$LogP <- 4.5

  manual <- tab
  attr(manual, "original_values") <- NULL
  manual$LogD74 <- 4.5 + log10(fn_base(9.4))

  auto <- predict_mp(tab)
  by_hand <- predict_mp(manual)
  cols <- c("XGBoost", "Phase_Distribution", "Log_PD", "Koshimichi", "Meskin_Lien")
  expect_equal(as.data.frame(auto)[cols], as.data.frame(by_hand)[cols])

  expect_match(auto$notes, "Edited LogP 3 -> 4.5")
  expect_true(is.na(by_hand$notes) || !grepl("Edited", by_hand$notes))
})

test_that("an unedited table predicts exactly as before", {
  tab <- base_drug()
  plain <- tab
  attr(plain, "original_values") <- NULL
  cols <- c("XGBoost", "Phase_Distribution", "Log_PD", "Koshimichi", "Meskin_Lien")
  expect_equal(as.data.frame(predict_mp(tab))[cols], as.data.frame(predict_mp(plain))[cols])
})

test_that("printing a table with an edit warns that the table is not updated yet", {
  tab <- base_drug()
  tab$LogP <- 4.5
  out <- capture.output(print(tab))
  expect_true(any(grepl("Edited LogP 3 -> 4.5", out, fixed = TRUE)))
  expect_true(any(grepl("refresh_features", out, fixed = TRUE)))
  # printing does not change the table
  expect_equal(tab$LogD74, 3 + log10(fn_base(9.4)))
})

test_that("combine_feature_tables() keeps one record per drug and not in details", {
  tab <- combine_feature_tables(list(base_drug("A"), base_drug("B")))
  snap <- attr(tab, "original_values")
  expect_equal(nrow(snap), 2)
  expect_equal(snap$LogP, c(3, 3))
  expect_false("original_values" %in% names(attr(tab, "details")[[1]]))
})
