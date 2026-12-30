# Several drugs at once. The one drug extraction is replaced by a fake, so
# these tests check only the looping, the combining and the error handling.

fake_one_drug <- function(seen = NULL, fail_for = character(0)) {
  function(input, smiles = NA_character_, pH = 7.4) {
    if (!is.null(seen)) seen[[input]] <- smiles
    if (input %in% fail_for) stop("boom", call. = FALSE)
    tab <- empty_feature_table(input)
    tab$MW <- nchar(input)                       # something that differs per drug
    attr(tab, "fu_detail") <- list(values = nchar(input))
    as_mp_features(tab, paste("note for", input))
  }
}

test_that("several drugs give one row each, in order", {
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug())

  tab <- suppressMessages(extract_mp_features(c("aspirin", "warfarin", "caffeine")))

  expect_s3_class(tab, "mp_features")
  expect_equal(nrow(tab), 3)
  expect_equal(tab$Drug, c("aspirin", "warfarin", "caffeine"))
  expect_equal(tab$MW, c(7, 8, 8))
  expect_equal(rownames(tab), c("1", "2", "3"))
})

test_that("each drug keeps its own review notes and detail", {
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug())
  tab <- suppressMessages(extract_mp_features(c("aspirin", "warfarin")))

  flags <- attr(tab, "review_flags")
  expect_length(flags, 2)
  expect_equal(flags[[1]], "note for aspirin")
  expect_equal(flags[[2]], "note for warfarin")

  details <- attr(tab, "details")
  expect_equal(names(details), c("aspirin", "warfarin"))
  expect_equal(details[["aspirin"]]$fu_detail$values, 7)
  expect_equal(details[["warfarin"]]$fu_detail$values, 8)
})

test_that("one failing drug does not stop the others", {
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug(fail_for = "bad"))

  msgs <- testthat::capture_messages(
    tab <- extract_mp_features(c("aspirin", "bad", "caffeine"))
  )

  expect_equal(nrow(tab), 3)
  expect_equal(tab$Drug, c("aspirin", "bad", "caffeine"))
  expect_false(is.na(tab$MW[1]))
  expect_true(is.na(tab$MW[2]))                  # the failed row is all NA
  expect_false(is.na(tab$MW[3]))
  expect_match(attr(tab, "review_flags")[[2]], "Extraction failed for 'bad': boom")
  expect_true(any(grepl("Done: 2 of 3 drugs extracted, 1 failed", msgs)))
  expect_true(any(grepl("bad: boom", msgs)))
})

test_that("with a single drug an error still stops the function", {
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug(fail_for = "bad"))
  expect_error(suppressMessages(extract_mp_features("bad")), "boom")
})

test_that("each drug gets its own smiles, and NA means none", {
  seen <- new.env()
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug(seen))

  suppressMessages(extract_mp_features(c("a1", "b2"), smiles = c(NA, "CCN")))
  expect_true(is.na(seen[["a1"]]))
  expect_equal(seen[["b2"]], "CCN")

  suppressMessages(extract_mp_features(c("c3", "d4"), smiles = c(NA, NA)))
  expect_true(is.na(seen[["c3"]]))
})

test_that("input is trimmed before use", {
  seen <- new.env()
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug(seen))
  suppressMessages(extract_mp_features("  aspirin "))
  expect_true("aspirin" %in% ls(seen))
})

test_that("bad input is rejected before anything is looked up", {
  expect_error(extract_mp_features(character(0)), "character vector")
  expect_error(extract_mp_features(c("aspirin", NA)), "no NA or empty")
  expect_error(extract_mp_features(c("aspirin", "")), "no NA or empty")
  expect_error(extract_mp_features(42), "character vector")
  expect_error(extract_mp_features(c("a", "b"), smiles = "CCN"), "one entry per drug")
})

test_that("the combined table can go straight into predict_mp()", {
  testthat::local_mocked_bindings(extract_one_drug = fake_one_drug())
  tab <- suppressMessages(extract_mp_features(c("aspirin", "warfarin")))
  r <- predict_mp(tab)
  expect_equal(nrow(r), 2)
  expect_equal(r$Drug, c("aspirin", "warfarin"))
})
