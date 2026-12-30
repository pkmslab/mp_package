# How the feature table and the predictions look when printed.
#
# Both are ordinary data frames underneath (so $, [], View(), write.csv() and
# predict_mp() work as usual). Only the printing is different: long values are
# shortened and numbers are rounded *for display*. The stored values are never
# changed.

#' Mark a table as a feature table and store its review notes
#'
#' Internal helper. Adds the class `mp_features` (used for printing) and the
#' `review_flags` attribute: a list with one character vector of review notes
#' per row.
#'
#' @param table A data frame of features.
#' @param flags A character vector of review notes (recycled to every row).
#' @param pH The pH the calculated columns were made at, remembered together
#'   with the original LogP and pKa values (see `refresh-features.R`).
#' @return `table`, with class `c("mp_features", "data.frame")`.
#' @noRd
as_mp_features <- function(table, flags = character(0), pH = 7.4) {
  attr(table, "review_flags") <- rep(list(flags), nrow(table))
  attr(table, "original_values") <- snapshot_original_values(table, pH)
  class(table) <- c("mp_features", setdiff(class(table), "mp_features"))
  table
}

# Columns the printed layouts need
FEATURE_PRINT_COLUMNS <- c("Drug", "SMILES", "CAS", "ChEMBL_ID", "MW", "LogP",
                           "PSA", "HBD", "HBA", "pKa_acid", "pKa_base", "Fu",
                           "Type", "LogD74", "Fraction_neutral", "BDDCS_class")

#' Print a feature table
#'
#' One drug is shown as labelled groups, several drugs as a compact table
#' (without the long SMILES, CAS and ChEMBL ID columns), each followed by its
#' review notes. If columns have been removed, the plain data-frame printing
#' is used instead. Use `View(table)` for the full table.
#'
#' @param x A table from [extract_mp_features()].
#' @param ... Passed on to the plain dataframe printing when it is used.
#' @return `x`, invisibly.
#' @noRd
#' @export
print.mp_features <- function(x, ...) {
  if (!all(FEATURE_PRINT_COLUMNS %in% names(x)) || nrow(x) == 0) {
    return(NextMethod())
  }

  flags <- add_pending_notes(x, attr(x, "review_flags"))
  if (nrow(x) == 1) {
    print_features_single(x, if (is.null(flags)) NULL else flags[[1]])
  } else {
    print_features_many(x, flags)
  }
  invisible(x)
}

#' Add notes about edits that have not been applied to the table yet
#'
#' If LogP or a pKa was edited, the printed table still shows the old
#' calculated values. Say so, and say where the update happens.
#' @noRd
add_pending_notes <- function(x, flags) {
  pending <- derive_updates(x)$notes
  if (all(lengths(pending) == 0)) return(flags)
  if (is.null(flags) || length(flags) != nrow(x)) flags <- rep(list(character(0)), nrow(x))
  for (i in seq_len(nrow(x))) {
    if (length(pending[[i]]) == 0) next
    flags[[i]] <- c(flags[[i]], pending[[i]],
                    "The table above still shows the old values. predict_mp() applies this update; table <- refresh_features(table) applies it to the table.")
  }
  flags
}

print_features_single <- function(x, flags) {
  na_chr <- function(v) if (is.na(v)) "NA" else as.character(v)
  r1 <- function(v) fmt_each(v, function(z) format(round(z, 1), nsmall = 1, trim = TRUE))
  r2 <- function(v) fmt_each(v, function(z) format(round(z, 2), nsmall = 2, trim = TRUE))
  s2 <- function(v) fmt_each(v, function(z) format(signif(z, 2), scientific = FALSE, trim = TRUE))
  s3 <- function(v) fmt_each(v, function(z) format(signif(z, 3), scientific = FALSE, trim = TRUE))
  int <- function(v) fmt_each(v, function(z) format(z, trim = TRUE))

  cat(na_chr(x$Drug), "  |  CAS ", na_chr(x$CAS), "  |  ", na_chr(x$ChEMBL_ID), "\n", sep = "")
  cat("SMILES      ", shorten_text(x$SMILES, 60), "\n\n", sep = "")

  cat("Properties  MW ", r1(x$MW), " | LogP ", r2(x$LogP), " | PSA ", r1(x$PSA),
      " | HBD ", int(x$HBD), " | HBA ", int(x$HBA), "\n", sep = "")
  cat("Ionisation  Type ", na_chr(x$Type), " | pKa acid ", r2(x$pKa_acid),
      " | pKa base ", r2(x$pKa_base), "\n", sep = "")
  cat("            Fraction neutral ", s2(x$Fraction_neutral),
      " | LogD74 ", r2(x$LogD74), "\n", sep = "")
  cat("Binding     Fu ", s3(x$Fu), " | BDDCS class ", na_chr(x$BDDCS_class), "\n", sep = "")

  print_review_notes(flags, NULL)

  cat("\nTip: change a value with  table$LogP <- 4.2  ;  View(table) shows the whole table.\n")
}

print_features_many <- function(x, flags) {
  rounded <- function(col, f) fmt_each(x[[col]], f)
  r1 <- function(z) format(round(z, 1), nsmall = 1, trim = TRUE)
  r2 <- function(z) format(round(z, 2), nsmall = 2, trim = TRUE)
  s2 <- function(z) format(signif(z, 2), scientific = FALSE, trim = TRUE)
  s3 <- function(z) format(signif(z, 3), scientific = FALSE, trim = TRUE)
  plain <- function(z) format(z, trim = TRUE)

  shown <- data.frame(
    Drug = ifelse(is.na(x$Drug), "NA", as.character(x$Drug)),
    MW = rounded("MW", r1), LogP = rounded("LogP", r2), PSA = rounded("PSA", r1),
    HBD = rounded("HBD", plain), HBA = rounded("HBA", plain),
    pKa_acid = rounded("pKa_acid", r2), pKa_base = rounded("pKa_base", r2),
    Fu = rounded("Fu", s3),
    Type = ifelse(is.na(x$Type), "NA", as.character(x$Type)),
    LogD74 = rounded("LogD74", r2),
    Frac_neutral = rounded("Fraction_neutral", s2),
    BDDCS = ifelse(is.na(x$BDDCS_class), "NA", as.character(x$BDDCS_class)),
    stringsAsFactors = FALSE
  )
  print.data.frame(shown, row.names = FALSE)

  print_review_notes(flags, ifelse(is.na(x$Drug), paste("row", seq_len(nrow(x))), as.character(x$Drug)))

  cat("\nSMILES, CAS and ChEMBL ID are hidden here; View(table) shows every column.\n")
}

#' Print the review notes under a table
#' @param flags A list of character vectors (one per row), or one vector.
#' @param labels Row labels to print before each drug's notes, or `NULL`
#'   for a single drug.
#' @noRd
print_review_notes <- function(flags, labels) {
  if (is.null(flags)) return(invisible(NULL))
  if (!is.list(flags)) flags <- list(flags)

  if (all(lengths(flags) == 0)) {
    cat("\nNo review notes.\n")
    return(invisible(NULL))
  }

  cat("\nReview notes:\n")
  for (i in seq_along(flags)) {
    if (length(flags[[i]]) == 0) next
    if (!is.null(labels)) cat(labels[i], ":\n", sep = "")
    for (f in flags[[i]]) {
      writeLines(strwrap(f, width = 88, initial = "  - ", prefix = "    "))
    }
  }
  invisible(NULL)
}

#' Format each element on its own, with "NA" for missing values
#' @noRd
fmt_each <- function(v, f) {
  if (!is.numeric(v)) v <- suppressWarnings(as.numeric(as.character(v)))
  vapply(v, function(z) if (is.na(z)) "NA" else f(z), character(1), USE.NAMES = FALSE)
}

#' Cut long text for display, marking the cut with "..."
#' @noRd
shorten_text <- function(x, width) {
  if (is.na(x)) return("NA")
  if (nchar(x) <= width) return(x)
  paste0(substr(x, 1, width - 3), "...")
}


# Predictions

PREDICTION_COLUMNS <- c("XGBoost", "Phase_Distribution", "Log_PD",
                        "Koshimichi", "Meskin_Lien")

#' Print the predictions
#'
#' The five M/P predictions are shown to 3 significant figures, and the
#' `notes` column is moved below the table (one line per drug) so a long note
#' no longer breaks the table. The stored values are not rounded.
#'
#' @param x A table from [predict_mp()].
#' @param digits Significant figures to show.
#' @param ... Passed on to the plain data-frame printing when it is used.
#' @return `x`, invisibly.
#' @noRd
#' @export
print.mp_predictions <- function(x, digits = 3, ...) {
  if (!all(c("Drug", "notes") %in% names(x)) || nrow(x) == 0) {
    return(NextMethod())
  }

  shown <- x
  class(shown) <- "data.frame"
  notes <- shown$notes
  shown$notes <- NULL
  for (col in intersect(PREDICTION_COLUMNS, names(shown))) {
    shown[[col]] <- fmt_each(shown[[col]], function(z) {
      format(signif(z, digits), scientific = FALSE, trim = TRUE)
    })
  }
  print.data.frame(shown, row.names = FALSE)

  has_note <- !is.na(notes)
  if (any(has_note)) {
    labels <- ifelse(is.na(x$Drug), paste("row", seq_len(nrow(x))), as.character(x$Drug))
    cat("\nNotes:\n")
    for (i in which(has_note)) {
      writeLines(strwrap(paste0(labels[i], ": ", notes[i]), width = 88,
                         initial = "  - ", prefix = "    "))
    }
  }
  invisible(x)
}
