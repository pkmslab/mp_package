# Keeping LogD74, Type and Fraction_neutral in step with LogP and the pKa
# values.
#
# These three columns are calculated from LogP and the pKa values. If someone
# edits LogP or a pKa, the calculated columns would be out of date. The table
# therefore remembers the values it was created with (the hidden attribute
# `original_values`). When LogP or a pKa differs from that record, the columns
# that depend on it are recalculated, with a note saying what changed. A
# calculated column the person has typed over by hand is never recalculated.

# Columns remembered when the table is created
SNAPSHOT_COLUMNS <- c("LogP", "pKa_acid", "pKa_base", "Type",
                      "Fraction_neutral", "LogD74")

#' Remember the values a table was created with
#'
#' @param table A feature table.
#' @param pH The pH used for the calculated columns (one value, or one per row).
#' @return A data frame with one row per table row, or `NULL` if the table has
#'   no such columns.
#' @noRd
snapshot_original_values <- function(table, pH = 7.4) {
  if (!all(SNAPSHOT_COLUMNS %in% names(table))) return(NULL)
  cols <- lapply(SNAPSHOT_COLUMNS, function(col) table[[col]])
  names(cols) <- SNAPSHOT_COLUMNS
  snap <- as.data.frame(cols, stringsAsFactors = FALSE)
  snap$pH <- rep_len(pH, nrow(table))
  snap
}

#' Work out which calculated columns need updating
#'
#' Compares LogP and the two pKa values with the remembered ones. Returns the
#' updated table and one character vector of notes per row. Returns the table
#' unchanged when nothing was edited, or when the table has no record of its
#' original values (for example after it was read back from a CSV file, or
#' after rows were selected with `[`).
#'
#' @param table A feature table.
#' @return A list with `table` and `notes` (a list with one character vector
#'   per row).
#' @noRd
derive_updates <- function(table) {
  n <- nrow(table)
  unchanged <- list(table = table, notes = rep(list(character(0)), n))

  snap <- attr(table, "original_values")
  if (is.null(snap) || nrow(snap) != n ||
      !all(SNAPSHOT_COLUMNS %in% names(table))) {
    return(unchanged)
  }

  num <- function(v) suppressWarnings(as.numeric(v))
  same_num <- function(a, b) {
    both_na <- is.na(a) & is.na(b)
    close <- !is.na(a) & !is.na(b) & abs(a - b) <= 1e-9 * pmax(1, abs(b))
    both_na | close
  }
  same_chr <- function(a, b) {
    both_na <- is.na(a) & is.na(b)
    same <- !is.na(a) & !is.na(b) &
      tolower(trimws(as.character(a))) == tolower(trimws(as.character(b)))
    both_na | same
  }
  fmt <- function(v) {
    v <- num(v)
    if (is.na(v)) "NA" else format(signif(v, 3), scientific = FALSE, trim = TRUE)
  }

  logp_changed <- !same_num(num(table$LogP), num(snap$LogP))
  acid_changed <- !same_num(num(table$pKa_acid), num(snap$pKa_acid))
  base_changed <- !same_num(num(table$pKa_base), num(snap$pKa_base))
  pka_changed  <- acid_changed | base_changed

  notes <- rep(list(character(0)), n)

  for (i in which(logp_changed | pka_changed)) {
    pH <- if ("pH" %in% names(snap) && !is.na(snap$pH[i])) snap$pH[i] else 7.4

    edits <- character(0)
    if (logp_changed[i]) edits <- c(edits, paste0("LogP ", fmt(snap$LogP[i]), " -> ", fmt(table$LogP[i])))
    if (acid_changed[i]) edits <- c(edits, paste0("pKa_acid ", fmt(snap$pKa_acid[i]), " -> ", fmt(table$pKa_acid[i])))
    if (base_changed[i]) edits <- c(edits, paste0("pKa_base ", fmt(snap$pKa_base[i]), " -> ", fmt(table$pKa_base[i])))

    recalculated <- character(0)
    kept <- character(0)

    if (pka_changed[i]) {
      # Type
      if (same_chr(table$Type[i], snap$Type[i])) {
        old <- table$Type[i]
        new <- classify_drug_type(num(table$pKa_acid[i]), num(table$pKa_base[i]))
        table$Type[i] <- new
        recalculated <- c(recalculated, paste0("Type ", ifelse(is.na(old), "NA", old), " -> ", new))
      } else {
        kept <- c(kept, "Type")
      }

      # Fraction neutral
      if (same_num(num(table$Fraction_neutral[i]), num(snap$Fraction_neutral[i]))) {
        old <- num(table$Fraction_neutral[i])
        new <- fraction_neutral_from_pkas(num(table$pKa_acid[i]), num(table$pKa_base[i]), pH)
        table$Fraction_neutral[i] <- new
        recalculated <- c(recalculated, paste0("Fraction_neutral ", fmt(old), " -> ", fmt(new)))
      } else {
        kept <- c(kept, "Fraction_neutral")
      }
    }

    # LogD74 = LogP + log10(fraction neutral)
    if (same_num(num(table$LogD74[i]), num(snap$LogD74[i]))) {
      old <- num(table$LogD74[i])
      logp <- num(table$LogP[i])
      fn <- num(table$Fraction_neutral[i])
      new <- if (is.na(logp) || is.na(fn) || fn <= 0) NA_real_ else logp + log10(fn)
      table$LogD74[i] <- new
      recalculated <- c(recalculated, paste0("LogD74 ", fmt(old), " -> ", fmt(new)))
    } else {
      kept <- c(kept, "LogD74")
    }

    msg <- paste0("Edited ", paste(edits, collapse = ", "), ".")
    if (length(recalculated) > 0) {
      msg <- paste0(msg, " Recalculated: ", paste(recalculated, collapse = ", "), ".")
    }
    if (length(kept) > 0) {
      msg <- paste0(msg, " Typed by hand, so kept as it is: ", paste(kept, collapse = ", "), ".")
    }
    notes[[i]] <- msg
  }

  list(table = table, notes = notes)
}

#' Fraction neutral from one acidic and one basic pKa
#'
#' Same equations as [calculate_fraction_neutral()], applied to the two pKa
#' values in the table (a missing pKa contributes nothing).
#' @noRd
fraction_neutral_from_pkas <- function(pka_acid, pka_base, pH) {
  f_acid <- if (is.na(pka_acid)) 1 else fraction_neutral_side(pka_acid, pH, is_acid = TRUE)
  f_base <- if (is.na(pka_base)) 1 else fraction_neutral_side(pka_base, pH, is_acid = FALSE)
  f_acid * f_base
}

#' Update the calculated columns after editing LogP or a pKa value
#'
#' `Type`, `Fraction_neutral` and `LogD74` are calculated from `LogP` and the
#' pKa values. If you change `LogP`, `pKa_acid` or `pKa_base` in the table
#' from [extract_mp_features()], this function recalculates the columns that
#' depend on them and adds a note to the table's review notes saying what
#' changed. [predict_mp()] does the same update automatically, so calling this
#' is only needed to see the new values in the table.
#'
#' A calculated column that you typed over by hand is left as you typed it.
#'
#' `Fraction_neutral` is recalculated from the single `pKa_acid` and
#' `pKa_base` values in the table, not from every ionisable site found for
#' the drug. For drugs with more than one site on the same side, the original
#' value may therefore differ slightly from the recalculated one.
#'
#' The update only works on a table that still has its hidden record of the
#' original values. A table read back from a CSV file, or with rows selected
#' using `[`, has lost it and is used as it is.
#'
#' @param table A table from [extract_mp_features()].
#' @return The table with updated columns. If nothing was edited, it is
#'   returned unchanged.
#' @examples
#' \dontrun{
#' feats <- extract_mp_features("sertraline")
#' feats$LogP <- 4.2          # LogD74 is now out of date
#' feats <- refresh_features(feats)
#' }
#' @export
refresh_features <- function(table) {
  if (!is.data.frame(table) || nrow(table) == 0) {
    stop("`table` must be a data frame with at least one row, ",
         "as returned by extract_mp_features().", call. = FALSE)
  }

  result <- derive_updates(table)
  if (all(lengths(result$notes) == 0)) {
    message("Nothing to update: LogP and the pKa values are the same as when ",
            "the table was created.")
    return(table)
  }

  out <- result$table
  flags <- attr(out, "review_flags")
  if (is.null(flags) || length(flags) != nrow(out)) {
    flags <- rep(list(character(0)), nrow(out))
  }
  for (i in seq_len(nrow(out))) flags[[i]] <- c(flags[[i]], result$notes[[i]])
  attr(out, "review_flags") <- flags

  # The table now matches its calculated columns again.
  attr(out, "original_values") <-
    snapshot_original_values(out, attr(table, "original_values")$pH)
  out
}
