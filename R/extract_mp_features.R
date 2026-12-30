#' Extract all M/P prediction features for a drug
#'
#' The main entry point for feature extraction. Given a drug name or CAS
#' number, resolves the compound's structure, extracts physical properties,
#' pKa, unbound fraction (Fu), drug type, LogD, and BDDCS classification,
#' and returns a single row, editable feature table : the same columns
#' used to train the M/P prediction model. Review the returned table and
#' manually correct any value before passing it to `predict_mp()`.
#'
#' @param input A drug name (e.g. `"caffeine"`) or CAS number (e.g.
#'   `"58-08-2"`), or a character vector of several of them.
#' @param smiles Optional. A SMILES string for the drug, or for several drugs
#'   a character vector with one entry per drug (`NA` for drugs without one).
#'   It is used only when the matching `input` is not found in ChEMBL or
#'   PubChem: the structure based values (physical properties, pKa, LogD,
#'   fraction neutral) are then computed from this structure. If the drug is
#'   found, its `smiles` entry is ignored.
#' @param pH The pH to use for LogD/fraction-neutral calculations.
#'   Defaults to `7.4` (physiological plasma pH).
#'
#' @return A data.frame with one row per drug; see [build_feature_table()] for
#'   the full column list. It prints as a compact summary with the review
#'   notes underneath, use `View(table)` to see every column in full.
#'   Additional per step detail (all pKa sites considered, all Fu values
#'   found, which source each physical property came from) is attached as
#'   attributes, viewable via `attributes()`. For several drugs this detail
#'   is in `attr(table, "details")`, one entry per drug.
#'
#' @details
#' If the drug is in neither ChEMBL nor PubChem, the function does not stop.
#' It returns the usual table with the drug name filled in and every other
#' value `NA`, plus a note that the values must be entered by hand. Supply
#' `smiles` to have the structure-based values computed instead.
#'
#' With several drugs, each one is extracted in turn and a drug that fails
#' (for example a network error) gets a row of `NA` values and a note, instead
#' of stopping the others. With a single drug, an error stops the function.
#'
#' If several Fu values are found, the median is filled in and all the values
#' are listed in the review notes, replace `Fu` in the table with any of them
#' if you prefer.
#'
#' Known gaps in the current implementation:
#' \itemize{
#'   \item Salt/hydrate stripping is not yet applied to compounds resolved
#'     via PubChem (ChEMBL's own search already tends to return parent
#'     structures in practice, but this has not been independently
#'     verified for every case).
#'   \item Fu extraction requires a ChEMBL ID, compounds resolved only via
#'     PubChem will have `Fu = NA`.
#'   \item pKa setup ([setup_pkasolver()]) must be run once per machine
#'     before this function can extract pKa.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' setup_pkasolver()  # once per machine
#' features <- extract_mp_features("caffeine")
#' features
#' }
extract_mp_features <- function(input, smiles = NULL, pH = 7.4) {

  input  <- validate_drug_input(input)
  smiles <- validate_smiles_input(smiles, length(input))

  # One drug: all progress messages, and an error stops the function.
  if (length(input) == 1) {
    return(extract_one_drug(input, smiles[1], pH))
  }

  # Several drugs: one progress line each, a failing drug gets an NA row.
  n <- length(input)
  tables <- vector("list", n)
  failed <- character(0)

  for (i in seq_len(n)) {
    message("[", i, "/", n, "] ", input[i], " ...")
    result <- tryCatch(
      suppressMessages(extract_one_drug(input[i], smiles[i], pH)),
      error = function(e) e
    )
    if (inherits(result, "error")) {
      msg <- conditionMessage(result)
      message("      failed: ", msg)
      failed <- c(failed, stats::setNames(msg, input[i]))
      result <- failed_table(input[i], msg)
    }
    tables[[i]] <- result
  }

  message("\nDone: ", n - length(failed), " of ", n, " drugs extracted",
          if (length(failed) > 0) paste0(", ", length(failed), " failed") else "", ".")
  for (k in seq_along(failed)) {
    message("  - ", names(failed)[k], ": ", failed[[k]])
  }
  message("Print the table to see the review notes for each drug. ",
          "Edit any value before using predict_mp().")

  combine_feature_tables(tables)
}

#' Run the whole extraction for one drug
#'
#' Internal helper behind [extract_mp_features()]: the seven steps for a
#' single drug, with progress messages.
#'
#' @param input One drug name or CAS number.
#' @param smiles One SMILES string, or `NA` if none was supplied.
#' @param pH The pH for the LogD / fraction-neutral calculations.
#' @return A one row table of class `mp_features`.
#' @noRd
extract_one_drug <- function(input, smiles = NA_character_, pH = 7.4) {

  if (is.na(smiles)) smiles <- NULL

  message("Step 1/7: Resolving compound...")
  resolved <- tryCatch(
    resolve_compound(input),
    mp_compound_not_found = function(cond) cond
  )

  if (inherits(resolved, "mp_compound_not_found")) {
    if (is.null(smiles)) {
      return(not_found_table(input))
    }
    message("'", input, "' was not found in ChEMBL or PubChem. ",
            "Using the SMILES you supplied.")
    resolved <- resolved_from_smiles(input, smiles)
  } else if (!is.null(smiles)) {
    message("Note: `smiles` was ignored because '", input,
            "' was found in ", if (identical(resolved$source, "chembl")) "ChEMBL" else "PubChem", ".")
  }

  message("Step 2/7: Extracting physical properties...")
  props <- extract_physical_properties(resolved)

  message("Step 3/7: Extracting pKa...")
  pka_result <- extract_pka(resolved$smiles)

  message("Step 4/7: Extracting Fu...")
  if (!is.null(resolved$chembl_id) && !is.na(resolved$chembl_id)) {
    fu_result <- extract_fu(resolved$chembl_id)
  } else {
    fu_result <- list(
      fu_median = NA_real_, fu_values = numeric(0),
      n_values = 0L, source = NA_character_, flagged = FALSE
    )
  }

  message("Step 5/7: Classifying drug type and calculating LogD / fraction neutral...")
  drug_type <- classify_drug_type(pka_result$pka_acid, pka_result$pka_base)
  fraction_neutral <- calculate_fraction_neutral(pka_result, pH = pH)
  logd <- calculate_logd(props$logp, pka_result, pH = pH)

  message("Step 6/7: Looking up BDDCS class...")
  bddcs_detail <- lookup_bddcs_detail(resolved$matched_name)
  bddcs_class <- bddcs_detail$class

  message("Step 7/7: Assembling feature table...")
  table <- build_feature_table(
    resolved = resolved, props = props, pka_result = pka_result,
    fu_result = fu_result, drug_type = drug_type, logd = logd,
    fraction_neutral = fraction_neutral, bddcs_class = bddcs_class
  )

  flags <- summarize_review_flags(resolved, props, pka_result, fu_result,
                                  bddcs_class, bddcs_detail)

  if (length(flags) > 0) {
    message("\nReview before using predict_mp()")
    for (f in flags) message("- ", f)
  } else {
    message("\nNo issues flagged.")
  }

  message("\nEdit any value in the table below before using predict_mp().")
  as_mp_features(table, flags, pH = pH)
}

#' Build a consolidated list of review flags for a feature extraction run
#'
#' Internal helper used by [extract_mp_features()]. Inspects the outputs of
#' every extraction step and collects human readable notes about anything
#' worth the user's manual attention like missing values, multiple candidate
#' values that were collapsed to one, etc. This centralizes flagging logic
#' in one place rather than requiring every extraction function to emit
#' its own end user facing flag.
#'
#' @return A character vector of flag messages (empty if nothing to flag).
#' @noRd
summarize_review_flags <- function(resolved, props, pka_result, fu_result,
                                   bddcs_class, bddcs_detail = NULL) {
  flags <- character(0)

  if (identical(resolved$chembl_status, "unreachable")) {
    flags <- c(flags, paste0(
      "ChEMBL did not respond, so this compound was resolved through PubChem only. ",
      "Fu and ChEMBL physical properties may be missing, and values can differ ",
      "from a normal run. Re-run extract_mp_features() when ChEMBL is back."
    ))
  }

  if (identical(resolved$source, "user_smiles")) {
    flags <- c(flags, paste0(
      "'", resolved$matched_name, "' was not found in ChEMBL or PubChem, so the ",
      "structure is the SMILES you supplied. Fu could not be looked up, and the ",
      "CAS number (if any) is only what you typed."
    ))
  }

  if (is.na(resolved$cas)) {
    flags <- c(flags, "CAS number not found in either ChEMBL or PubChem.")
  }

  missing_props <- names(Filter(is.na, props[c("mw", "logp", "psa", "hbd", "hba")]))
  if (length(missing_props) > 0) {
    flags <- c(flags, paste0(
      "Physical properties not found in ChEMBL or PubChem: ",
      paste(missing_props, collapse = ", "), "."
    ))
  }

  n_acid_sites <- sum(pka_result$all_sites$kept & pka_result$all_sites$direction == "ACID")
  n_base_sites <- sum(pka_result$all_sites$kept & pka_result$all_sites$direction == "BASE")

  if (n_acid_sites > 1) {
    flags <- c(flags, paste0(
      n_acid_sites, " acidic pKa sites found : diprotic equation applied for LogD/fraction neutral, ",
      "but only the lowest (", pka_result$pka_acid, ") appears in the pKa_acid column."
    ))
  }
  if (n_base_sites > 1) {
    flags <- c(flags, paste0(
      n_base_sites, " basic pKa sites found : diprotic equation applied for LogD/fraction neutral, ",
      "but only the highest (", pka_result$pka_base, ") appears in the pKa_base column."
    ))
  }
  if (n_acid_sites == 0 && n_base_sites == 0) {
    flags <- c(flags, "No ionizable sites found within the valid pKa range/functional groups.")
  }

  if (fu_result$n_values > 1) {
    flags <- c(flags, paste0(
      fu_result$n_values, " Fu measurements found: ", format_fu_options(fu_result$fu_values),
      ". The median (", signif(fu_result$fu_median, 3), ") is filled in; set the Fu ",
      "column to any of these values if you prefer."
    ))
  }
  if (isTRUE(fu_result$flagged)) {
    flags <- c(flags, "At least one raw Fu value was exactly 0 or 1 : consider a manual literature check.")
  }
  if (fu_result$n_values == 0 && is.na(fu_result$fu_median)) {
    flags <- c(flags, "Fu not found in ChEMBL (direct or PPB-derived) : manual entry required.")
  }

  if (is.na(bddcs_class)) {
    if (identical(bddcs_detail$match_type, "ambiguous")) {
      flags <- c(flags, paste0(
        "BDDCS class not set: the name matches several reference entries with ",
        "different classes (", paste(utils::head(bddcs_detail$matched, 5), collapse = ", "),
        "). Enter the class manually."
      ))
    } else {
      flags <- c(flags, "BDDCS class not found : drug name may not match the reference table (check for a known synonym), or the drug is not in the reference set.")
    }
  } else if (identical(bddcs_detail$match_type, "partial")) {
    flags <- c(flags, paste0(
      "BDDCS class taken from a partial name match (",
      paste(utils::head(bddcs_detail$matched, 5), collapse = ", "),
      ") -- check this is the same drug."
    ))
  }

  flags
}

#' List the distinct Fu values found, for the review note
#'
#' Internal helper. Shows up to `max_show` distinct values (3 significant
#' figures, ascending) and says how many more there are.
#'
#' @param values Numeric vector of Fu values.
#' @param max_show Maximum number of values to list.
#' @return A single string such as `"0.12, 0.15, 0.3"`.
#' @noRd
format_fu_options <- function(values, max_show = 10) {
  v <- sort(unique(signif(values, 3)))
  txt <- paste(utils::head(v, max_show), collapse = ", ")
  if (length(v) > max_show) {
    txt <- paste0(txt, ", ... (", length(v) - max_show, " more)")
  }
  txt
}

#' Resolved compound list for a drug the user described by SMILES
#'
#' Internal helper for the case where `input` is in neither ChEMBL nor
#' PubChem and the user supplied a structure. Has the same fields as the
#' result of [resolve_compound()], so the rest of the pipeline is unchanged.
#' No ChEMBL ID, so Fu is not looked up.
#'
#' @param input The name or CAS number the user typed.
#' @param smiles The SMILES string the user supplied.
#' @return A list as returned by [resolve_compound()], with
#'   `source = "user_smiles"`.
#' @noRd
resolved_from_smiles <- function(input, smiles) {
  list(
    smiles        = smiles,
    cas           = if (is_cas_number(input)) input else NA_character_,
    chembl_id     = NA_character_,
    pubchem_cid   = NA_character_,
    source        = "user_smiles",
    matched_name  = input,
    chembl_status = "no_match"
  )
}

#' Empty feature table for a drug with no information
#'
#' Internal helper. Same columns as the normal feature table, with the drug
#' name (or CAS number) filled in and everything else `NA`, so the user can
#' type the values in and pass the table to [predict_mp()]. Silent.
#'
#' @param input The name or CAS number.
#' @return A one row data.frame as built by [build_feature_table()].
#' @noRd
empty_feature_table <- function(input) {
  resolved <- resolved_from_smiles(input, NA_character_)
  resolved$source <- "none"

  build_feature_table(
    resolved = resolved,
    props = empty_properties(),
    pka_result = list(
      pka_acid = NA_real_, pka_base = NA_real_,
      all_sites = data.frame(kept = logical(0), direction = character(0),
                             stringsAsFactors = FALSE)
    ),
    fu_result = list(
      fu_median = NA_real_, fu_values = numeric(0), n_values = 0L,
      source = NA_character_, flagged = FALSE
    ),
    drug_type = NA_character_,
    logd = NA_real_,
    fraction_neutral = NA_real_,
    bddcs_class = NA_integer_
  )
}

#' Table for a drug that is in neither ChEMBL nor PubChem
#'
#' Internal helper. An [empty_feature_table()] plus a note saying so.
#'
#' @param input The name or CAS number that was not found.
#' @return A one-row table of class `mp_features`.
#' @noRd
not_found_table <- function(input) {
  note <- paste0(
    "'", input, "' was not found in ChEMBL or PubChem, so every value is NA. ",
    "Fill in the table by hand, or run extract_mp_features(\"", input,
    "\", smiles = \"<SMILES>\") to compute the structure based values from a structure."
  )

  message("\nReview before using predict_mp()")
  message("- ", note)
  message("\nEdit any value in the table below before using predict_mp().")

  as_mp_features(empty_feature_table(input), note)
}

#' Table row for a drug whose extraction failed (several drug runs)
#'
#' @param input The name or CAS number.
#' @param msg The error message.
#' @return A one-row table of class `mp_features`.
#' @noRd
failed_table <- function(input, msg) {
  note <- paste0(
    "Extraction failed for '", input, "': ", sub("[. ]+$", "", msg),
    ". All values are NA; fill them in by hand or run this drug again."
  )
  as_mp_features(empty_feature_table(input), note)
}

#' Stack single drug tables into one table
#'
#' Internal helper. Keeps each drug's review notes (`review_flags`) and
#' per-step detail (`details`, named by drug) as attributes.
#'
#' @param tables A list of one-row `mp_features` tables.
#' @return One `mp_features` table with a row per input table.
#' @noRd
combine_feature_tables <- function(tables) {
  skip <- c("names", "row.names", "class", "review_flags", "original_values")
  detail_of <- function(t) attributes(t)[setdiff(names(attributes(t)), skip)]

  details <- lapply(tables, detail_of)
  flags   <- lapply(tables, function(t) {
    f <- attr(t, "review_flags")
    if (is.null(f)) character(0) else f[[1]]
  })

  plain <- lapply(tables, function(t) {
    for (a in c(names(detail_of(t)), "review_flags")) attr(t, a) <- NULL
    class(t) <- "data.frame"
    t
  })

  combined <- do.call(rbind, plain)
  rownames(combined) <- NULL

  combined <- as_mp_features(combined, character(0))
  attr(combined, "review_flags") <- flags
  snaps <- lapply(tables, attr, "original_values")
  if (!any(vapply(snaps, is.null, logical(1)))) {
    snaps <- do.call(rbind, snaps)
    rownames(snaps) <- NULL
    attr(combined, "original_values") <- snaps
  }
  attr(combined, "details") <- stats::setNames(details, combined$Drug)
  combined
}

#' Check the `input` argument of extract_mp_features()
#' @return The trimmed character vector.
#' @noRd
validate_drug_input <- function(input) {
  if (!is.character(input) || length(input) < 1 || anyNA(input) ||
      !all(nzchar(trimws(input)))) {
    stop("`input` must be a drug name or CAS number, or a character vector of ",
         "them (no NA or empty strings).", call. = FALSE)
  }
  trimws(input)
}

#' Check the `smiles` argument of extract_mp_features()
#' @param smiles `NULL` or a character vector.
#' @param n Number of drugs in `input`.
#' @return A character vector of length `n` (`NA` where none was given).
#' @noRd
validate_smiles_input <- function(smiles, n) {
  if (is.null(smiles)) return(rep(NA_character_, n))
  if (is.logical(smiles) && all(is.na(smiles))) smiles <- as.character(smiles)

  if (!is.character(smiles)) {
    stop("`smiles` must be NULL or a character vector with one SMILES per drug ",
         "(NA for drugs without one).", call. = FALSE)
  }
  if (length(smiles) != n) {
    stop("`smiles` must have one entry per drug in `input` ",
         "(use NA for drugs without a SMILES).", call. = FALSE)
  }
  smiles <- trimws(smiles)
  if (any(!is.na(smiles) & !nzchar(smiles))) {
    stop("`smiles` entries must be non-empty (use NA for drugs without a SMILES).",
         call. = FALSE)
  }
  smiles
}
