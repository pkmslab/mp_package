#' Look up a drug's BDDCS classification
#'
#' Matches a drug name against the Biopharmaceutics Drug Disposition
#' Classification System (BDDCS) reference table (Benet, Broccatelli &
#' Oprea, "BDDCS Applied to Over 900 Drugs", AAPS J. 2011;13(4):519-547,
#' \url{https://pmc.ncbi.nlm.nih.gov/articles/PMC3231854/}), covering 927
#' drugs.
#'
#' @param name A drug name to look up. Matching is case-insensitive and
#'   works in two steps:
#' \enumerate{
#'   \item An exact match against the reference table's generic names. Some
#'     reference entries list two synonyms joined by `"; "` (e.g.
#'     `"Acetaminophen; Paracetamol"`) , these are matched if `name` equals
#'     either half.
#'   \item If there is no exact match, a partial match: reference names that
#'     contain `name` as whole word(s), such as `"Sertraline"` matching
#'     `"Sertraline Hydrochloride"`. The class is used only if every
#'     matching entry has the same class. If matching entries disagree
#'     (e.g. `"Morphine"` matches both morphine hydrochloride and morphine
#'     6-glucuronide), the result is `NA` and the class is never guessed.
#' }
#' Names shorter than 4 characters, and names made only of common salt or
#' form words (`"hydrochloride"`, `"sodium"`, `"acid"`, ...), are never
#' matched partially.
#'
#' @return An integer BDDCS class (1-4), or:
#' \itemize{
#'   \item `0` if the drug is present in the reference table but the
#'     original source left it unclassified (11 drugs fall in this
#'     category, e.g. Amphetamine, Vitamin C)
#'   \item `NA` if the name has no match in the reference table at all,
#'     or only an ambiguous partial match , this includes drugs known
#'     only by an alternate name not listed as a synonym (e.g.
#'     "Alphamethyldopa" for Methyldopa), which should be entered manually
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' lookup_bddcs("Aspirin")        # exact match
#' lookup_bddcs("Abacavir")       # partial match to "Abacavir Sulfate"
#' lookup_bddcs("Morphine")       # NA: matching entries have different classes
#' lookup_bddcs("Alphamethyldopa") # NA : not a listed synonym
#' }
lookup_bddcs <- function(name) {
  lookup_bddcs_detail(name)$class
}

#' Look up a BDDCS class and report how it was matched
#'
#' Internal helper behind [lookup_bddcs()]. Same matching rules, but also
#' returns how the match was made so [extract_mp_features()] can tell the
#' user when a class came from a partial name match.
#'
#' @param name A drug name.
#' @return A list with `class` (integer or `NA`), `match_type` (one of
#'   `"exact"`, `"partial"`, `"ambiguous"`, `"none"`) and `matched` (the
#'   reference table name(s) that matched; empty for `"none"`).
#' @noRd
lookup_bddcs_detail <- function(name) {

  if (missing(name) || !is.character(name) || length(name) != 1 ||
      is.na(name) || !nzchar(trimws(name))) {
    stop("`name` must be a single non-empty character string.", call. = FALSE)
  }

  table <- load_bddcs_table()
  name_lower <- tolower(trimws(name))

  # 1. exact (case-insensitive), including synonyms
  exact_idx <- which(table$name_lower == name_lower)
  if (length(exact_idx) > 0) {
    return(list(
      class      = table$bddcs_class[exact_idx[1]],
      match_type = "exact",
      matched    = table$name[exact_idx[1]]
    ))
  }

  # 2. partial: reference names containing the query as whole word(s)
  query_words <- bddcs_words(name_lower)
  usable <- nchar(name_lower) >= 4 &&
    length(query_words) > 0 &&
    !all(query_words %in% BDDCS_GENERIC_WORDS)

  if (usable) {
    query_padded <- paste0(" ", paste(query_words, collapse = " "), " ")
    partial_idx <- which(grepl(query_padded, table$name_padded, fixed = TRUE))

    if (length(partial_idx) > 0) {
      classes <- unique(table$bddcs_class[partial_idx])
      matched <- unique(table$name[partial_idx])
      if (length(classes) == 1) {
        return(list(class = classes, match_type = "partial", matched = matched))
      }
      return(list(class = NA_integer_, match_type = "ambiguous", matched = matched))
    }
  }

  list(class = NA_integer_, match_type = "none", matched = character(0))
}

# Salt / form words that appear in many unrelated drug names. A query made
# only of these (e.g. "hydrochloride") is never matched partially.
BDDCS_GENERIC_WORDS <- c(
  "hydrochloride", "hydrobromide", "sulfate", "sulphate", "bisulfate",
  "sodium", "disodium", "potassium", "calcium", "magnesium",
  "acetate", "succinate", "phosphate", "tartrate", "bitartrate", "maleate",
  "mesylate", "citrate", "fumarate", "besylate", "lactate", "gluconate",
  "oxalate", "propionate", "valerate", "nitrate", "chloride", "bromide",
  "hydroxide", "hcl", "hydrate", "dihydrate", "monohydrate", "hemihydrate",
  "anhydrous", "acid", "vitamin"
)

#' Split a name into lower-case alphanumeric words
#'
#' Punctuation is dropped, so "5-Fluorouracil" and "5 fluorouracil" compare
#' equal.
#' @noRd
bddcs_words <- function(x) {
  w <- strsplit(trimws(gsub("[^[:alnum:]]+", " ", tolower(x))), " +")[[1]]
  w[nzchar(w)]
}

#' Load and cache the BDDCS reference table
#'
#' Internal helper. Reads the bundled CSV once per session, splits any
#' semicolon-joined synonym entries into separate matchable rows, and
#' caches the result so repeated calls to [lookup_bddcs()] don't re-read
#' the file from disk.
#'
#' @return A data.frame with columns `name` (as written in the reference
#'   table), `name_lower`, `name_padded` (words separated by single spaces
#'   and padded with a space at each end, used for whole-word matching)
#'   and `bddcs_class`.
#' @noRd
load_bddcs_table <- function() {
  if (!is.null(.bddcs_cache$table)) {
    return(.bddcs_cache$table)
  }

  csv_path <- system.file("extdata", "bddcs_lookup.csv", package = "mp.predict")

  if (!nzchar(csv_path)) {
    stop(
      "Could not locate bddcs_lookup.csv inside the installed package. ",
      "Check that inst/extdata/ is present.",
      call. = FALSE
    )
  }

  raw <- utils::read.csv(csv_path, stringsAsFactors = FALSE)

  expanded <- do.call(rbind, lapply(seq_len(nrow(raw)), function(i) {
    synonyms <- trimws(strsplit(raw$generic_name[i], ";")[[1]])
    data.frame(
      name        = synonyms,
      name_lower  = tolower(synonyms),
      name_padded = vapply(
        synonyms,
        function(s) paste0(" ", paste(bddcs_words(s), collapse = " "), " "),
        character(1), USE.NAMES = FALSE
      ),
      bddcs_class = raw$bddcs_class[i],
      stringsAsFactors = FALSE
    )
  }))

  .bddcs_cache$table <- expanded
  expanded
}

# Session-level cache environment for the BDDCS table
.bddcs_cache <- new.env(parent = emptyenv())
