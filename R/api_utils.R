#' Send one GET request and report what came back
#'
#' Internal helper. The only place in the package that talks to the network
#' through httr, so tests can replace it with a fake.
#'
#' @param url The full request URL.
#' @param timeout_sec Request timeout in seconds.
#' @return A list with `status` (HTTP status code, or `NA` if no response
#'   arrived), `text` (response body, or `NA`) and `error` (the error
#'   message if the request itself failed, otherwise `NULL`).
#' @noRd
http_get_text <- function(url, timeout_sec) {
  tryCatch({
    resp <- httr::GET(url, httr::timeout(timeout_sec))
    list(
      status = httr::status_code(resp),
      text   = httr::content(resp, as = "text", encoding = "UTF-8"),
      error  = NULL
    )
  }, error = function(e) {
    list(status = NA_integer_, text = NA_character_, error = conditionMessage(e))
  })
}

#' GET a URL as JSON, retrying temporary failures
#'
#' Internal helper shared by all API query functions. ChEMBL in particular
#' sometimes answers a perfectly good request with a timeout or a 5xx error
#' (HTTP 500, 504, ...) and succeeds a moment later, so temporary failures
#' are retried before giving up. A definite answer such as HTTP 404 is not
#' retried.
#'
#' Retried: no response at all (timeout, network error), HTTP 5xx, HTTP 408,
#' HTTP 429, and an empty or unreadable body. Not retried: any other 4xx.
#'
#' The pause between attempts is `wait_sec` seconds, multiplied by
#' `getOption("mp.predict.retry_wait_scale", 1)` (tests set this to 0).
#'
#' @param url The full request URL.
#' @param timeout_sec Timeout of each attempt, in seconds.
#' @param max_tries Maximum number of attempts.
#' @param wait_sec Pause after the 1st, 2nd, ... failed attempt.
#' @return A list with `ok` (`TRUE` if parsed JSON was obtained), `data`
#'   (the parsed JSON, or `NULL`), `status` (last HTTP status, or `NA`),
#'   `attempts` (how many requests were made) and `error` (a short
#'   description of the last failure, or `NA`).
#' @noRd
request_json <- function(url, timeout_sec = 15, max_tries = 3, wait_sec = c(1, 3)) {
  wait_scale <- getOption("mp.predict.retry_wait_scale", 1)
  last_status <- NA_integer_
  last_error  <- NA_character_

  for (attempt in seq_len(max_tries)) {
    resp   <- http_get_text(url, timeout_sec)
    status <- resp$status
    last_status <- status

    if (!is.na(status) && status == 200) {
      parsed <- NULL
      if (!is.na(resp$text) && nzchar(resp$text)) {
        parsed <- tryCatch(
          jsonlite::fromJSON(resp$text, simplifyVector = FALSE),
          error = function(e) NULL
        )
      }
      if (!is.null(parsed)) {
        return(list(ok = TRUE, data = parsed, status = 200L,
                    attempts = attempt, error = NA_character_))
      }
      last_error <- "empty or unreadable response"
    } else if (is.na(status)) {
      last_error <- if (!is.null(resp$error)) resp$error else "no response"
    } else {
      last_error <- paste("HTTP", status)
      is_definite <- status >= 400 && status < 500 && !(status %in% c(408, 429))
      if (is_definite) {
        return(list(ok = FALSE, data = NULL, status = status,
                    attempts = attempt, error = last_error))
      }
    }

    if (attempt < max_tries) {
      Sys.sleep(wait_sec[min(attempt, length(wait_sec))] * wait_scale)
    }
  }

  list(ok = FALSE, data = NULL, status = last_status,
       attempts = max_tries, error = last_error)
}

#' Safely GET a URL and parse it as JSON
#'
#' Internal helper. Thin wrapper over [request_json()] for callers that only
#' need "the data, or `NULL`": temporary failures are retried, and anything
#' that still fails returns `NULL` instead of crashing the calling function.
#'
#' @param url The full request URL.
#' @param timeout_sec Timeout of each attempt, in seconds.
#' @return The parsed JSON response as a list, or `NULL` on any failure.
#' @noRd
safe_get_json <- function(url, timeout_sec = 15) {
  resp <- request_json(url, timeout_sec = timeout_sec)
  if (resp$ok) resp$data else NULL
}
