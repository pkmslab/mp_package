# These tests never touch the network: http_get_text() is replaced by a fake
# that returns a scripted sequence of responses.

fake_responses <- function(...) {
  responses <- list(...)
  calls <- 0L
  function(url, timeout_sec) {
    calls <<- calls + 1L
    responses[[min(calls, length(responses))]]
  }
}

json_ok  <- list(status = 200L, text = '{"a": 1}', error = NULL)
http_err <- function(code) list(status = as.integer(code), text = "", error = NULL)
no_reply <- list(status = NA_integer_, text = NA_character_, error = "Timeout was reached")

test_that("a temporary 504 is retried and then succeeds", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(http_get_text = fake_responses(http_err(504), json_ok))

  r <- request_json("http://example.test")
  expect_true(r$ok)
  expect_equal(r$attempts, 2)
  expect_equal(r$data$a, 1)
})

test_that("timeouts are retried", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(http_get_text = fake_responses(no_reply, no_reply, json_ok))

  r <- request_json("http://example.test")
  expect_true(r$ok)
  expect_equal(r$attempts, 3)
})

test_that("an empty body is retried", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)
  empty <- list(status = 200L, text = "", error = NULL)
  testthat::local_mocked_bindings(http_get_text = fake_responses(empty, json_ok))

  r <- request_json("http://example.test")
  expect_true(r$ok)
  expect_equal(r$attempts, 2)
})

test_that("a 404 is a definite answer and is not retried", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(http_get_text = fake_responses(http_err(404), json_ok))

  r <- request_json("http://example.test")
  expect_false(r$ok)
  expect_equal(r$attempts, 1)
  expect_equal(r$status, 404L)
})

test_that("giving up after max_tries reports the last failure", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(http_get_text = fake_responses(http_err(500)))

  r <- request_json("http://example.test")
  expect_false(r$ok)
  expect_equal(r$attempts, 3)
  expect_equal(r$error, "HTTP 500")

  testthat::local_mocked_bindings(http_get_text = fake_responses(no_reply))
  r2 <- request_json("http://example.test")
  expect_false(r2$ok)
  expect_match(r2$error, "Timeout")
})

test_that("safe_get_json returns the data, or NULL on failure", {
  old <- options(mp.predict.retry_wait_scale = 0); on.exit(options(old), add = TRUE)

  testthat::local_mocked_bindings(http_get_text = fake_responses(http_err(503), json_ok))
  expect_equal(safe_get_json("http://example.test")$a, 1)

  testthat::local_mocked_bindings(http_get_text = fake_responses(http_err(503)))
  expect_null(safe_get_json("http://example.test"))
})

test_that("ChEMBL search tells 'no answer' apart from 'no match'", {
  testthat::local_mocked_bindings(
    request_json = function(url, ...) {
      list(ok = FALSE, data = NULL, status = 504L, attempts = 3L, error = "HTTP 504")
    }
  )
  r <- chembl_search("http://example.test", "sertraline")
  expect_s3_class(r, "chembl_unreachable")
  expect_equal(r$error, "HTTP 504")
  expect_equal(r$attempts, 3L)

  testthat::local_mocked_bindings(
    request_json = function(url, ...) {
      list(ok = FALSE, data = NULL, status = 404L, attempts = 1L, error = "HTTP 404")
    }
  )
  expect_null(chembl_search("http://example.test", "nothing"))

  testthat::local_mocked_bindings(
    request_json = function(url, ...) {
      list(ok = TRUE, data = list(molecules = list()), status = 200L,
           attempts = 1L, error = NA_character_)
    }
  )
  expect_null(chembl_search("http://example.test", "nothing"))
})

# resolve_compound(): which source answered, and why


chembl_hit <- list(smiles = "CC", cas = "1-1-1", chembl_id = "CHEMBL1",
                   pubchem_cid = NA_character_, source = "chembl",
                   matched_name = "TESTDRUG")
pubchem_hit <- list(smiles = "CC", cas = "1-1-1", chembl_id = NA_character_,
                    pubchem_cid = "123", source = "pubchem",
                    matched_name = "testdrug")
unreachable <- structure(list(error = "HTTP 504", status = 504L, attempts = 3L),
                         class = "chembl_unreachable")

test_that("resolve_compound records that ChEMBL matched", {
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) chembl_hit,
    fill_cas_via_pubchem = function(result) result
  )
  r <- suppressMessages(resolve_compound("testdrug"))
  expect_equal(r$chembl_status, "ok")
  expect_equal(r$source, "chembl")
})

test_that("resolve_compound says 'no match' when ChEMBL answered with nothing", {
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) NULL,
    query_pubchem_by_name = function(name) pubchem_hit,
    fill_cas_via_pubchem = function(result) result
  )
  msgs <- testthat::capture_messages(r <- resolve_compound("testdrug"))
  expect_true(any(grepl("No match in ChEMBL", msgs)))
  expect_false(any(grepl("did not respond", msgs)))
  expect_equal(r$chembl_status, "no_match")
  expect_equal(r$source, "pubchem")
})

test_that("resolve_compound says 'did not respond' when ChEMBL failed", {
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) unreachable,
    query_pubchem_by_name = function(name) pubchem_hit,
    fill_cas_via_pubchem = function(result) result
  )
  msgs <- testthat::capture_messages(r <- resolve_compound("testdrug"))
  expect_true(any(grepl("ChEMBL did not respond", msgs)))
  expect_false(any(grepl("No match in ChEMBL", msgs)))
  expect_equal(r$chembl_status, "unreachable")
  expect_equal(r$source, "pubchem")
})

test_that("resolve_compound errors tell the two failure cases apart", {
  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) unreachable,
    query_pubchem_by_name = function(name) NULL
  )
  expect_error(suppressMessages(resolve_compound("testdrug")), "temporarily unavailable")

  testthat::local_mocked_bindings(
    query_chembl_by_name = function(name) NULL,
    query_pubchem_by_name = function(name) NULL
  )
  expect_error(suppressMessages(resolve_compound("testdrug")), "either ChEMBL or PubChem")
})
