#' Python executable for the RXNMapper environment.
#'
#' @return Path to `lirui_rxnmapper`'s Python.
#' @export
rxnmapper_python <- function() {
  python <- Sys.getenv("MSCC_RXNMAPPER_PYTHON", "")
  if (!nzchar(python)) {
    python <- "/mnt/nas/conda/envs/lirui_rxnmapper/bin/python"
  }
  if (!file.exists(python)) {
    stop(
      "RXNMapper python was not found at ", python,
      ". Create the conda environment lirui_rxnmapper and install rxnmapper.",
      call. = FALSE
    )
  }
  python
}

#' Map one reaction SMILES with RXNMapper.
#'
#' @param reaction_smiles One reaction SMILES, `substrates>>products`.
#' @return A list with `mapped_rxn` and `confidence`. `confidence` is `NA`
#'   when the model does not report one.
#' @export
rxnmapper_map <- function(reaction_smiles) {
  reaction_smiles <- as.character(reaction_smiles)[[1]]
  if (!nzchar(reaction_smiles) || is.na(reaction_smiles)) {
    stop("A reaction SMILES is required.", call. = FALSE)
  }
  if (nchar(reaction_smiles) > 511L) {
    stop("Reaction SMILES is longer than 511 characters.", call. = FALSE)
  }
  script <- system.file("rdkit", "rxnmapper_call.py", package = "MSCC")
  if (!nzchar(script) || !file.exists(script)) {
    stop("rxnmapper_call.py is not installed with MSCC.", call. = FALSE)
  }
  input <- tempfile("mscc-rxnmapper-")
  on.exit(unlink(input), add = TRUE)
  jsonlite::write_json(list(smiles = reaction_smiles), input, auto_unbox = TRUE)
  err <- tempfile("mscc-rxnmapper-err-")
  on.exit(unlink(err), add = TRUE)
  out <- system2(
    rxnmapper_python(),
    args = script,
    stdin = input,
    stdout = TRUE,
    stderr = err
  )
  status <- attr(out, "status")
  if (!is.null(status) && !identical(status, 0L)) {
    message <- c(out, readLines(err, warn = FALSE))
    stop(paste(message, collapse = "\n"), call. = FALSE)
  }
  parsed <- jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
  if (is.null(parsed$mapped_rxn) || !nzchar(parsed$mapped_rxn)) {
    stop("RXNMapper did not return a mapped reaction.", call. = FALSE)
  }
  confidence <- parsed$confidence
  if (is.null(confidence)) {
    confidence <- NA_real_
  }
  list(mapped_rxn = as.character(parsed$mapped_rxn), confidence = as.numeric(confidence))
}

#' Map many reaction SMILES in one RXNMapper process.
#'
#' @param reactions A named character vector of reaction SMILES.
#' @return A named list of results. Each result has `mapped_rxn`,
#'   `confidence`, and `error`.
#' @export
rxnmapper_map_batch <- function(reactions) {
  reactions <- as.character(reactions)
  if (!length(reactions)) {
    return(list())
  }
  ids <- names(reactions)
  if (is.null(ids)) ids <- as.character(seq_along(reactions))
  payload <- lapply(seq_along(reactions), function(i) {
    list(id = ids[[i]], smiles = reactions[[i]])
  })
  script <- system.file("rdkit", "rxnmapper_call.py", package = "MSCC")
  input <- tempfile("mscc-rxnmapper-batch-")
  on.exit(unlink(input), add = TRUE)
  jsonlite::write_json(list(reactions = unname(payload)), input, auto_unbox = TRUE)
  err <- tempfile("mscc-rxnmapper-batch-err-")
  on.exit(unlink(err), add = TRUE)
  out <- system2(rxnmapper_python(), args = script, stdin = input, stdout = TRUE, stderr = err)
  status <- attr(out, "status")
  if (!is.null(status) && !identical(status, 0L)) {
    message <- c(out, readLines(err, warn = FALSE))
    stop(paste(message, collapse = "\n"), call. = FALSE)
  }
  parsed <- jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
  names(parsed) <- vapply(parsed, function(item) as.character(item$id), character(1))
  parsed
}
