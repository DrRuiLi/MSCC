#' Python executable for RDKit CLI / subprocess calls
#'
#' Resolves the interpreter used by \code{system2} for
#' \code{inst/rdkit/canonical_mol.py} (canonical SMILES, molecule parts, MCS,
#' rxn ids). This is not the reticulate binder; see
#' \code{\link{rdkit_reticulate_python}}.
#'
#' @param python Optional path. When omitted, uses
#'   \code{MSCC_RDKIT_CLI_PYTHON} if set, otherwise the ICEBERG CPU interpreter.
#' @return The python executable path.
#' @export
rdkit_cli_python <- function(python = NULL) {
  if (is.null(python) || !nzchar(python)) {
    python <- Sys.getenv("MSCC_RDKIT_CLI_PYTHON", "")
  }
  if (!nzchar(python)) {
    python <- "/mnt/nas/conda/envs/lirui_iceberg_cpu/bin/python"
  }
  if (!file.exists(python)) {
    stop("The ICEBERG RDKit python was not found at ", python, call. = FALSE)
  }
  python
}

.rdkit_canonical_script <- function() {
  path <- system.file("rdkit", "canonical_mol.py", package = "MSCC")
  if (!nzchar(path) || !file.exists(path)) {
    stop("canonical_mol.py is not installed with MSCC.", call. = FALSE)
  }
  path
}

.rdkit_canonical_call <- function(request) {
  script <- .rdkit_canonical_script()
  input <- tempfile("mscc-rdkit-")
  on.exit(unlink(input), add = TRUE)
  jsonlite::write_json(request, input, auto_unbox = TRUE)
  python <- rdkit_cli_python()
  err <- tempfile("mscc-rdkit-err-")
  on.exit(unlink(err), add = TRUE)
  out <- system2(
    python,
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
  jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
}

#' Canonical SMILES from the copied ICEBERG canonical_root.
#'
#' @param smiles One SMILES string.
#' @return The canonical SMILES.
#' @export
rdkit_canonical_smiles <- function(smiles) {
  smiles <- as.character(smiles)[[1]]
  if (!nzchar(smiles) || is.na(smiles)) {
    stop("A SMILES string is required.", call. = FALSE)
  }
  .rdkit_canonical_call(list(task = "canonical", smiles = smiles))$smiles
}

#' Atoms, bonds, formula, and a temporary molblock for one SMILES.
#'
#' The molblock is only for callers that must hand a file to another program.
#' It is not stored on a molecule object.
#'
#' @param smiles One SMILES string.
#' @return A list with smiles, formula, molblock, atoms, and bonds.
#' @export
rdkit_molecule_parts <- function(smiles) {
  smiles <- as.character(smiles)[[1]]
  .rdkit_canonical_call(list(task = "graph", smiles = smiles))
}

#' One maximum common substructure, in canonical atom ids.
#'
#' @param from_smiles Substrate SMILES.
#' @param to_smiles Product SMILES.
#' @return A list with canonical smiles and atom-id pairs.
#' @export
rdkit_mcs_pairs <- function(from_smiles, to_smiles) {
  .rdkit_canonical_call(list(
    task = "mcs",
    from = as.character(from_smiles)[[1]],
    to = as.character(to_smiles)[[1]]
  ))
}

#' RXNMapper atom-map numbers named by canonical atom ids.
#'
#' @param mapped_smiles One mapped SMILES component.
#' @return A list with the canonical smiles and a named list of map numbers.
#' @export
rdkit_rxn_ids <- function(mapped_smiles) {
  .rdkit_canonical_call(list(task = "rxn", smiles = as.character(mapped_smiles)[[1]]))
}

#' SMILES with atom-map numbers in InChI heavy-atom order.
#'
#' Map number `k` is the 1-based position of that heavy atom in the InChI
#' atom order. HumanCyc `ATOM-CHARGES` uses these positions. The 0-based
#' index used by `ATOM-MAPPINGS` is `k - 1`.
#'
#' @param smiles One SMILES string.
#' @return The mapped SMILES.
#' @export
rdkit_inchi_map <- function(smiles) {
  .rdkit_canonical_call(list(
    task = "inchi_mapped",
    smiles = as.character(smiles)[[1]]
  ))
}

#' @rdname rdkit_inchi_map
#' @export
rdkit_inchi_mapped_smiles <- function(smiles) {
  rdkit_inchi_map(smiles)$smiles
}

#' Canonical atom ids for many HumanCyc compounds.
#'
#' @param compounds A list of lists with `compound_id`, `smiles`, and
#'   `charges`. Each charge has `index` and `charge`.
#' @return A list of records with canonical `smiles`, `atoms`, and `ok`.
#' @export
rdkit_inchi_records <- function(compounds) {
  if (!length(compounds)) {
    return(list())
  }
  .rdkit_canonical_call(list(task = "inchi_records", compounds = compounds))
}

#' Order atom ids by the RDKit index encoded after the underscore.
#'
#' The integer in \code{C_2} is \code{GetIdx() + 1}, so \code{C_2} precedes
#' \code{C_11}. This is the column order of an isotopomer bit string.
#' @noRd
.mscc_atom_id_order <- function(ids) {
  ids <- as.character(ids)
  if (!length(ids)) return(integer())
  suf <- suppressWarnings(as.integer(sub("^.*_", "", ids)))
  suf[!is.finite(suf)] <- Inf
  order(suf, seq_along(ids))
}

#' Consecutive names within one element, in RDKit atom order.
#'
#' \code{Ck} is bit position \code{k}.
#' @noRd
.mscc_atom_seq_names <- function(ids, elements) {
  ids <- as.character(ids)
  elements <- as.character(elements)
  out <- character(length(ids))
  if (!length(ids)) return(out)
  for (ele in unique(elements)) {
    hit <- which(elements == ele)
    ord <- hit[.mscc_atom_id_order(ids[hit])]
    out[ord] <- paste0(ele, seq_along(ord))
  }
  out
}

.rdkit_parts_igraph <- function(parts) {
  atoms <- parts$atoms
  if (!length(atoms)) {
    stop("The canonical molecule has no atoms.", call. = FALSE)
  }
  ids <- vapply(atoms, function(a) a$id, character(1))
  elements <- vapply(atoms, function(a) a$element, character(1))
  # name must match bond endpoints while the graph is built. It is replaced
  # with the consecutive label after the edges exist.
  vertices <- data.frame(
    name = ids,
    atom = elements,
    element = elements,
    id = ids,
    label = paste0(" ", elements, " "),
    x = vapply(atoms, function(a) a$x, numeric(1)),
    y = vapply(atoms, function(a) a$y, numeric(1)),
    stringsAsFactors = FALSE
  )
  bonds <- parts$bonds
  if (!length(bonds)) {
    edges <- data.frame(
      from = character(),
      to = character(),
      bond_type = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    edges <- data.frame(
      from = vapply(bonds, function(b) b$from, character(1)),
      to = vapply(bonds, function(b) b$to, character(1)),
      bond_type = vapply(bonds, function(b) b$bond_type, numeric(1)),
      stringsAsFactors = FALSE
    )
  }
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
  igraph::set_vertex_attr(
    g,
    "name",
    value = .mscc_atom_seq_names(
      igraph::vertex_attr(g, "id"),
      igraph::vertex_attr(g, "element")
    )
  )
}

.rdkit_parts_isotopomer <- function(parts) {
  atoms <- parts$atoms
  ids <- vapply(atoms, function(a) a$id, character(1))
  elements <- vapply(atoms, function(a) a$element, character(1))
  row <- as.list(stats::setNames(elements, ids))
  n_carbon <- sum(elements == "C")
  row <- c(
    list(
      isotopomer = paste0(rep("0", n_carbon), collapse = ""),
      isotopologue = "M+0",
      label = "base",
      abundance = 1,
      path = ""
    ),
    row
  )
  as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
}
