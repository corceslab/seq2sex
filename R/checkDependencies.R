#' Check that the external command-line tools are on PATH
#'
#' Checks the command-line tools needed for a modality's file input:
#' \itemize{
#'   \item `"ATAC"`: `bedtools` for fragment files, `tabix` for indexed
#'   (`.tbi` or `.csi`) fragment files, `samtools` for BAM or CRAM files. Matrices and
#'   ATAC objects need none.
#'   \item `"WGS"` and `"RNA"`: `samtools` for BAM or CRAM files. Other RNA
#'   input needs none.
#' }
#' Each extractor only needs the tools for its own input, so you can ignore
#' a missing tool you do not use (e.g. `samtools` if you only read fragment
#' files).
#'
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"`.
#'
#' @return invisibly `TRUE` if all tools are found. Otherwise an error names
#'   the missing tools, the input each is for, and how to install them.
#'
#' @examples
#' # TRUE if samtools is on PATH, otherwise an error with install hints
#' try(checkDependencies("WGS"))
#'
#' @export
checkDependencies <- function(modality = c("ATAC", "WGS", "RNA")) {
  modality <- match.arg(modality)
  required <- .TOOLS_FOR[[modality]]
  missing <- names(required)[Sys.which(names(required)) == ""]
  if (length(missing) > 0) .stopMissingTools(missing, required[missing])
  invisible(TRUE)
}

# The tools each modality's file input needs, and what each is for
.TOOLS_FOR <- list(
  ATAC = c(bedtools = "fragment files", tabix = "indexed fragment files", samtools = "BAM/CRAM files"),
  WGS  = c(samtools = "BAM/CRAM files"),
  RNA  = c(samtools = "BAM/CRAM files")
)

# Stops when any of tools is not on PATH; `what` says what they are needed
# for (e.g. "to read an ATAC fragment file"). Used inside the extractors, so
# that each one only asks for the tools it uses.
.requireTools <- function(tools, what) {
  missing <- tools[Sys.which(tools) == ""]
  if (length(missing) > 0) .stopMissingTools(missing, rep(what, length(missing)), needed_for = what)
  invisible(TRUE)
}

.stopMissingTools <- function(missing, uses, needed_for = NULL) {
  packages <- c(bedtools = "bedtools", tabix = "htslib", samtools = "samtools")[missing]
  listed <- if (is.null(needed_for)) {
    paste0(missing, " (for ", uses, ")", collapse = ", ")
  } else {
    paste0(paste(missing, collapse = ", "), ", needed ", needed_for)
  }
  stop(
    "Required tool(s) not found on PATH: ", listed, ".\n",
    "Install them and make sure they are on PATH before starting R ",
    "(for example: conda install -c bioconda ", paste(unique(packages), collapse = " "), ").",
    call. = FALSE
  )
}
