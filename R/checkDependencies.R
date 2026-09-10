#' Check that required external command-line tools are on PATH
#'
#' ATAC and WGS extraction shell out to bedtools/tabix/samtools rather than
#' reimplementing region counting in R -- see the package README for why.
#' This gives a clear, actionable error instead of a cryptic `system2`
#' failure when a tool is missing.
#'
#' @param modality one of `"atac"`, `"wgs"`. (`"rnaseq"` has no external
#'   dependencies -- it's pure R.)
#'
#' @return invisibly `TRUE` if all required tools are found; errors otherwise.
#' @export
checkDependencies <- function(modality = c("atac", "wgs")) {
  modality <- match.arg(modality)

  required <- switch(modality,
    atac = c("bedtools", "tabix"),
    wgs  = c("samtools")
  )

  missing <- required[Sys.which(required) == ""]

  if (length(missing) > 0) {
    stop(
      "Required external tool(s) not found on PATH: ", paste(missing, collapse = ", "), ".\n",
      "Install via conda/mamba, e.g.:\n",
      "  conda install -c bioconda ", paste(missing, collapse = " "), "\n",
      "or, on an HPC cluster with environment modules:\n",
      "  module load bedtools2 htslib   # (adjust names/versions for your site)",
      call. = FALSE
    )
  }

  invisible(TRUE)
}
