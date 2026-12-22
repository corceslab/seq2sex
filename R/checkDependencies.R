#' Check that the external command-line tools are on PATH
#'
#' ATAC extraction calls `bedtools` and `tabix`; WGS extraction and RNA
#' extraction from BAM files call `samtools`. Stops with install hints if a tool is missing.
#'
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"` (BAM input).
#'
#' @return invisibly `TRUE` if all required tools are found; errors otherwise.
#'
#' @examples
#' # TRUE if samtools is on PATH, otherwise an error with install hints
#' try(checkDependencies("WGS"))
#'
#' @export
checkDependencies <- function(modality = c("ATAC", "WGS", "RNA")) {
  modality <- match.arg(modality)
  
  required <- switch(modality,
                     ATAC = c("bedtools", "tabix"),
                     WGS  = c("samtools"),
                     RNA  = c("samtools")
  )
  
  missing <- required[Sys.which(required) == ""]
  
  if (length(missing) > 0) {
    packages <- c(bedtools = "bedtools", tabix = "htslib", samtools = "samtools")[missing]
    stop(
      "Required tool(s) not found on PATH: ", paste(missing, collapse = ", "), ".\n",
      "Install them and make sure they are on PATH before starting R ",
      "(for example: conda install -c bioconda ", paste(unique(packages), collapse = " "), ").",
      call. = FALSE
    )
  }

  invisible(TRUE)
}
