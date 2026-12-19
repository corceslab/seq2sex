#' Check that the external command-line tools are on PATH
#'
#' ATAC extraction calls `bedtools` and `tabix`; WGS extraction and RNA
#' extraction from BAM files call `samtools`. Stops with install hints if a tool is missing.
#'
#' @param modality one of `"ATAC"`, `"WGS"`, `"RNA"` (BAM input).
#'
#' @return invisibly `TRUE` if all required tools are found; errors otherwise.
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
