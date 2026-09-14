#' Classify sex from male-associated and female-associated signal
#'
#' Shared function across every modality (ATAC, RNA, WGS) to compare how much 
#' male-associated signal vs. female-associated signal there is.
#'
#' @param male_signal numeric vector of male-associated signal.
#' @param female_signal numeric vector of female-associated signal.
#' @param pseudocount numeric added to numerator and denominator before
#'   taking the ratio, to avoid division by zero / instability at low
#'   signal. Default 1 (matches both the original ATAC and RNA-seq scripts).
#' @param male_threshold ratio strictly above this is called `"M"`.
#' @param female_threshold ratio at or below this is called `"F"`. Values
#'   strictly between `female_threshold` and `male_threshold` are
#'   `"ambiguous"`.
#' @param evidence_ok logical, for internal use when function is run within
#' `predictSex()`.
#
#' @return a tibble with columns `male_signal`, `female_signal`, `ratio`,
#'   `predicted_sex` (one of `"M"`, `"F"`, `"ambiguous"`, or
#'   `"insufficient_evidence"`), and `evidence_ok`.
#'
#' @examples
#' classifySex(male_signal = c(500, 2, 0), female_signal = c(10, 800, 5))
#'
#' @export
classifySex <- function(male_signal,
                        female_signal,
                        pseudocount = 1,
                        male_threshold = 1,
                        female_threshold = 0.1,
                        evidence_ok = TRUE) {
  n <- length(male_signal)
  if (length(female_signal) != n) {
    stop("male_signal and female_signal must be the same length", call. = FALSE)
  }
  if (female_threshold >= male_threshold) {
    stop("female_threshold must be strictly less than male_threshold", call. = FALSE)
  }
  
  evidence_ok <- rep_len(evidence_ok, n)
  ratio <- (male_signal + pseudocount) / (female_signal + pseudocount)
  
  predicted_sex <- dplyr::case_when(
    !evidence_ok              ~ "insufficient_evidence",
    is.na(ratio)              ~ "insufficient_evidence",
    ratio > male_threshold    ~ "M",
    ratio <= female_threshold ~ "F",
    TRUE                      ~ "ambiguous"
  )
  
  tibble::tibble(
    male_signal = male_signal,
    female_signal = female_signal,
    ratio = ratio,
    predicted_sex = predicted_sex,
    evidence_ok = evidence_ok
  )
}
