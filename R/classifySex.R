#' Classify sex from male- and female-associated signal
#'
#' The classification step shared by every modality. Computes
#' `ratio = (male_signal + pseudocount) / (female_signal + pseudocount)` and
#' calls each value `"M"` if `ratio > male_threshold`, `"F"` if
#' `ratio <= female_threshold`, and `"ambiguous"` in between. Unlike
#' `predictSex()`, it uses the thresholds as given and does no calibration.
#'
#' @param male_signal numeric vector of male-associated signal.
#' @param female_signal numeric vector of female-associated signal, the same
#'   length as `male_signal`.
#' @param pseudocount added to both signals before taking the ratio. Default 1.
#' @param male_threshold,female_threshold numeric thresholds on `ratio`;
#'   `female_threshold` must be less than `male_threshold`. Defaults 2 and
#'   0.1 (the RNA defaults).
#' @param evidence_ok logical, recycled to the length of `male_signal`.
#'   Values that are `FALSE` or `NA` are labeled `"insufficient_evidence"`. Mainly
#'   used by `predictSex()`. Default `TRUE`.
#'
#' @return a tibble with columns `male_signal`, `female_signal`, `ratio`,
#'   `predicted_sex` (`"M"`, `"F"`, `"ambiguous"` or
#'   `"insufficient_evidence"`; also `"insufficient_evidence"` when `ratio` is
#'   `NA`) and `evidence_ok`.
#'
#' @examples
#' classifySex(male_signal = c(500, 2, 0), female_signal = c(10, 800, 5))
#'
#' @export
classifySex <- function(male_signal,
                        female_signal,
                        pseudocount = 1,
                        male_threshold = 2,
                        female_threshold = 0.1,
                        evidence_ok = TRUE) {
  n <- length(male_signal)
  if (length(female_signal) != n) {
    stop("male_signal and female_signal must be the same length", call. = FALSE)
  }
  if (female_threshold >= male_threshold) {
    stop("female_threshold must be strictly less than male_threshold", call. = FALSE)
  }
  
  if (any(male_signal < 0, na.rm = TRUE) || any(female_signal < 0, na.rm = TRUE)) {
    stop("male_signal and female_signal must not be negative.", call. = FALSE)
  }
  
  evidence_ok <- rep_len(evidence_ok, n) %in% TRUE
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
