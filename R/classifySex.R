#' Classify sex from male-associated and female-associated signal
#'
#' This is the one function every modality (ATAC, RNA-seq, WGS) shares.
#' Extractors differ (fragment counts, gene expression, read depth) but all
#' of them boil down to "how much male-associated signal vs. female-associated
#' signal", so the ratio-and-threshold logic lives here exactly once.
#'
#' @param male_signal numeric vector of male-associated signal (counts, CPM,
#'   depth -- whatever units the extractor produced).
#' @param female_signal numeric vector of female-associated signal, same
#'   units and same length as `male_signal`.
#' @param pseudocount numeric added to numerator and denominator before
#'   taking the ratio, to avoid division by zero / instability at low
#'   signal. Default 1 (matches both the original ATAC and RNA-seq scripts).
#' @param male_threshold ratio strictly above this is called `"M"`.
#' @param female_threshold ratio at or below this is called `"F"`. Values
#'   strictly between `female_threshold` and `male_threshold` are
#'   `"ambiguous"`.
#' @param evidence_ok logical, recycled to `length(male_signal)`. `FALSE`
#'   forces `sex = "insufficient_evidence"` regardless of the ratio,
#'   letting extractors gate on modality-specific minimums (e.g. minimum
#'   cells, minimum markers detected, minimum read depth) without touching
#'   this function. Computation still proceeds normally either way --
#'   `ratio` is always computed -- only the label changes.
#'
#' @return a tibble with columns `male_signal`, `female_signal`, `ratio`,
#'   `sex` (one of `"M"`, `"F"`, `"ambiguous"`, or `"insufficient_evidence"`),
#'   and `evidence_ok`.
#'
#' @details
#' Different modalities may legitimately want different thresholds
#' (fragment-count ratios and CPM ratios don't necessarily have the same
#' dynamic range) -- that's expected, and is handled by `predictSex()`
#' passing modality-specific defaults into this same function. What should
#' NOT differ across modalities is the shape of the decision rule itself;
#' if you find yourself writing a second ratio-threshold implementation
#' for a new modality, that's a sign it should route through this one
#' instead.
#'
#' **`"ambiguous"` and `"insufficient_evidence"` are different failure
#' modes, not synonyms.** `"ambiguous"` means there was enough evidence to
#' trust the ratio, but the ratio itself landed in the inconclusive zone
#' between the two thresholds. `"insufficient_evidence"` means the
#' opposite: regardless of what the ratio says, there wasn't enough
#' signal (per whatever `evidence_ok` gate the calling extractor applied)
#' to trust it at all. Since this function still computes `ratio` in both
#' cases, callers who want to see what the ratio *would have* suggested,
#' evidence gate aside, can always read it directly from the `ratio`
#' column.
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

  sex <- dplyr::case_when(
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
    sex = sex,
    evidence_ok = evidence_ok
  )
}
