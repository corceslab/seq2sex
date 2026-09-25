# ---------------------------------------------------------------------------
# Automatic threshold calibration for predictSex()
# ---------------------------------------------------------------------------
#
# Three tiers, tried in order, each falling through to the next if it
# doesn't have enough real evidence to calibrate from:
#   1. Reported-sex calibration: if there's a real mix of known-M and
#      known-F replicates, grid-search thresholds that minimize
#      disagreement with them.
#   2. Valley-finding: if reported_sex isn't usable (absent, or all one
#      sex -- no contrast to calibrate against), look for genuine
#      bimodality in log10(ratio) and set thresholds around the valley
#      between the two modes.
#   3. Modality default: if neither tier finds enough real signal to
#      calibrate from (too few replicates, a genuinely single-sex
#      dataset, or a unimodal distribution), fall back to the same fixed
#      default predictSex() has always used.

.autoThresholds <- function(male_signal, female_signal, reported_sex, pseudocount,
                            default_male, default_female,
                            min_known_per_class = 2,
                            min_replicates_for_valley = 6) {
  reported_std <- if (!is.null(reported_sex)) {
    toupper(substr(as.character(reported_sex), 1, 1))
  } else {
    NULL
  }

  if (!is.null(reported_std)) {
    known <- !is.na(reported_std) & reported_std %in% c("M", "F")
    n_known_m <- sum(reported_std[known] == "M")
    n_known_f <- sum(reported_std[known] == "F")
    if (n_known_m >= min_known_per_class && n_known_f >= min_known_per_class) {
      calibrated <- .calibrateFromReportedSex(male_signal, female_signal, reported_std,
                                              pseudocount, default_male, default_female)
      if (!is.null(calibrated)) return(calibrated)
    }
  }

  if (length(male_signal) >= min_replicates_for_valley) {
    calibrated <- .calibrateFromValley(male_signal, female_signal, pseudocount)
    if (!is.null(calibrated)) return(calibrated)
  }

  list(male_threshold = default_male, female_threshold = default_female, method = "default")
}

# Tier 1: grid-search thresholds against known reported sex ---------------------------
#
# Minimizes a weighted penalty against replicates with a known M/F
# reported sex: a confident wrong call (predicted M when reported F, or
# vice versa) costs a full point, while an ambiguous call on the same
# sample costs much less (ambiguous_penalty) -- so the search prefers
# widening the ambiguous zone around a genuinely hard-to-call point over
# confidently guessing wrong, rather than treating both outcomes as
# equally bad. Ties are broken toward whichever candidate is closest to
# the modality default, so calibration doesn't drift arbitrarily when
# multiple threshold pairs score equally well. Returns NULL (falls
# through to the next tier) if there isn't enough known-sex data to
# calibrate against at all -- this function doesn't repeat the
# n_known_m/n_known_f gate its caller already applied, but does still
# guard against an unusably small absolute sample size.

.calibrateFromReportedSex <- function(male_signal, female_signal, reported_std, pseudocount,
                                      default_male, default_female,
                                      ambiguous_penalty = 0.25) {
  ratio <- (male_signal + pseudocount) / (female_signal + pseudocount)
  known <- !is.na(reported_std) & reported_std %in% c("M", "F") & !is.na(ratio)
  if (sum(known) < 4) return(NULL)

  male_candidates <- seq(0.2, 5, by = 0.1)
  female_candidates <- seq(0.05, 2, by = 0.05)

  best <- NULL
  best_score <- Inf
  best_dist <- Inf
  for (mt in male_candidates) {
    for (ft in female_candidates) {
      if (ft >= mt) next
      called <- ifelse(ratio[known] > mt, "M", ifelse(ratio[known] <= ft, "F", "ambiguous"))
      # A confident wrong call (predicted M when reported F, or vice
      # versa) is a much worse outcome than an ambiguous call on the
      # same sample -- scored accordingly, rather than counting both as
      # one equally-bad "mismatch". Without this distinction, the
      # optimizer has no incentive to widen the ambiguous zone around a
      # genuinely hard-to-call point instead of just guessing.
      wrong <- (called == "M" & reported_std[known] == "F") |
        (called == "F" & reported_std[known] == "M")
      ambiguous <- called == "ambiguous"
      score <- sum(wrong) + ambiguous_penalty * sum(ambiguous)
      dist <- abs(mt - default_male) + abs(ft - default_female)
      if (score < best_score || (score == best_score && dist < best_dist)) {
        best_score <- score
        best_dist <- dist
        best <- list(male_threshold = mt, female_threshold = ft, method = "reported_sex_calibration")
      }
    }
  }
  best
}

# Tier 2: find the valley between two modes in log10(ratio) ---------------------------
#
# Requires the smaller of the two tallest peaks to be a real peak (not
# density noise relative to the taller one) and the two peaks to be
# genuinely separated in log-ratio space -- otherwise this is very likely
# a single-sex dataset with no real second mode, not a true bimodal M/F
# split, and returns NULL (falls through to the modality default).

.calibrateFromValley <- function(male_signal, female_signal, pseudocount,
                                 min_peak_ratio = 0.15, min_peak_separation = 0.5) {
  ratio <- (male_signal + pseudocount) / (female_signal + pseudocount)
  log_ratio <- log10(ratio[is.finite(ratio) & ratio > 0])
  if (length(log_ratio) < 4 || stats::sd(log_ratio) == 0) return(NULL)

  d <- stats::density(log_ratio)
  is_peak <- c(FALSE, diff(sign(diff(d$y))) == -2, FALSE)
  peak_idx <- which(is_peak)
  if (length(peak_idx) < 2) return(NULL)

  top2 <- sort(peak_idx[order(d$y[peak_idx], decreasing = TRUE)[1:2]])

  if (d$y[top2[2]] < min_peak_ratio * d$y[top2[1]] ||
      d$x[top2[2]] - d$x[top2[1]] < min_peak_separation) {
    return(NULL)
  }

  valley_idx <- which.min(d$y[top2[1]:top2[2]]) + top2[1] - 1
  valley <- d$x[valley_idx]
  half_width <- (d$x[top2[2]] - d$x[top2[1]]) / 4

  list(
    male_threshold = 10^(valley + half_width),
    female_threshold = 10^(valley - half_width),
    method = "valley"
  )
}

# Applied once, after either the single-input or batch-mode result table
# is fully built (both go through predictSex()'s existing extraction +
# placeholder-threshold classification unchanged) -- recalibrates
# thresholds automatically if requested, then re-runs just classifySex()
# (cheap -- no re-extraction) with the resolved thresholds, and re-derives
# sex_mismatch, since predicted_sex just changed. Manual mode is a no-op
# here; the results/parameters it was given are already final.

.applyAutoThresholds <- function(results, auto_threshold, pseudocount, default_male, default_female) {
  if (!auto_threshold) {
    return(list(results = results, male_threshold = NULL, female_threshold = NULL, method = "manual"))
  }

  # Rows that failed extraction entirely (batch mode's error column) never
  # had real signal to calibrate from or reclassify -- excluded from
  # calibration, and left with their existing NA ratio/predicted_sex
  # untouched below, rather than having classifySex() relabel them as
  # "insufficient_evidence" (a real classification, not the same thing as
  # "extraction failed and there's nothing to classify at all").
  failed <- if ("error" %in% names(results)) !is.na(results$error) else rep(FALSE, nrow(results))

  reported <- if ("reported_sex" %in% names(results)) results$reported_sex else NULL
  calibrated <- .autoThresholds(
    male_signal = results$male_signal[!failed], female_signal = results$female_signal[!failed],
    reported_sex = if (!is.null(reported)) reported[!failed] else NULL, pseudocount = pseudocount,
    default_male = default_male, default_female = default_female
  )

  if (any(!failed)) {
    evidence_ok_all <- if ("evidence_ok" %in% names(results)) results$evidence_ok else rep(TRUE, nrow(results))

    cls <- classifySex(
      male_signal = results$male_signal[!failed], female_signal = results$female_signal[!failed],
      pseudocount = pseudocount, male_threshold = calibrated$male_threshold,
      female_threshold = calibrated$female_threshold, evidence_ok = evidence_ok_all[!failed]
    )

    # Built as full-length vectors, falling back to whatever was already
    # there (NA for failed rows) -- avoids any ambiguity about whether a
    # column like sex_mismatch already exists to index into.
    new_ratio <- results$ratio
    new_predicted <- results$predicted_sex
    new_ratio[!failed] <- cls$ratio
    new_predicted[!failed] <- cls$predicted_sex
    results$ratio <- new_ratio
    results$predicted_sex <- new_predicted

    if (!is.null(reported)) {
      reported_std <- toupper(substr(reported, 1, 1))
      new_mismatch <- if ("sex_mismatch" %in% names(results)) results$sex_mismatch else rep(NA, nrow(results))
      new_mismatch[!failed] <- dplyr::case_when(
        is.na(reported_std[!failed]) ~ NA,
        TRUE ~ new_predicted[!failed] != reported_std[!failed]
      )
      results$sex_mismatch <- new_mismatch
    }
  }

  list(results = results, male_threshold = calibrated$male_threshold,
       female_threshold = calibrated$female_threshold, method = calibrated$method)
}
