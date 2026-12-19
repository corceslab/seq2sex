# ---------------------------------------------------------------------------
# Automatic threshold calibration for predictSex()
# ---------------------------------------------------------------------------
#
# Works on log10(ratio), where males and females usually sit about 1,000x
# apart. Tried in order:
#   1. Two groups (6+ replicates). Split all replicates (labelled or not; "mixed" left out)
#      into a low and a high group (the split with the smallest within-group
#      spread). They count as two groups when their centres are >= 10x apart
#      and the distance is >= 2x the summed spreads. The high group is male
#      (the ratio is male / female), once a naming check passes: for RNA, the
#      low group must have >= 10x the female signal and the high group >= 10x
#      the male signal (scale-free); otherwise the group centres must lie
#      within 10x of the default thresholds. Reported sex can stand in for a
#      failed check (more than half agreeing, with at least one reported M in
#      the high group and one reported F in the low); it never vetoes the groups:
#      disagreeing replicates are mismatches, with a warning when over 25%. Thresholds sit at each group's
#      inner edge, so replicates between the groups are ambiguous.
#   2. Fit to reported sex: with no two groups (or under 6 replicates) but at least 2 replicates
#      reported M and 2 reported F, grid-search the thresholds that best
#      agree with them.
#   3. One group (6+ replicates). Named by the default thresholds when its centre is clearly
#      on one side of them; by the reported sex when the centre is between
#      them, or when at least 2 replicates, all of one sex, say otherwise
#      (with a warning). Otherwise the defaults are used, with a warning.
#
# Each result has a `note` (NA when nothing needs saying), recorded as
# parameters$threshold_note. .checkCalibratedThresholds() then replaces an
# invalid pair by the defaults and warns about an unusual one.

.GROUPS <- list(min_distance = 1,     # log10: group centres >= 10x apart
                min_spread_ratio = 2, # distance >= 2 x (spread low + spread high)
                tol_min = 1,          # log10: a group's edge is >= 10x from its centre ...
                tol_spreads = 3,      # ... or 3 spreads, whichever is larger
                check_fold = 1,       # log10: naming check margin (10x)
                min_replicates = 6)   # below this, only the fit to reported sex or the defaults

.autoThresholds <- function(male_signal, female_signal, reported_sex, pseudocount,
                            default_male, default_female, check_direction = FALSE,
                            min_known_per_class = 2) {
  n <- length(male_signal)
  reported_std <- if (!is.null(reported_sex)) .standardizeReportedSex(reported_sex) else rep(NA_character_, n)
  defaults <- function(note) {
    list(male_threshold = default_male, female_threshold = default_female, method = "default", note = note)
  }
  ratio <- (male_signal + pseudocount) / (female_signal + pseudocount)
  use <- is.finite(ratio) & ratio > 0 & (is.na(reported_std) | reported_std != "mixed")
  x <- log10(ratio[use])
  lab <- reported_std[use]
  n_m <- sum(lab %in% "M")
  n_f <- sum(lab %in% "F")

  enough <- length(x) >= .GROUPS$min_replicates

  # 1. Two groups
  g <- if (enough) .findTwoGroups(x) else NULL
  if (!is.null(g)) {
    high <- x > g$cut
    check_ok <- if (check_direction) {
      fm <- female_signal[use] + pseudocount
      mm <- male_signal[use] + pseudocount
      log10(stats::median(fm[!high]) / stats::median(fm[high])) >= .GROUPS$check_fold &&
        log10(stats::median(mm[high]) / stats::median(mm[!high])) >= .GROUPS$check_fold
    } else {
      g$centre_low <= log10(default_female) + .GROUPS$check_fold &&
        g$centre_high >= log10(default_male) - .GROUPS$check_fold
    }
    n_lab <- n_m + n_f
    agree <- sum(lab[high] %in% "M") + sum(lab[!high] %in% "F")
    # Reported sex can stand in for a failed check only if it names both groups
    labels_agree <- n_lab > 0 && agree > n_lab / 2 &&
      any(lab[high] %in% "M") && any(lab[!high] %in% "F")
    labels_disagree <- n_lab > 0 && agree < 0.75 * n_lab # worth a warning
    if (check_ok || labels_agree) {
      th <- .groupThresholds(g)
      note <- NA_character_
      if (!check_ok) {
        note <- paste0("two groups found; their naming was confirmed by the reported sex (",
                       agree, " of ", n_lab, " agree), not by the signal levels")
      } else if (labels_disagree) {
        note <- paste0("two groups found, but only ", agree, " of ", n_lab,
                       " replicates with a reported sex fall in the matching group")
        warning("The replicates split into a male and a female group, but only ", agree, " of ", n_lab,
                " replicates with a reported sex fall in the matching group. The calls follow the data; ",
                "check the reported sex (see sex_mismatch).", call. = FALSE)
      }
      return(list(male_threshold = th[["male"]], female_threshold = th[["female"]],
                  method = "two_groups", note = note))
    }
  }

  # 2. Fit to reported sex
  if (n_m >= min_known_per_class && n_f >= min_known_per_class) {
    calibrated <- .calibrateFromReportedSex(male_signal[use], female_signal[use], lab,
                                            pseudocount, default_male, default_female)
    if (!is.null(calibrated)) {
      return(c(calibrated, note = "no clear male and female groups; thresholds fitted to the reported sex"))
    }
  }

  # 3. One group
  if (!enough) {
    return(defaults(sprintf(paste0("%d replicate(s) are too few (need %d) to set thresholds from the data, ",
                                   "and fewer than %d replicates of each sex are reported; default thresholds used"),
                            length(x), .GROUPS$min_replicates, min_known_per_class)))
  }
  .oneGroupThresholds(x, lab, default_male, default_female, defaults)
}

# Splits sorted log10 ratios at the point with the smallest within-group sum
# of squares; returns NULL unless the two sides form separate groups.
.findTwoGroups <- function(x) {
  xs <- sort(x)
  n <- length(xs)
  if (n < 2) return(NULL)
  i <- seq_len(n - 1)
  cs <- cumsum(xs)
  cs2 <- cumsum(xs^2)
  ss_low <- cs2[i] - cs[i]^2 / i
  ss_high <- (cs2[n] - cs2[i]) - (cs[n] - cs[i])^2 / (n - i)
  k <- which.min(ss_low + ss_high)
  low <- xs[1:k]
  high <- xs[(k + 1):n]
  g <- list(cut = xs[k], centre_low = stats::median(low), centre_high = stats::median(high),
            spread_low = .groupSpread(low), spread_high = .groupSpread(high))
  distance <- g$centre_high - g$centre_low
  if (distance < .GROUPS$min_distance ||
      distance < .GROUPS$min_spread_ratio * (g$spread_low + g$spread_high)) {
    return(NULL)
  }
  g
}

# Robust spread (MAD, log10 units), at least 0.1; 0.15 for groups under 3
.groupSpread <- function(v) {
  if (length(v) < 3) return(0.15)
  max(stats::mad(v), 0.1)
}

# Thresholds at each group's inner edge: M above (high centre - tolerance),
# F at or below (low centre + tolerance). If the edges cross, the middle half
# of the gap between the centres is ambiguous instead.
.groupThresholds <- function(g) {
  tol <- function(s) max(.GROUPS$tol_min, .GROUPS$tol_spreads * s)
  male <- g$centre_high - tol(g$spread_high)
  female <- g$centre_low + tol(g$spread_low)
  if (female >= male) {
    mid <- (g$centre_low + g$centre_high) / 2
    quarter <- (g$centre_high - g$centre_low) / 4
    male <- mid + quarter
    female <- mid - quarter
  }
  c(male = 10^male, female = 10^female)
}

.oneGroupThresholds <- function(x, lab, default_male, default_female, defaults) {
  centre <- stats::median(x)
  tol <- max(.GROUPS$tol_min, .GROUPS$tol_spreads * .groupSpread(x))
  by_default <- if (centre > log10(default_male)) "M" else if (centre <= log10(default_female)) "F" else NA
  known <- lab[lab %in% c("M", "F")]
  by_label <- if (length(known) > 0 && length(unique(known)) == 1) known[1] else NA
  sex_word <- c(M = "male", F = "female")
  from_label <- function(note) {
    th <- if (by_label == "M") {
      m <- 10^(centre - tol); c(male = m, female = m / 10)
    } else {
      f <- 10^(centre + tol); c(male = f * 10, female = f)
    }
    list(male_threshold = th[["male"]], female_threshold = th[["female"]],
         method = "one_group_reported", note = note)
  }
  if (!is.na(by_default)) {
    if (!is.na(by_label) && by_label != by_default && length(known) >= 2) {
      note <- paste0("one group; the default thresholds call it ", sex_word[[by_default]],
                     ", but all ", length(known), " replicates with a reported sex are ",
                     sex_word[[by_label]], "; named by the reported sex")
      warning("The replicates form one group. ", toupper(substr(note, 1, 1)), substring(note, 2),
              ". Check the reported sex and the markers.", call. = FALSE)
      return(from_label(note))
    }
    return(defaults(paste0("one group of replicates (no male/female split), called ",
                           sex_word[[by_default]], " by the default thresholds")))
  }
  if (!is.na(by_label)) {
    return(from_label(paste0("one group of replicates, between the default thresholds; named ",
                             sex_word[[by_label]], " by the reported sex")))
  }
  note <- paste0("one group of replicates that sits between the default thresholds, so most ",
                 "calls are ambiguous; default thresholds used")
  warning("The replicates form one group that sits between the default thresholds, so most calls ",
          "will be ambiguous. Give the reported sex for some replicates, or set ",
          "male_threshold/female_threshold by hand.", call. = FALSE)
  defaults(note)
}

# Sanity check on calibrated thresholds -------------------------------------------------
#
# For thresholds set from the data or the reported sex. A pair that
# cannot classify (non-finite, non-positive, or male <= female) is replaced
# by the defaults with a warning. A valid pair is kept, with a warning when:
#   male threshold   is more than max_fold x from its default (either way;
#                    max_fold^2 for two groups, which follow the data's scale)
#   female threshold is more than max_fold x from its default (same)
#   ambiguous zone   (male / female) is wider than max_zone_fold (not for two
#                    groups, where the gap between them is ambiguous)
# (defaults RNA 1 / 0.1, ATAC 0.5 / 0.1, WGS 0.5 / 0.2; zone 2.5-10x). Not
# applied to normalized input, whose ratio scale differs from the defaults'.
.checkCalibratedThresholds <- function(calibrated, default_male, default_female,
                                       max_fold = 10, max_zone_fold = 100) {
  if (!calibrated$method %in% c("reported_sex_calibration", "two_groups", "one_group_reported")) return(calibrated)
  if (is.null(calibrated$note)) calibrated$note <- NA_character_
  mt <- calibrated$male_threshold
  ft <- calibrated$female_threshold
  source <- switch(calibrated$method,
    two_groups = "thresholds set from the male and female groups in the data",
    one_group_reported = "thresholds set from the reported sex of a single group",
    "thresholds fitted to the reported sex")
  ok <- length(mt) == 1 && length(ft) == 1 && is.finite(mt) && is.finite(ft) &&
    mt > 0 && ft > 0 && mt > ft
  if (!ok) {
    note <- sprintf("the %s were invalid (male %s, female %s); default thresholds used",
                    source, format(mt), format(ft))
    warning("Threshold calibration: ", note, ".", call. = FALSE)
    return(list(male_threshold = default_male, female_threshold = default_female,
                method = "default", note = note))
  }
  # Two groups follow the data's own scale, so only a much larger shift is flagged
  if (calibrated$method == "two_groups") max_fold <- max_fold^2
  problems <- character(0)
  if (mt > default_male * max_fold || mt < default_male / max_fold) {
    problems <- c(problems, sprintf("male threshold %.3g is more than %gx from the default %g",
                                    mt, max_fold, default_male))
  }
  if (ft > default_female * max_fold || ft < default_female / max_fold) {
    problems <- c(problems, sprintf("female threshold %.3g is more than %gx from the default %g",
                                    ft, max_fold, default_female))
  }
  # Between two groups a wide ambiguous zone is expected
  if (calibrated$method != "two_groups" && mt / ft > max_zone_fold) {
    problems <- c(problems, sprintf("the male threshold is %.0fx the female threshold, so many replicates may be called ambiguous (limit %gx)",
                                    mt / ft, max_zone_fold))
  }
  if (length(problems) > 0) {
    note <- paste0("the ", source, " are unusual: ", paste(problems, collapse = "; "))
    warning("Threshold calibration: ", note, ". This is expected with your own markers or ",
            "normalized data; otherwise check the calls.", call. = FALSE)
    calibrated$note <- if (is.na(calibrated$note)) note else paste0(calibrated$note, "; ", note)
  }
  calibrated
}

# Step 2: grid search against known reported sex ---------------------------
#
# Over replicates reported M or F, a wrong call (M for a reported F, or the
# reverse) costs 1 and an ambiguous call costs ambiguous_penalty, so the
# search prefers widening the ambiguous zone to calling a hard case wrong.
# Ties go to the pair closest to the modality defaults. Returns NULL with
# fewer than 4 known replicates.
#
# The grid search sees only labelled replicates, so it can leave a
# threshold on top of a hard case. Each threshold is then moved to the
# middle of the nearest gap in the full ratio distribution (labelled and
# unlabelled; see .anchorToGap()).
.calibrateFromReportedSex <- function(male_signal, female_signal, reported_std, pseudocount,
                                      default_male, default_female,
                                      ambiguous_penalty = 0.25) {
  ratio <- (male_signal + pseudocount) / (female_signal + pseudocount)
  known <- !is.na(reported_std) & reported_std %in% c("M", "F") & !is.na(ratio)
  if (sum(known) < 4) return(NULL)

  male_candidates <- seq(0.2, 5, by = 0.1)
  female_candidates <- seq(0.05, 2, by = 0.05)

  grid_male <- NULL
  grid_female <- NULL
  best_score <- Inf
  best_dist <- Inf
  for (mt in male_candidates) {
    for (ft in female_candidates) {
      if (ft >= mt) next
      called <- ifelse(ratio[known] > mt, "M", ifelse(ratio[known] <= ft, "F", "ambiguous"))
      # A wrong call costs more than an ambiguous one
      wrong <- (called == "M" & reported_std[known] == "F") |
        (called == "F" & reported_std[known] == "M")
      ambiguous <- called == "ambiguous"
      score <- sum(wrong) + ambiguous_penalty * sum(ambiguous)
      dist <- abs(mt - default_male) + abs(ft - default_female)
      if (score < best_score || (score == best_score && dist < best_dist)) {
        best_score <- score
        best_dist <- dist
        grid_male <- mt
        grid_female <- ft
      }
    }
  }
  if (is.null(grid_male)) return(NULL)

  anchored_male <- .anchorToGap(ratio, grid_male)
  anchored_female <- .anchorToGap(ratio, grid_female)

  # If anchoring crossed the thresholds, keep the grid-search values
  if (anchored_female < anchored_male) {
    male_threshold <- anchored_male
    female_threshold <- anchored_female
  } else {
    male_threshold <- grid_male
    female_threshold <- grid_female
  }

  list(male_threshold = male_threshold, female_threshold = female_threshold,
       method = "reported_sex_calibration")
}

# Moves a threshold to the log10 midpoint between the nearest ratio above
# it and the nearest ratio at or below it. Returns it unchanged if either
# side has no data.
.anchorToGap <- function(ratio, threshold) {
  ratio <- ratio[is.finite(ratio) & ratio > 0]
  above <- suppressWarnings(min(ratio[ratio > threshold]))
  at_or_below <- suppressWarnings(max(ratio[ratio <= threshold]))
  if (!is.finite(above) || !is.finite(at_or_below)) return(threshold)
  10^((log10(above) + log10(at_or_below)) / 2)
}

# Runs once on the full result table (single input or batch). In auto mode,
# chooses the thresholds, reclassifies with classifySex() (no re-extraction)
# and recomputes sex_mismatch. Manual thresholds pass through unchanged.
.applyAutoThresholds <- function(results, auto_threshold, pseudocount, default_male, default_female,
                                 check_thresholds = TRUE, check_direction = FALSE, species = NULL) {
  chrX_only <- .isChrXOnly(results)
  if (!auto_threshold) {
    if (any(chrX_only)) {
      stop("This matrix has no chrY features, so sex is called from chrX alone and the thresholds are set ",
           "automatically. Leave male_threshold and female_threshold unset.", call. = FALSE)
    }
    return(list(results = results, male_threshold = NULL, female_threshold = NULL, method = "manual",
                note = NA_character_))
  }
  if (any(chrX_only) && !all(chrX_only)) {
    stop("Some matrices have chrY features and some do not, so their calls cannot share thresholds. ",
         "Run the two kinds separately.", call. = FALSE)
  }

  # Rows that failed extraction (batch mode's error column) are left out of
  # calibration and keep their NA ratio and call
  failed <- if ("error" %in% names(results)) !is.na(results$error) else rep(FALSE, nrow(results))
  evidence_ok_all <- if ("evidence_ok" %in% names(results)) results$evidence_ok else rep(TRUE, nrow(results))

  # Rows without enough evidence are left out of calibration (their ratio is
  # too noisy) but reclassified; they stay insufficient_evidence
  calibration_exclude <- failed | !evidence_ok_all

  reported <- if ("reported_sex" %in% names(results)) results$reported_sex else NULL

  # A whole marker class absent (single-sex RNA dataset with zero-count genes
  # dropped, or gene models without e.g. XIST): one signal is zero, so there
  # is nothing to calibrate on, and calibrating to reported_sex would move
  # the thresholds to hide a swapped sample. The usual defaults cannot call
  # the absent sex either, so the single-class thresholds are used.
  absent <- if ("absent_marker_class" %in% names(results)) unique(stats::na.omit(results$absent_marker_class)) else character(0)
  class_absent <- length(absent) > 0
  if (class_absent && length(absent) == 1 && pseudocount <= 0) {
    warning("A marker class is absent and pseudocount is 0, so the ratio is undefined; ",
            "pseudocount 1 is used to classify on the ", setdiff(c("male", "female"), absent),
            "-associated signal alone.", call. = FALSE)
    pseudocount <- 1
  }
  calibrated <- if (all(chrX_only) && length(chrX_only)) {
    .chrXOnlyThresholds(results$female_signal[!calibration_exclude], pseudocount, species)
  } else if (class_absent && length(absent) == 1) {
    .singleClassThresholds(absent, pseudocount)
  } else if (class_absent) {
    list(male_threshold = default_male, female_threshold = default_female, method = "default",
         note = "no male or female marker genes found; default thresholds used")
  } else {
    .autoThresholds(
      male_signal = results$male_signal[!calibration_exclude],
      female_signal = results$female_signal[!calibration_exclude],
      reported_sex = if (!is.null(reported)) reported[!calibration_exclude] else NULL,
      pseudocount = pseudocount,
      default_male = default_male, default_female = default_female,
      check_direction = check_direction
    )
  }
  if (check_thresholds && !any(chrX_only)) {
    calibrated <- .checkCalibratedThresholds(calibrated, default_male, default_female)
  }
  if (is.null(calibrated$note)) calibrated$note <- NA_character_

  if (any(!failed)) {
    cls <- classifySex(
      male_signal = results$male_signal[!failed], female_signal = results$female_signal[!failed],
      pseudocount = pseudocount, male_threshold = calibrated$male_threshold,
      female_threshold = calibrated$female_threshold, evidence_ok = evidence_ok_all[!failed]
    )

    # Full-length vectors; failed rows keep their existing (NA) values
    new_ratio <- results$ratio
    new_predicted <- results$predicted_sex
    new_ratio[!failed] <- cls$ratio
    new_predicted[!failed] <- cls$predicted_sex
    if (identical(calibrated$method, "single_class_default")) {
      new_predicted <- .singleClassDepthGate(results, new_predicted, absent)
    }
    results$ratio <- new_ratio
    results$predicted_sex <- new_predicted

    if (!is.null(reported)) {
      new_mismatch <- if ("sex_mismatch" %in% names(results)) results$sex_mismatch else rep(NA, nrow(results))
      new_mismatch[!failed] <- .isSexMismatch(new_predicted[!failed], reported[!failed])
      results$sex_mismatch <- new_mismatch
    }
  }

  list(results = results, male_threshold = calibrated$male_threshold,
       female_threshold = calibrated$female_threshold, method = calibrated$method,
       note = calibrated$note, cutoffs = calibrated$cutoffs, species = species)
}

# Single-class rule (one marker class absent from the data) ---------------------------
#
# With one class absent its signal is zero, so the ratio only tracks the
# present class: female absent, ratio = (male + pc) / pc; male absent,
# ratio = pc / (female + pc). The usual defaults (M > 1, F <= 0.1) cannot
# call the absent sex: a female in a dataset without XIST in the gene models
# is always "M". The thresholds are set on the present class's signal (mean
# CPM of its markers) instead, written as ratios so the ratio column and the
# plots stay consistent:
#   female absent: M if male_signal > 5,     F if male_signal <= 1
#   male absent:   F if female_signal >= 20, M if female_signal < 2
# (Observed, 3' scRNA pseudobulks: Y markers 45-280 CPM in males, < 1 in
# females; XIST ~1000 CPM in females, < 5 in males.)
.SINGLE_CLASS_CPM <- list(
  male   = c(call = 5,  absent = 1),   # present class male (female absent)
  female = c(call = 20, absent = 2)    # present class female (male absent)
)

.singleClassThresholds <- function(absent, pseudocount) {
  pc <- pseudocount
  if (absent == "female") {
    cut <- .SINGLE_CLASS_CPM$male
    list(male_threshold = (cut[["call"]] + pc) / pc, female_threshold = (cut[["absent"]] + pc) / pc,
         method = "single_class_default")
  } else {
    cut <- .SINGLE_CLASS_CPM$female
    list(male_threshold = pc / (cut[["absent"]] + pc), female_threshold = pc / (cut[["call"]] + pc),
         method = "single_class_default")
  }
}

# A call that rests on the absence of the present class's signal (F when
# the female markers are absent, M when the male markers are) needs enough
# depth for that signal to have shown: at the calling level (5 CPM male,
# 20 CPM female per gene), the measured marker genes together must expect
# >= 10 reads. Shallower replicates become insufficient_evidence. Skipped
# when library_size or the measured-gene count is missing (e.g. a signal
# table without them).
.SINGLE_CLASS_MIN_EXPECTED_READS <- 10

.singleClassDepthGate <- function(results, predicted, absent) {
  present <- setdiff(c("male", "female"), absent)
  n_col <- paste0("n_", present, "_genes_measured")
  if (!all(c("library_size", n_col) %in% names(results))) return(predicted)
  absence_call <- if (absent == "female") "F" else "M"
  expected <- results$library_size / 1e6 * .SINGLE_CLASS_CPM[[present]][["call"]] * results[[n_col]]
  shallow <- !is.na(predicted) & predicted == absence_call & !is.na(expected) &
    expected < .SINGLE_CLASS_MIN_EXPECTED_READS
  predicted[shallow] <- "insufficient_evidence"
  predicted
}

# Call from chrX alone (ATAC matrix without chrY; see extractATACMatrix()) ---------------------------
#
# female_signal is the female-region count per million counts on the
# reference chromosome. Cutoffs per species are in .CHRX_ONLY
# (extractATACMatrix.R). Human defaults: "M" below 1,500, "F" from 5,500 (no
# wrong calls in 499 validation donors; placenta males, which hold maternal
# cells, reach 5,000). Mouse: "M" below 200, "F" from 1,000 (peak matrix:
# females ~2,000, males ~70, likely mixed samples 450-820). With 6+ replicates
# that form two clearly separate groups (centres >= 2.5x apart and the
# distance >= 2x the summed spreads, the low group centred below the male
# cutoff and the high group above min_female_centre), the cutoffs are set at
# each group's inner edge, as for the ratio, but never outside the default
# ambiguous zone. Written as ratio thresholds, ratio = pc / (female_signal +
# pc), so the ratio column and the plots stay consistent.
.CHRX_GROUPS <- list(min_distance = 0.4, min_spread_ratio = 2, tol_min = 0.15, tol_spreads = 3,
                     min_replicates = 6)

.isChrXOnly <- function(results) {
  if (!all(c("reference_counts", "absent_marker_class") %in% names(results))) return(rep(FALSE, nrow(results)))
  !is.na(results$reference_counts) & results$absent_marker_class %in% "male"
}

.chrXOnlyThresholds <- function(score, pseudocount, species = "human") {
  if (is.null(species) || !species %in% names(.CHRX_ONLY)) species <- "human"
  P <- .CHRX_ONLY[[species]]
  pc <- if (pseudocount > 0) pseudocount else 1
  as_ratio <- function(male_below, female_from, method, note) {
    list(male_threshold = pc / (male_below + pc), female_threshold = pc / (female_from + pc),
         method = method, cutoffs = c(male_below = male_below, female_from = female_from),
         note = sprintf("%s (female_signal: male below %s, female from %s)", note,
                        format(signif(male_below, 3), big.mark = ","), format(signif(female_from, 3), big.mark = ",")))
  }
  default_note <- "no chrY features; called from chrX alone with the default cutoffs"
  defaults <- function(why) {
    as_ratio(P$male_below, P$female_from, "chrX_only_default", paste0(default_note, why))
  }
  score <- score[is.finite(score)]
  if (length(score) < .CHRX_GROUPS$min_replicates) return(defaults(""))
  x <- log10(score + P$offset)
  xs <- sort(x)
  n <- length(xs)
  i <- seq_len(n - 1)
  cs <- cumsum(xs); cs2 <- cumsum(xs^2)
  ss <- (cs2[i] - cs[i]^2 / i) + ((cs2[n] - cs2[i]) - (cs[n] - cs[i])^2 / (n - i))
  k <- which.min(ss)
  low <- xs[1:k]; high <- xs[(k + 1):n]
  cl <- stats::median(low); ch <- stats::median(high)
  sl <- .groupSpread(low); sh <- .groupSpread(high)
  dist <- ch - cl
  back <- function(v) 10^v - P$offset
  separate <- dist >= .CHRX_GROUPS$min_distance && dist >= .CHRX_GROUPS$min_spread_ratio * (sl + sh)
  named <- back(cl) < P$male_below && back(ch) > P$min_female_centre
  if (!separate || !named) return(defaults(" (the replicates do not form a clear male and a clear female group)"))
  tol <- function(sp) max(.CHRX_GROUPS$tol_min, .CHRX_GROUPS$tol_spreads * sp)
  m <- cl + tol(sl); f <- ch - tol(sh)
  if (m >= f) {
    mid <- (cl + ch) / 2; q <- dist / 4
    m <- mid - q; f <- mid + q
  }
  # Never more permissive than the default ambiguous zone allows: no "F"
  # below the default male cutoff, no "M" above the default female cutoff
  as_ratio(min(back(m), P$female_from), max(back(f), P$male_below), "chrX_only_two_groups",
           "no chrY features; called from chrX alone, with cutoffs set from the male and female groups in the data")
}
