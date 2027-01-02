# ---------------------------------------------------------------------------
# Automatic thresholds for predictSex()
# ---------------------------------------------------------------------------
#
# One rule for every input, on log10(ratio) with males high. In order:
#   auto_detected  the samples split into two clearly separate groups: the
#                  thresholds sit in the middle of the gap between the two
#                  groups' centers (medians), and the middle 30% of the gap
#                  is ambiguous.
#   default        the built-in thresholds, for the built-in markers on raw
#                  counts.
#   uncalibrated   neither applies (normalized data or user-supplied markers
#                  that do not split): no M/F calls.
# Reported sex never sets the thresholds; it only checks the calls.
#
# markers_used says what the call rests on: "both" (the male/female ratio),
# "male_only" (no female markers in the data) or "female_only" (no male
# markers in the data, including ATAC peak matrices without chrY). Each is
# written as a ratio, so that the ratio column and the plots stay consistent:
#   male_only:   ratio = (male_signal + pc) / pc
#   female_only: ratio = pc / (female_signal + pc)

.AUTO_AMBIGUOUS_SHARE <- 0.30  # middle 30% of the gap between the groups is ambiguous
.AUTO_MIN_SEPARATION <- 0.7    # two groups at least 70% as far apart as usual
.AUTO_MIN_SAMPLES_PER_GROUP <- 2  # samples needed in each group

# Usual distance (log10) between where males and females sit with the
# built-in markers on raw counts, measured on public datasets of known sex
# (samples whose call agreed with the reported sex): RNA males around ratio
# 46 and females around 0.014; ATAC from fragment files; WGS from
# whole-genome samples; RNA with one marker class absent, from the usual
# male Y-gene and female XIST levels; ATAC without chrY, from human and
# mouse peak matrices (female_signal: human females about 20x males, mouse
# about 30x).
.USUAL_DISTANCE <- list(
  both = c(RNA = 3.5, ATAC = 3.8, WGS = 1.0),
  male_only = c(RNA = 1.9),
  female_only = c(RNA = 1.9, ATAC_human = 1.33, ATAC_mouse = 1.46)
)

.usualDistance <- function(modality, markers_used, species) {
  d <- .USUAL_DISTANCE[[markers_used]]
  key <- if (markers_used == "female_only" && modality == "ATAC") {
    paste0("ATAC_", if (!is.null(species) && species %in% c("human", "mouse")) species else "human")
  } else modality
  if (key %in% names(d)) unname(d[[key]]) else NA_real_
}

# Without built-in thresholds (normalized data or user-supplied markers) the
# scale is unknown, so two groups must be at least 10x apart, well separated
# relative to their spread, and differ in the expected direction: at least
# 10x more male signal in the high group and 10x more female signal in the
# low group (for each marker class present).
.AUTO_WITHOUT_DEFAULTS <- list(min_distance = 1, min_spread_ratio = 2, check_fold = 1)

# The built-in cutoffs for a single marker class, in CPM
.SINGLE_MARKER_CLASS_CUTOFFS_CPM <- list(
  male   = c(present = 10, absent = 1),   # present class male (female absent)
  female = c(present = 20, absent = 2)    # present class female (male absent)
)

.defaultThresholds <- function(markers_used, modality, species, default_male, default_female, pc) {
  if (markers_used == "both") return(c(male = default_male, female = default_female))
  if (markers_used == "male_only") {
    cut <- .SINGLE_MARKER_CLASS_CUTOFFS_CPM$male
    return(c(male = (cut[["present"]] + pc) / pc, female = (cut[["absent"]] + pc) / pc))
  }
  if (modality == "ATAC") {
    P <- .CHRX_ONLY[[if (!is.null(species) && species %in% names(.CHRX_ONLY)) species else "human"]]
    return(c(male = pc / (P$male_cutoff + pc), female = pc / (P$female_cutoff + pc)))
  }
  cut <- .SINGLE_MARKER_CLASS_CUTOFFS_CPM$female
  c(male = pc / (cut[["absent"]] + pc), female = pc / (cut[["present"]] + pc))
}

# Thresholds and levels in words, on the scale of the call
.fmt <- function(v) format(signif(v, 3), big.mark = ",", scientific = FALSE, trim = TRUE)

# A distance on the log10 scale as a fold change, e.g. 3.5 -> "3,200-fold"
.fmtFold <- function(d) paste0(format(signif(10^d, 2), big.mark = ",", scientific = FALSE, trim = TRUE), "-fold")

.describeThresholds <- function(markers_used, male_threshold, female_threshold, pc) {
  if (markers_used == "both") {
    return(sprintf("male if ratio > %s, female if ratio <= %s", .fmt(male_threshold), .fmt(female_threshold)))
  }
  if (markers_used == "male_only") {
    return(sprintf("male if male_signal > %s, female if male_signal <= %s",
                   .fmt(male_threshold * pc - pc), .fmt(female_threshold * pc - pc)))
  }
  sprintf("male if female_signal < %s, female if female_signal >= %s",
          .fmt(pc / male_threshold - pc), .fmt(pc / female_threshold - pc))
}

.describeLevel <- function(markers_used, log_ratio, pc) {
  r <- 10^log_ratio
  switch(markers_used,
         both = paste("ratio", .fmt(r)),
         male_only = paste("male_signal", .fmt(max(r * pc - pc, 0))),
         female_only = paste("female_signal", .fmt(max(pc / r - pc, 0))))
}

# What each kind of call rests on, for threshold_note
.markersUsedNote <- function(markers_used, modality, species) {
  switch(markers_used,
    both = "",
    male_only = "No female marker genes in the data, so calls use the male markers alone. ",
    female_only = if (modality == "ATAC") {
      ref <- .CHRX_ONLY[[if (!is.null(species) && species %in% names(.CHRX_ONLY)) species else "human"]]$reference
      paste0("No chrY features in the data, so calls use the female regions alone: female_signal is their ",
             "count per million counts on ", ref, ". ")
    } else {
      "No male marker genes in the data, so calls use the female markers alone. "
    })
}

# Splits sorted values (log10 scale) into a low and a high group at the point
# with the smallest within-group sum of squares. NULL with fewer than 2 values.
.splitTwoGroups <- function(x) {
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
  list(cut = xs[k], n_low = length(low), n_high = length(high),
       centre_low = stats::median(low), centre_high = stats::median(high),
       spread_low = .groupSpread(low), spread_high = .groupSpread(high))
}

# Robust spread (MAD, log10 units), at least 0.1; 0.15 for groups under 3
.groupSpread <- function(v) {
  if (length(v) < 3) return(0.15)
  max(stats::mad(v), 0.1)
}

# Chooses the thresholds (see the top of this file). Returns male_threshold,
# female_threshold, method and note. defaults: c(male, female) ratio
# thresholds; defaults_apply: whether they suit this input; no_defaults_why:
# the reason they do not (for the note).
.chooseThresholds <- function(male_signal, female_signal, reported_std, pc, defaults, defaults_apply,
                              usual_distance, markers_used, no_defaults_why = NULL, intro = "") {
  ratio <- (male_signal + pc) / (female_signal + pc)
  use <- is.finite(ratio) & (is.na(reported_std) | reported_std != "mixed")
  # A ratio of 0 (no male signal with pseudocount 0, e.g. a WGS female
  # without chrY reads) is kept, placed 10x below the smallest positive ratio
  # (or the female default, if lower) on the log scale
  positive <- ratio[use & ratio > 0]
  floor_ratio <- min(c(positive, defaults[["female"]])) / 10
  x <- log10(pmax(ratio[use], floor_ratio))
  lab <- reported_std[use]
  describe <- function(m, f) .describeThresholds(markers_used, m, f, pc)
  level <- function(v) .describeLevel(markers_used, v, pc)

  g <- if (length(x) >= 2 * .AUTO_MIN_SAMPLES_PER_GROUP) .splitTwoGroups(x) else NULL
  why <- NULL
  if (is.null(g)) {
    why <- sprintf("%d sample(s) with enough evidence are too few to look for a male and a female group (need %d)",
                   length(x), 2 * .AUTO_MIN_SAMPLES_PER_GROUP)
  } else {
    distance <- g$centre_high - g$centre_low
    if (min(g$n_low, g$n_high) < .AUTO_MIN_SAMPLES_PER_GROUP) {
      why <- sprintf("the samples do not split into two groups of at least %d", .AUTO_MIN_SAMPLES_PER_GROUP)
    } else if (defaults_apply && is.na(usual_distance)) {
      why <- "no usual separation of the sexes is known for this kind of input"
    } else if (defaults_apply) {
      need <- .AUTO_MIN_SEPARATION * usual_distance
      default_mid <- mean(log10(defaults))
      if (distance < need) {
        why <- sprintf(paste0("the samples do not split into two clearly separate groups (the best split is ",
                              "%s apart; %s needed, where males and females are usually %s apart)"),
                       .fmtFold(distance), .fmtFold(need), .fmtFold(usual_distance))
      } else if (!(g$centre_low < default_mid && g$centre_high > default_mid)) {
        why <- "the two groups in the data are not on either side of the default thresholds"
      }
    } else {
      P <- .AUTO_WITHOUT_DEFAULTS
      high <- x > g$cut
      ms <- male_signal[use] + pc
      fs <- female_signal[use] + pc
      male_ok <- markers_used == "female_only" ||
        log10(stats::median(ms[high]) / stats::median(ms[!high])) >= P$check_fold
      female_ok <- markers_used == "male_only" ||
        log10(stats::median(fs[!high]) / stats::median(fs[high])) >= P$check_fold
      if (distance < P$min_distance || distance < P$min_spread_ratio * (g$spread_low + g$spread_high)) {
        why <- paste0("the samples do not split into two clearly separate groups (centers at least 10x ",
                      "apart and well separated relative to their spread)")
      } else if (!(male_ok && female_ok)) {
        why <- paste0("the two groups in the data do not differ as males and females do (at least 10x more ",
                      "male signal in the high group and 10x more female signal in the low group)")
      }
    }
  }

  if (is.null(why)) {
    distance <- g$centre_high - g$centre_low
    mid <- (g$centre_low + g$centre_high) / 2
    h <- .AUTO_AMBIGUOUS_SHARE / 2 * distance
    mt <- 10^(mid + h)
    ft <- 10^(mid - h)
    note <- sprintf(paste0("%sThresholds auto-detected from the data: two groups, %d sample(s) around %s and %d ",
                           "around %s (%s apart%s). The thresholds sit in the middle of the gap, with ",
                           "the middle 30%% ambiguous: %s."),
                    intro, g$n_low, level(g$centre_low), g$n_high, level(g$centre_high), .fmtFold(distance),
                    if (defaults_apply && is.finite(usual_distance)) paste0("; usually ", .fmtFold(usual_distance)) else "",
                    describe(mt, ft))
    high <- x > g$cut
    n_lab <- sum(lab %in% c("M", "F"))
    agree <- sum(lab[high] %in% "M") + sum(lab[!high] %in% "F")
    if (n_lab > 0 && agree < 0.75 * n_lab) {
      warning("The samples split into a male and a female group, but only ", agree, " of ", n_lab,
              " samples with a reported sex fall in the matching group. The calls follow the data; ",
              "check the reported sex (see sex_mismatch).", call. = FALSE)
      note <- paste0(note, sprintf(" Only %d of %d samples with a reported sex fall in the matching group.",
                                   agree, n_lab))
    }
    return(list(male_threshold = mt, female_threshold = ft, method = "auto_detected", note = note))
  }
  if (defaults_apply) {
    return(list(male_threshold = defaults[["male"]], female_threshold = defaults[["female"]], method = "default",
                note = paste0(intro, "Default thresholds for the built-in markers: ",
                              describe(defaults[["male"]], defaults[["female"]]),
                              ". Not auto-detected: ", why, ".")))
  }
  list(male_threshold = NA_real_, female_threshold = NA_real_, method = "uncalibrated",
       note = paste0(intro, "No thresholds: ", no_defaults_why, ", so the default thresholds do not apply, and ",
                     why, ". No M/F calls."))
}

# Runs once on the full result table (single input or batch): chooses the
# thresholds, reclassifies with classifySex() (no re-extraction) and
# recomputes sex_mismatch. Manual thresholds are kept; only the depth check
# for a call that rests on a single marker class is applied.
.applyAutoThresholds <- function(results, auto_threshold, pseudocount, default_male, default_female,
                                 modality = "RNA", species = NULL, defaults_apply = TRUE, no_defaults_why = NULL,
                                 male_threshold = NULL, female_threshold = NULL, normalized = FALSE) {
  # Rows that failed extraction (batch mode's error column) are left out of
  # calibration and keep their NA ratio and call
  failed <- if ("error" %in% names(results)) !is.na(results$error) else rep(FALSE, nrow(results))
  chrX_only <- .isChrXOnly(results)[!failed]
  if (!auto_threshold && any(chrX_only)) {
    stop("This matrix has no chrY features, so sex is called from chrX alone and the thresholds are set ",
         "automatically. Leave male_threshold and female_threshold unset.", call. = FALSE)
  }
  if (any(chrX_only) && !all(chrX_only)) {
    stop("Some matrices have chrY features and some do not, so their calls cannot share thresholds. ",
         "Run the two kinds separately.", call. = FALSE)
  }
  chrX_only <- length(chrX_only) > 0 && all(chrX_only)

  # A whole marker class absent (single-sex RNA dataset with zero-count genes
  # dropped, or gene models without e.g. XIST): the call rests on the class
  # that is present. Such ratios are not comparable with those of samples
  # that have both classes, so the two cannot share thresholds.
  absent_by_row <- if ("absent_marker_class" %in% names(results)) results$absent_marker_class[!failed] else NULL
  absent <- unique(stats::na.omit(absent_by_row))
  mixed_classes <- length(absent) > 0 && !chrX_only && (length(absent) > 1 || anyNA(absent_by_row))
  if (mixed_classes) {
    what <- if (length(absent) > 1) {
      "some samples have no female marker genes and others have no male marker genes"
    } else {
      paste0(sum(!is.na(absent_by_row)), " of ", length(absent_by_row), " samples have no ", absent,
             " marker genes and the others have both classes")
    }
    stop("The samples cannot share thresholds: ", what, " (see the absent_marker_class column of ",
         "extractRNA() or extractRNABam()). Run the inputs with and without each marker class in separate ",
         "calls.", call. = FALSE)
  }
  markers_used <- if (chrX_only) "female_only" else if (length(absent) == 1) {
    if (absent == "female") "male_only" else "female_only"
  } else "both"
  class_absent <- markers_used != "both"
  if (!auto_threshold) {
    # With one marker class absent the ratio needs a pseudocount: reclassify
    # with 1, as in automatic mode
    if (class_absent && pseudocount <= 0) {
      warning("A marker class is absent and pseudocount is 0, so the ratio is undefined; ",
              "pseudocount 1 is used to classify on the ", setdiff(c("male", "female"), absent),
              "-associated signal alone.", call. = FALSE)
      pseudocount <- 1
      if (any(!failed)) {
        evidence_ok <- if ("evidence_ok" %in% names(results)) results$evidence_ok %in% TRUE else TRUE
        cls <- classifySex(results$male_signal, results$female_signal, pseudocount = pseudocount,
                           male_threshold = male_threshold, female_threshold = female_threshold,
                           evidence_ok = evidence_ok)
        results$ratio[!failed] <- cls$ratio[!failed]
        results$predicted_sex[!failed] <- cls$predicted_sex[!failed]
      }
    }
    note <- paste0(.markersUsedNote(markers_used, modality, species), "Thresholds set by the user: ",
                   .describeThresholds(markers_used, male_threshold, female_threshold, pseudocount), ".")
    # A call that rests on the absence of one class's signal still needs depth
    if (class_absent && !chrX_only) {
      gated <- .singleMarkerClassDepthGate(results, results$predicted_sex, absent, normalized = normalized)
      note <- paste0(note, .normalizedAbsenceNote(gated))
      results$predicted_sex <- as.vector(gated)
    }
    if (class_absent && "reported_sex" %in% names(results)) {
      results$sex_mismatch[!failed] <- .isSexMismatch(results$predicted_sex[!failed],
                                                      results$reported_sex[!failed])
    }
    return(list(results = results, male_threshold = NULL, female_threshold = NULL, method = "manual",
                note = note, markers_used = markers_used, pseudocount = pseudocount))
  }
  if (class_absent && pseudocount <= 0) {
    if (chrX_only) {
      warning("pseudocount 0 cannot be used when sex is called from chrX alone; pseudocount 1 is used.",
              call. = FALSE)
    } else {
      warning("A marker class is absent and pseudocount is 0, so the ratio is undefined; ",
              "pseudocount 1 is used to classify on the ", setdiff(c("male", "female"), absent),
              "-associated signal alone.", call. = FALSE)
    }
    pseudocount <- 1
  }

  evidence_ok_all <- if ("evidence_ok" %in% names(results)) results$evidence_ok %in% TRUE else rep(TRUE, nrow(results))
  # Rows without enough evidence are left out of the choice (their ratio is
  # too noisy) but reclassified; they stay insufficient_evidence
  use <- !failed & evidence_ok_all
  reported <- if ("reported_sex" %in% names(results)) results$reported_sex else NULL
  reported_std <- if (!is.null(reported)) .standardizeReportedSex(reported[use]) else rep(NA_character_, sum(use))

  defaults <- .defaultThresholds(markers_used, modality, species, default_male, default_female, pseudocount)
  calibrated <- .chooseThresholds(
    male_signal = results$male_signal[use], female_signal = results$female_signal[use],
    reported_std = reported_std, pc = pseudocount, defaults = defaults, defaults_apply = defaults_apply,
    usual_distance = .usualDistance(modality, markers_used, species), markers_used = markers_used,
    no_defaults_why = no_defaults_why, intro = .markersUsedNote(markers_used, modality, species)
  )
  uncalibrated <- calibrated$method == "uncalibrated"

  if (any(!failed)) {
    cls <- classifySex(
      male_signal = results$male_signal[!failed], female_signal = results$female_signal[!failed],
      pseudocount = pseudocount,
      male_threshold = if (uncalibrated) defaults[["male"]] else calibrated$male_threshold,
      female_threshold = if (uncalibrated) defaults[["female"]] else calibrated$female_threshold,
      evidence_ok = evidence_ok_all[!failed]
    )
    new_ratio <- results$ratio
    new_predicted <- results$predicted_sex
    new_ratio[!failed] <- cls$ratio
    new_predicted[!failed] <- cls$predicted_sex
    if (class_absent && !chrX_only && !uncalibrated) {
      gated <- .singleMarkerClassDepthGate(results, new_predicted, absent, normalized = normalized)
      calibrated$note <- paste0(calibrated$note, .normalizedAbsenceNote(gated))
      new_predicted <- as.vector(gated)
    }
    if (markers_used == "both" && modality == "RNA" && defaults_apply && !uncalibrated) {
      zf <- .noFemaleSignalMaleGate(results[!failed, , drop = FALSE], new_predicted[!failed])
      new_predicted[!failed] <- zf$predicted
      if (zf$n > 0) {
        calibrated$note <- paste0(calibrated$note, sprintf(
          paste0(" %d sample(s) with no female marker signal were called ambiguous rather than male: without ",
                 "female signal, a male call needs male_signal above %s CPM."),
          zf$n, .fmt(.SINGLE_MARKER_CLASS_CUTOFFS_CPM$male[["present"]])))
      }
    }
    if (markers_used == "both" && !uncalibrated) {
      bp <- .belowPseudocountGate(results[!failed, , drop = FALSE], new_predicted[!failed], pseudocount)
      new_predicted[!failed] <- bp$predicted
      if (bp$n > 0) {
        calibrated$note <- paste0(calibrated$note, sprintf(
          paste0(" %d sample(s) with male and female signal both below the pseudocount (%s) were called ",
                 "ambiguous: their ratio is set mainly by the pseudocount."), bp$n, .fmt(pseudocount)))
      }
      if (pseudocount < 1 && modality != "WGS") {
        n_low <- .lowSignalCalls(results[!failed, , drop = FALSE], new_predicted[!failed], 1)
        if (n_low > 0) {
          warning("pseudocount is ", .fmt(pseudocount), ": ", n_low, " sample(s) with male and female signal ",
                  "both below 1 were still called M or F. Their calls may rest on very little signal; check ",
                  "them, or use pseudocount 1.", call. = FALSE)
        }
      }
    }
    if (uncalibrated) {
      callable <- !failed & new_predicted %in% c("M", "F", "ambiguous")
      new_predicted[callable] <- "uncalibrated"
      if (any(callable)) {
        warning("The thresholds could not be set: ", no_defaults_why, ", so the default thresholds do not ",
                "apply, and the samples do not split into a clear male and a clear female group. ",
                sum(callable), " sample(s) are labeled 'uncalibrated' instead of M/F (ratio kept). Set ",
                "male_threshold/female_threshold by hand to call them.", call. = FALSE)
      }
    }
    results$ratio <- new_ratio
    results$predicted_sex <- new_predicted

    if (calibrated$method == "default") {
      called <- !failed & evidence_ok_all & new_predicted %in% c("M", "F", "ambiguous")
      n_amb <- sum(new_predicted[called] == "ambiguous")
      if (sum(called) >= 2 && n_amb > 0.5 * sum(called)) {
        warning("Most samples (", n_amb, " of ", sum(called), ") are ambiguous with the default thresholds: ",
                "they sit between typical male and female values. This can mean samples that hold cells of ",
                "both sexes, or data unlike what the defaults were set on; check the calls (and mixed_signal), ",
                "or set male_threshold/female_threshold by hand.", call. = FALSE)
      }
    }

    if (!is.null(reported)) {
      new_mismatch <- if ("sex_mismatch" %in% names(results)) results$sex_mismatch else rep(NA, nrow(results))
      new_mismatch[!failed] <- .isSexMismatch(new_predicted[!failed], reported[!failed])
      results$sex_mismatch <- new_mismatch
    }
  }

  list(results = results, male_threshold = calibrated$male_threshold,
       female_threshold = calibrated$female_threshold, method = calibrated$method,
       note = calibrated$note, markers_used = markers_used, species = species, pseudocount = pseudocount)
}

# Single marker class: depth needed for a call that rests on absence ---------------------------
#
# A call that rests on the absence of the present class's signal (F when
# the female markers are absent, M when the male markers are) needs enough
# depth for that signal to have shown: at the calling level (10 CPM male,
# 20 CPM female per gene), the measured marker genes together must expect
# >= 10 reads. Shallower samples become insufficient_evidence. Skipped
# when library_size or the measured-gene count is missing (e.g. a signal
# table without them). On normalized input library_size is not a read depth
# (each cell sums to a fixed total), so the depth of such a call cannot be
# checked and every such call becomes insufficient_evidence.
.SINGLE_MARKER_CLASS_MIN_EXPECTED_READS <- 10

.singleMarkerClassDepthGate <- function(results, predicted, absent, min_expected_reads = .SINGLE_MARKER_CLASS_MIN_EXPECTED_READS,
                                        normalized = FALSE) {
  absence_call <- if (absent == "female") "F" else "M"
  if (normalized) {
    hit <- !is.na(predicted) & predicted == absence_call
    predicted[hit] <- "insufficient_evidence"
    attr(predicted, "n_normalized_absence") <- sum(hit)
    return(predicted)
  }
  present <- setdiff(c("male", "female"), absent)
  n_col <- paste0("n_", present, "_genes_measured")
  if (!all(c("library_size", n_col) %in% names(results))) return(predicted)
  expected <- results$library_size / 1e6 * .SINGLE_MARKER_CLASS_CUTOFFS_CPM[[present]][["present"]] * results[[n_col]]
  shallow <- !is.na(predicted) & predicted == absence_call & !is.na(expected) &
    expected < min_expected_reads
  predicted[shallow] <- "insufficient_evidence"
  predicted
}

# Note for the threshold_note when calls were set to insufficient_evidence by
# the gate above on normalized input ("" otherwise)
.normalizedAbsenceNote <- function(predicted) {
  n <- attr(predicted, "n_normalized_absence")
  if (is.null(n) || n == 0) return("")
  sprintf(paste0(" %d call(s) that rest on the absent marker class were set to insufficient_evidence: on ",
                 "normalized input their depth cannot be checked."), n)
}

# No female signal although the female markers are measured ---------------------------
#
# With both marker classes in the data, a sample with zero female signal has
# ratio = male_signal + 1 (pseudocount 1), so the RNA default male threshold
# (ratio > 2) would call it male from just over 1 CPM of male signal. Female
# samples can read a few CPM on the Y genes from their X-chromosome copies,
# and a sample whose female genes read zero says nothing about the female
# side. Such a sample is called male only when its male signal reaches the
# cutoff used when the female markers are absent (10 CPM); below that an M
# call becomes "ambiguous". Applied to RNA with the built-in markers on raw
# counts (default or auto-detected thresholds), not to thresholds set by hand.
.noFemaleSignalMaleGate <- function(results, predicted) {
  measured <- if ("n_female_genes_measured" %in% names(results)) {
    !is.na(results$n_female_genes_measured) & results$n_female_genes_measured > 0
  } else rep(TRUE, nrow(results))
  low <- !is.na(predicted) & predicted == "M" & measured &
    !is.na(results$female_signal) & results$female_signal == 0 &
    !is.na(results$male_signal) & results$male_signal <= .SINGLE_MARKER_CLASS_CUTOFFS_CPM$male[["present"]]
  predicted[low] <- "ambiguous"
  list(predicted = predicted, n = sum(low))
}

# Both signals below the pseudocount ---------------------------
#
# With male and female signal both below the pseudocount, the ratio lies
# between 0.5 and 2 whatever the data, so it says little about sex. Default
# thresholds already call such samples ambiguous, but auto-detected ones can
# fall in that range. An M or F call of such a sample becomes "ambiguous".
# Applied with both marker classes and default or auto-detected thresholds,
# not to thresholds set by hand.
.lowSignalCalls <- function(results, predicted, level) {
  sum(!is.na(predicted) & predicted %in% c("M", "F") &
        !is.na(results$male_signal) & results$male_signal < level &
        !is.na(results$female_signal) & results$female_signal < level)
}

.belowPseudocountGate <- function(results, predicted, pc) {
  low <- !is.na(predicted) & predicted %in% c("M", "F") &
    !is.na(results$male_signal) & results$male_signal < pc &
    !is.na(results$female_signal) & results$female_signal < pc
  predicted[low] <- "ambiguous"
  list(predicted = predicted, n = sum(low))
}

# ATAC matrix without chrY (see extractATACMatrix()) ---------------------------
.isChrXOnly <- function(results) {
  if (!all(c("autosomal_reference_counts", "absent_marker_class") %in% names(results))) return(rep(FALSE, nrow(results)))
  !is.na(results$autosomal_reference_counts) & results$absent_marker_class %in% "male"
}

# Both sexes' signal in one sample ---------------------------
#
# mixed_signal is TRUE when the male signal and the female signal are both at
# least a share of their usual level in males and in females, so the sample
# carries both: e.g. a sample pooled from more than one donor, ambient
# RNA or DNA from other samples, a tumor, or a sex-chromosome variant such
# as XXY. The call is not changed. Only for the built-in markers on raw
# counts with both marker classes. Usual levels (medians in samples of known
# sex whose call agreed with it, measured on public datasets): RNA mean CPM
# of the marker genes (human and mouse); ATAC marker counts per million
# counts on the reference chromosome (human chr21), which applies to any
# ATAC input that measures autosomal_reference_counts (fragment files, BAM
# files, ATAC objects and peak matrices). Not given when the called males or
# females of the input sit more than 10x above the usual level (the levels
# cannot be compared). The share is set above the other sex's background:
# RNA Y genes in females stay below 5% of the male level (99th percentile),
# ATAC female regions in males below 17% of the female level (95th
# percentile).
.MIXED_SIGNAL_SHARE <- c(RNA = 0.10, ATAC = 0.25)
.MIXED_SIGNAL_USUAL_LEVELS <- list(
  RNA = list(human = c(male = 80, female = 91), mouse = c(male = 98, female = 596)),
  ATAC = list(human = c(male = 8593, female = 15505))
)

.mixedSignal <- function(results, modality, species, markers_used) {
  L <- .MIXED_SIGNAL_USUAL_LEVELS[[modality]]
  if (is.null(L) || is.null(species) || is.null(L[[species]]) || !identical(markers_used, "both")) return(NULL)
  usual <- L[[species]]
  m <- results$male_signal
  f <- results$female_signal
  if (modality == "ATAC") {
    if (!"autosomal_reference_counts" %in% names(results)) return(NULL)
    ref <- results$autosomal_reference_counts
    m <- ifelse(ref > 0, 1e6 * m / ref, NA_real_)
    f <- ifelse(ref > 0, 1e6 * f / ref, NA_real_)
  }
  ok <- if ("evidence_ok" %in% names(results)) results$evidence_ok %in% TRUE else rep(TRUE, nrow(results))
  # Levels far above the usual ones (e.g. an object that holds only the marker
  # genes, so CPM is computed over them alone) cannot be compared: no flag
  own_m <- stats::median(m[ok & results$predicted_sex %in% "M"])
  own_f <- stats::median(f[ok & results$predicted_sex %in% "F"])
  if (isTRUE(own_m > 10 * usual[["male"]]) || isTRUE(own_f > 10 * usual[["female"]])) return(NULL)
  share <- .MIXED_SIGNAL_SHARE[[modality]]
  flag <- m >= share * usual[["male"]] & f >= share * usual[["female"]]
  flag[!ok] <- NA
  flag
}

# Adds the mixed_signal column (after the call) and warns about flagged samples
.addMixedSignal <- function(results, modality, species, markers_used) {
  flag <- .mixedSignal(results, modality, species, markers_used)
  if (is.null(flag)) return(results)
  after <- if ("sex_mismatch" %in% names(results)) "sex_mismatch" else "predicted_sex"
  results <- tibble::add_column(tibble::as_tibble(results), mixed_signal = flag, .after = after)
  n <- sum(flag %in% TRUE)
  if (n > 0) {
    assessed <- sum(!is.na(flag))
    share <- paste0(100 * .MIXED_SIGNAL_SHARE[[modality]], "%")
    examples <- utils::head(results$sample[flag %in% TRUE], 5)
    cause <- if (n > 0.5 * assessed && assessed >= 4) {
      paste0("This affects most samples, which points to a cause shared by the whole dataset, such as ",
             "ambient RNA or DNA from other samples processed together. ")
    } else {
      paste0("Possible causes: a sample pooled from more than one donor, ambient RNA or DNA from other ",
             "samples, a tumor, or a sex-chromosome variant such as XXY. ")
    }
    warning(n, " of ", assessed, " sample(s) carry both male and female marker signal, each at least ", share,
            " of its usual level (see mixed_signal; e.g. ", paste(examples, collapse = ", "),
            if (n > 5) ", ..." else "", "). ", cause, "Their calls are unchanged.", call. = FALSE)
  }
  results
}
