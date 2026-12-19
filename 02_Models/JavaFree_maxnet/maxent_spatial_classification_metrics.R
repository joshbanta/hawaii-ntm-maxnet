# =============================================================================
# PRESENCE–BACKGROUND CLASSIFICATION DIAGNOSTICS
# Maxent-style maximum sensitivity plus specificity threshold, selected on
# TRAINING data and applied unchanged to the withheld TEST block.
# The original script used strictly predicted_cloglog > threshold.
# Sampled background is NOT observed absence, so interpret TSS/Kappa as
# presence-background discrimination statistics.
# =============================================================================

maxent_pb_threshold_training <- function(train_occ, train_bg) {
  pos <- as.numeric(train_occ); neg <- as.numeric(train_bg)
  if (!length(pos) || !length(neg) || any(!is.finite(pos)) ||
      any(!is.finite(neg))) stop("Cannot select training threshold with invalid predictions")
  scores <- c(pos, neg)
  group <- c(rep(1, length(pos)), rep(0, length(neg)))
  ii <- order(scores, decreasing = TRUE)
  scores <- scores[ii]; group <- group[ii]
  stopat <- cumsum(rle(scores)$lengths)
  distinct <- scores[stopat]
  tp <- cumsum(group)[stopat]
  fp <- stopat - tp
  tss <- c(0, tp / length(pos) - fp / length(neg))
  # Candidate zero predicts no presences; all subsequent candidates classify
  # a complete tied score group as presence, matching a strict > cutoff.
  eps <- max(.Machine$double.eps, max(abs(scores)) * .Machine$double.eps)
  cutoffs <- c(distinct[1],
               if (length(distinct) > 1)
                 (distinct[-length(distinct)] / 2 + distinct[-1] / 2)
               else numeric(0),
               distinct[length(distinct)] - eps)
  # Choose the highest threshold if several attain the same maximum TSS.
  best <- which(tss >= max(tss) - 1e-12)[1]
  list(threshold = cutoffs[best], training_tss = tss[best],
       selection = "max_training_sensitivity_plus_background_specificity",
       decision = "predicted_cloglog > threshold")
}

maxent_pb_apply_threshold <- function(test_occ, test_bg, threshold) {
  p <- as.numeric(test_occ); b <- as.numeric(test_bg)
  p <- p[is.finite(p)]
  b <- b[is.finite(b)]
  if (!length(p) || !length(b) || !is.finite(threshold)) {
    return(data.frame(CORR = NA_real_, COR = NA_real_, Kappa = NA_real_,
      TSS = NA_real_, sensitivity_test = NA_real_,
      specificity_background_test = NA_real_, TP_test = NA_integer_,
      FN_test = NA_integer_, FP_background_test = NA_integer_,
      TN_background_test = NA_integer_))
  }
  tp <- sum(p > threshold); fn <- length(p) - tp
  fp <- sum(b > threshold); tn <- length(b) - fp
  sens <- tp / length(p); spec <- tn / length(b)
  n <- tp + fn + fp + tn
  observed <- (tp + tn) / n
  expected <- ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / (n * n)
  kap <- if ((1 - expected) > 1e-12) (observed - expected)/(1 - expected) else NA_real_
  z <- c(p, b); lab <- c(rep(1, length(p)), rep(0, length(b)))
  corr <- if (length(unique(z)) > 1) stats::cor(lab, z) else NA_real_
  data.frame(CORR = corr, COR = corr, Kappa = kap,
    TSS = sens + spec - 1, sensitivity_test = sens,
    specificity_background_test = spec, TP_test = tp, FN_test = fn,
    FP_background_test = fp, TN_background_test = tn,
    stringsAsFactors = FALSE)
}

maxent_pb_fold_metrics <- function(p_train, b_train, p_test, b_test) {
  selection <- maxent_pb_threshold_training(p_train, b_train)
  classification <- maxent_pb_apply_threshold(p_test, b_test, selection$threshold)
  cbind(data.frame(threshold_training_max_sensitivity_specificity = selection$threshold,
                   training_max_TSS = selection$training_tss,
                   threshold_selection = selection$selection,
                   threshold_decision = selection$decision,
                   stringsAsFactors = FALSE), classification)
}

# Historical Maxent threshold diagnostic: optimize on TEST predictions.
# This is intentionally separate from the independently validated statistics.
maxent_pb_test_threshold_diagnostic <- function(test_occ, test_bg) {
  test_occ <- as.numeric(test_occ); test_occ <- test_occ[is.finite(test_occ)]
  test_bg <- as.numeric(test_bg); test_bg <- test_bg[is.finite(test_bg)]
  if (!length(test_occ) || !length(test_bg)) return(data.frame(
    threshold_test_max_sensitivity_specificity=NA_real_,
    TSS_optimized_on_test=NA_real_, Kappa_optimized_on_test=NA_real_,
    sensitivity_optimized_on_test=NA_real_,
    background_specificity_optimized_on_test=NA_real_,
    interpretation="unavailable_unrepresented_test_categories",
    stringsAsFactors=FALSE))
  selected <- maxent_pb_threshold_training(test_occ, test_bg)
  result <- maxent_pb_apply_threshold(test_occ, test_bg, selected$threshold)
  data.frame(
    threshold_test_max_sensitivity_specificity = selected$threshold,
    TSS_optimized_on_test = result$TSS,
    Kappa_optimized_on_test = result$Kappa,
    sensitivity_optimized_on_test = result$sensitivity_test,
    background_specificity_optimized_on_test = result$specificity_background_test,
    interpretation = "diagnostic_only_not_independent_test_performance",
    stringsAsFactors = FALSE
  )
}
