## =====================================================================================================
## stats-cv-bootstrap.R  --  STATS layer, validation and resampling
## Out-of-fold metrics (BER, error, sensitivity, specificity, AUROC), uncertainty (variability across CV repeats and
## stratified bootstrap of PARTICIPANTS: repeated predictions of the same sample are NOT treated as independent),
## paired comparisons (same partitions and same resamples), permutation P and set overlap (Jaccard).
## Origin: 02_diablo_nested_cv.R (L93-102), 03_model_comparison.R (L19-27 and summary computation), 03c/03 (permutation P).
## =====================================================================================================
suppressMessages({ library(tidyverse) })
if (!exists("SEED")) SEED <- 123L

## ---- rank-based AUROC (orientation fixed a priori: no max(auc, 1-auc)) and metrics per prediction -----------------------------
## auc_rank, metrics_from   (VERBATIM)
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/02_diablo_nested_cv.R L93-102 (code unmodified; comments in English) >>>
## ---- metrics ------------------------------------------------------------------------------------------------
auc_rank <- function(score, y_case) {            # y_case logical; P(score_case > score_control) + 0.5 ties  (orientation fixed a priori)
  n1 <- sum(y_case); n0 <- sum(!y_case); if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score); (sum(r[y_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
metrics_from <- function(label, score, Y, pos = CV$pos) {
  neg <- setdiff(levels(Y), pos); case <- Y == pos
  sens <- mean(label[case] == pos); spec <- mean(label[!case] == neg)
  c(BER = 1 - (sens + spec) / 2, error = mean(label != as.character(Y)), sens = sens, spec = spec, AUROC = auc_rank(score, case))
}
## <<< end verbatim <<<

## ---- R x n matrices of labels/scores from a nestedcv_*.rds object (03_model_comparison.R getmats, without globals) -----------
## VERBATIM except that 'IN'/'mode' are replaced by the argument 'file'.
cv_pred_matrices <- function(file, pred_col = "score", label_col = "label") {
  if (!file.exists(file)) return(NULL)
  o <- readRDS(file); pr <- o$pred; smp <- o$samples; Y <- o$Y[smp]
  L <- S <- matrix(NA, o$R, length(smp), dimnames = list(NULL, smp))
  for (r in seq_len(o$R)) { d <- pr[pr$rep == r, ]; L[r, d$sample] <- d[[label_col]]; S[r, d$sample] <- d[[pred_col]] }
  stopifnot(!anyNA(L), !anyNA(S)); list(L = L, S = S, Y = Y, R = o$R)
}
## met_rep, boot_idx   (VERBATIM 03_model_comparison.R L26-28)
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/03_model_comparison.R L26-28 (code unmodified; comments in English) >>>
met_rep <- function(L, S, Y, cols = seq_len(ncol(L))) t(sapply(seq_len(nrow(L)), function(r) metrics_from(L[r, cols], S[r, cols], Y[cols])))
boot_idx <- function(Y, B, seed = SEED + 99L) { set.seed(seed); ca <- which(Y == CV$pos); np <- which(Y != CV$pos)
  lapply(seq_len(B), function(b) c(sample(ca, replace = TRUE), sample(np, replace = TRUE))) }
## <<< end verbatim <<<

## ---- NEW: model summary: mean over repeats, sd across repeats, participant-level bootstrap CI ------------------------------
cv_summarise_model <- function(M, NB = 2000L, seed = SEED + 99L) {
  mr <- met_rep(M$L, M$S, M$Y); bi <- boot_idx(M$Y, NB, seed)
  bm <- t(sapply(bi, function(ix) { Yb <- M$Y[ix]; colMeans(t(sapply(seq_len(M$R), function(r) metrics_from(M$L[r, ix], M$S[r, ix], factor(as.character(Yb), levels = levels(M$Y)))))) }))
  est <- colMeans(mr)
  list(per_rep = mr, boot = bm,
       summary = tibble::tibble(metric = colnames(mr), mean = unname(est), sd_repeats = apply(mr, 2, sd),
                                boot_lo = apply(bm, 2, quantile, 0.025, na.rm = TRUE), boot_hi = apply(bm, 2, quantile, 0.975, na.rm = TRUE)))
}

## ---- NEW: paired comparison A - B (same bootstrap resamples and same partitions) --------------------------------------
cv_paired_comparison <- function(sumA, sumB, metric = c("BER", "AUROC")) {
  dplyr::bind_rows(lapply(metric, function(m) {
    d <- sumA$boot[, m] - sumB$boot[, m]; pr <- sumA$per_rep[, m] - sumB$per_rep[, m]
    tibble::tibble(metric = m, diff_A_minus_B = mean(pr), boot_lo = quantile(d, .025), boot_hi = quantile(d, .975),
                   p_boot_two_sided = min(1, 2 * min(mean(d <= 0), mean(d >= 0))), prop_repeats_A_better = mean(if (m == "BER") pr < 0 else pr > 0))
  }))
}

## ---- NEW: one-sided permutation P with the same statistic in observed and null ---------------------------------------------
## AUROC: P(null >= obs); BER: P(null <= obs); correction (1 + k)/(B + 1).
perm_pvalue <- function(null, obs, higher_is_better = TRUE) {
  k <- if (higher_is_better) sum(null >= obs) else sum(null <= obs); (1 + k) / (length(null) + 1)
}

## ---- NEW: Jaccard between two sets (consolidates jac()/jaccard() of 35, 35b, 06, 57, 58) -------------------------------------
jaccard <- function(a, b) { u <- length(union(a, b)); if (u == 0) NA_real_ else length(intersect(a, b)) / u }
