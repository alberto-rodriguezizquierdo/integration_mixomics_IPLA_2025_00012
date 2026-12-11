## =====================================================================================================
## stats-diablo.R  --  STATS layer, DIABLO branch
## Error and AUROC metrics from mixOmics objects (perf.sgccda / block.splsda).
## WARNING (audit Phase I, A and B):
##  * get_diablo_error() returns the GLOBAL error rate ($error.rate[[block]]), NOT the BER. Kept for traceability.
##  * extract_diablo_ber() is the correct BER extraction (weighted vote and per block); it replaces the NA of the original HTML.
##  * compute_diablo_roc_auc() uses the scores of the FITTED model (final.diablo$variates) => APPARENT (training) AUROC,
##    and forces max(auc, 1-auc). It is NOT an independent validation. Validated AUROC is computed in stats-cv-bootstrap.R.
## =====================================================================================================
suppressMessages({ library(tidyverse); library(mixOmics) })

## ---- global error per block (original Rmd; NOT the BER) -------------------------------------------------------
## >>> VERBATIM from report_2026_00018_spearman_corr.Rmd L660-685 (code unmodified; comments in English) >>>
get_diablo_error <- function(perf_obj, block, comp, dist = "centroids.dist") {
  
  x <- perf_obj$error.rate[[block]]
  
  if (is.null(x)) {
    return(NA_real_)
  }
  
  # Matrix/data.frame: components x distances
  if (is.matrix(x) || is.data.frame(x)) {
    x <- as.data.frame(x)
    
    if (dist %in% colnames(x)) {
      return(as.numeric(x[comp, dist]))
    } else {
      return(as.numeric(x[comp, 1]))
    }
  }
  
  # Numeric vector
  if (is.numeric(x) && is.null(dim(x))) {
    return(as.numeric(x[comp]))
  }
  
  return(NA_real_)
}
## <<< end verbatim <<<

## ---- correct BER from perf.sgccda (BERfix) -----------------------------------------------------------------
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/diablo_ber_helpers.R L1-33 (code unmodified; comments in English) >>>
# Correct extraction of BER from a DIABLO (perf.sgccda) object.
# Verified structure (mixOmics 6.37.0, object class perf.sgccda.mthd):
#   $error.rate[[block]]                  matrix [comp x dist]  -> OVERALL error rate (not BER)
#   $error.rate.per.class[[block]][[dist]] matrix [class x comp] -> per-class error; BER = mean over classes
#   $error.rate.sd / .per.class.sd        same layout, SD across nrepeat repeats
#   $WeightedVote.error.rate[[dist]]      matrix, rows CA, NP, Overall.ER, Overall.BER; cols comp
#   $WeightedVote.error.rate.sd[[dist]]   same layout, SD across repeats
# There is NO $error.rate$BER or $error.rate$overall in perf.sgccda.
extract_diablo_ber <- function(perf_obj, comp, dist = "centroids.dist") {
  stopifnot(inherits(perf_obj, "perf.sgccda.mthd") || !is.null(perf_obj$WeightedVote.error.rate))
  cn <- paste0("comp", comp)
  wv    <- perf_obj$WeightedVote.error.rate[[dist]]
  wv_sd <- perf_obj$WeightedVote.error.rate.sd[[dist]]
  stopifnot(!is.null(wv), all(c("Overall.ER", "Overall.BER") %in% rownames(wv)), cn %in% colnames(wv))
  blocks <- names(perf_obj$error.rate.per.class)
  per_block <- do.call(rbind, lapply(blocks, function(b) {
    pc    <- perf_obj$error.rate.per.class[[b]][[dist]]
    pc_sd <- perf_obj$error.rate.per.class.sd[[b]][[dist]]
    stopifnot(!is.null(pc), cn %in% colnames(pc))
    data.frame(block = b,
               BER = mean(pc[, cn]),                   # mean of per-class errors
               ER  = perf_obj$error.rate[[b]][cn, dist],
               ER_sd = perf_obj$error.rate.sd[[b]][cn, dist],
               stringsAsFactors = FALSE)
  }))
  list(integrated_BER    = wv["Overall.BER", cn],
       integrated_BER_sd = wv_sd["Overall.BER", cn],
       integrated_ER     = wv["Overall.ER", cn],
       integrated_ER_sd  = wv_sd["Overall.ER", cn],
       per_class         = wv[setdiff(rownames(wv), c("Overall.ER", "Overall.BER")), cn],
       per_block         = per_block,
       comp = comp, dist = dist)
}
## <<< end verbatim <<<

## ---- apparent (training) AUROC of the fitted model -------------------------------------------------------------
## >>> VERBATIM from R/plot_functions.R L2809-2883 (code unmodified; comments in English) >>>
compute_diablo_roc_auc <- function(final.diablo,
                                   Y,
                                   blocks = c("metagenomics", "metabolomics"),
                                   roc.comp = c(1, 2),
                                   positive_class = NULL) {
  
  Y <- as.factor(Y)
  
  if (nlevels(Y) != 2) {
    stop("AUROC calculation requires exactly two classes.")
  }
  
  if (is.null(positive_class)) {
    positive_class <- levels(Y)[2]
  }
  
  compute_single_roc <- function(scores, Y, positive_class) {
    
    y_bin <- ifelse(Y == positive_class, 1, 0)
    
    ord <- order(scores, decreasing = TRUE)
    y_ord <- y_bin[ord]
    
    P <- sum(y_ord == 1)
    N <- sum(y_ord == 0)
    
    tpr <- c(0, cumsum(y_ord == 1) / P, 1)
    fpr <- c(0, cumsum(y_ord == 0) / N, 1)
    
    auc_raw <- sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)
    auc <- max(auc_raw, 1 - auc_raw)
    
    tibble::tibble(
      FPR = fpr,
      TPR = tpr,
      AUROC = auc,
      AUROC_raw = auc_raw,
      Positive_class = positive_class
    )
  }
  
  roc_list <- list()
  
  for (block_name in blocks) {
    for (cc in roc.comp) {
      
      scores <- final.diablo$variates[[block_name]][, cc]
      
      roc_list[[paste(block_name, cc, sep = "_")]] <- compute_single_roc(
        scores = scores,
        Y = Y,
        positive_class = positive_class
      ) %>%
        dplyr::mutate(
          Block = block_name,
          Component = cc
        )
    }
  }
  
  roc_df <- dplyr::bind_rows(roc_list)
  
  auc_tbl <- roc_df %>%
    dplyr::group_by(Block, Component, Positive_class) %>%
    dplyr::summarise(
      AUROC = unique(AUROC),
      AUROC_raw = unique(AUROC_raw),
      .groups = "drop"
    )
  
  return(list(
    roc = roc_df,
    auc = auc_tbl
  ))
}
## <<< end verbatim <<<

## ---- NEW: BER/ER table per component and block from perf() -----------------------------------------------------
diablo_ber_table <- function(perf_obj, comps = seq_len(ncol(perf_obj$WeightedVote.error.rate[["centroids.dist"]])), dist = "centroids.dist") {
  dplyr::bind_rows(lapply(comps, function(cc) {
    e <- extract_diablo_ber(perf_obj, cc, dist)
    dplyr::bind_rows(
      tibble::tibble(comp = cc, block = "integrated (weighted vote)", BER = e$integrated_BER, BER_sd = e$integrated_BER_sd,
                     ER = e$integrated_ER, ER_sd = e$integrated_ER_sd),
      tibble::tibble(comp = cc, block = e$per_block$block, BER = e$per_block$BER, BER_sd = NA_real_, ER = e$per_block$ER, ER_sd = e$per_block$ER_sd))
  }))
}
