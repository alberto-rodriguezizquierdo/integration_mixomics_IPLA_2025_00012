## =====================================================================================================
## analysis-cv-bootstrap.R  --  ANALYSIS layer, validation and resampling
## (1) Nested CV of DIABLO and single-omic comparators (shared partitions, preprocessing inside the fold),
## (2) label permutation repeating the WHOLE procedure, (3) stability of variable selection,
## (4) stratified bootstrap of the group-specific Spearman networks (edges, nodes, network contrast, thresholds, leave-one-out).
## Requires: analysis-diablo.R (preprocessing, design_matrix, get_raw_matrices), analysis-spearman.R (net_from, node_metrics, net_summary).
## CV results must NOT be presented as independent validation across family and genus (same sequencing run).
## =====================================================================================================
suppressMessages({ library(tidyverse); library(mixOmics); library(parallel); library(BiocParallel); library(igraph) })
if (!exists("SEED")) SEED <- 123L

## ---- (1) nested CV: settings and functions (02_diablo_nested_cv.R) ----------------------------------------------
## CV (L11-12): 5 stratified outer folds, keepX grid {5,10,15,25}, ncomp 2, centroid, design 0.3, case class = CA
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/02_diablo_nested_cv.R L11-12 (code unmodified; comments in English) >>>
CV <- list(outer_folds = 5L, inner_folds = 5L, grid = c(5, 10, 15, 25), ncomp = 2L, dist = "centroids.dist", design = 0.3,
           pos = "CA")  # 'pos' = class treated as the case for sensitivity and for the score used in AUROC
## <<< end verbatim <<<
## make_partitions, grid_for, oriented_loading, fit_predict_fold, run_nested_cv
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/02_diablo_nested_cv.R L14-91 (code unmodified; comments in English) >>>
## ---- partitions: generated once, shared by all models/levels ------------------------------------------
make_partitions <- function(Y, R, K = CV$outer_folds, seed = SEED) {
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  lapply(seq_len(R), function(r) {
    fold <- integer(length(Y)); names(fold) <- names(Y)
    for (cl in levels(Y)) { idx <- which(Y == cl); fold[idx] <- sample(rep_len(seq_len(K), length(idx))) }
    fold
  })
}

grid_for <- function(p) { g <- CV$grid[CV$grid <= p]; if (length(g) == 0) g <- p; unique(g) }

## Component signs are arbitrary between fits: orient each component so that CA has the higher mean TRAINING score
oriented_loading <- function(load, variate, Ytr) {
  sg <- sign(mean(variate[Ytr == CV$pos]) - mean(variate[Ytr != CV$pos])); if (sg == 0) sg <- 1
  l <- load * sg; l[l != 0]
}

## ---- one outer fold -----------------------------------------------------------------------------------
fit_predict_fold <- function(model, raw, Y, train, test, inner_nrepeat, seed) {
  set.seed(seed)
  ppm <- learn_mgx_preproc(raw$R[train, , drop = FALSE]); ppe <- learn_metabo_preproc(raw$M[train, , drop = FALSE])
  Xtr <- list(metagenomics = apply_mgx_preproc(ppm, raw$R[train, , drop = FALSE]), metabolomics = apply_metabo_preproc(ppe, raw$M[train, , drop = FALSE]))
  Xte <- list(metagenomics = apply_mgx_preproc(ppm, raw$R[test, , drop = FALSE]),  metabolomics = apply_metabo_preproc(ppe, raw$M[test, , drop = FALSE]))
  Ytr <- droplevels(Y[train]); stopifnot(nlevels(Ytr) == 2)
  tune_ok <- TRUE; spb <- SerialParam()
  if (model == "diablo") {
    gl <- list(metagenomics = grid_for(ncol(Xtr$metagenomics)), metabolomics = grid_for(ncol(Xtr$metabolomics)))
    D <- design_matrix(CV$design)
    tn <- tryCatch(suppressWarnings(suppressMessages(capture.output(r <- tune.block.splsda(X = Xtr, Y = Ytr, ncomp = CV$ncomp, test.keepX = gl, design = D,
            validation = "Mfold", folds = CV$inner_folds, nrepeat = inner_nrepeat, dist = CV$dist, BPPARAM = spb, progressBar = FALSE, seed = seed)))) , error = function(e) e)
    if (inherits(tn, "error")) stop("tune.block.splsda failed: ", conditionMessage(tn))
    keepX <- r$choice.keepX; msg <- ""
    fit <- block.splsda(X = Xtr, Y = Ytr, ncomp = CV$ncomp, keepX = keepX, design = D)
    pr <- suppressWarnings(predict(fit, newdata = Xte, dist = CV$dist))
    nc <- CV$ncomp
    lab <- pr$WeightedVote[[CV$dist]][, nc]; sc_w <- pr$WeightedPredict[, CV$pos, nc]; sc_a <- pr$AveragedPredict[, CV$pos, nc]
    lab1 <- pr$WeightedVote[[CV$dist]][, 1]; sc_w1 <- pr$WeightedPredict[, CV$pos, 1]
    blk <- lapply(names(Xte), function(b) list(lab = pr$class[[CV$dist]][[b]][, nc] , sc = pr$predict[[b]][, CV$pos, nc])) ; names(blk) <- names(Xte)
    sel <- lapply(names(Xtr), function(b) lapply(seq_len(nc), function(cc) oriented_loading(fit$loadings[[b]][, cc], fit$variates[[b]][, cc], Ytr))); names(sel) <- names(Xtr)
    out <- list(pred = data.frame(sample = rownames(Xte$metagenomics), label = as.character(lab), score = as.numeric(sc_w), score_avg = as.numeric(sc_a),
                label_c1 = as.character(lab1), score_c1 = as.numeric(sc_w1),
                label_mgx = as.character(blk$metagenomics$lab), score_mgx = as.numeric(blk$metagenomics$sc),
                label_meta = as.character(blk$metabolomics$lab), score_meta = as.numeric(blk$metabolomics$sc), stringsAsFactors = FALSE),
                keepX = keepX, selected = sel, tune_ok = tune_ok, msg = msg)
  } else {
    blk <- if (model == "mgx") "metagenomics" else "metabolomics"
    Xb <- Xtr[[blk]]; g <- grid_for(ncol(Xb))
    tn <- tryCatch(suppressWarnings(suppressMessages(capture.output(r <- tune.splsda(X = Xb, Y = Ytr, ncomp = CV$ncomp, test.keepX = g, validation = "Mfold",
            folds = CV$inner_folds, nrepeat = inner_nrepeat, dist = CV$dist, measure = "BER", BPPARAM = spb, progressBar = FALSE, seed = seed)))), error = function(e) e)
    if (inherits(tn, "error")) stop("tune.splsda failed: ", conditionMessage(tn))
    keepX <- r$choice.keepX; msg <- ""
    fit <- splsda(X = Xb, Y = Ytr, ncomp = CV$ncomp, keepX = keepX)
    pr <- suppressWarnings(predict(fit, newdata = Xte[[blk]], dist = CV$dist)); nc <- CV$ncomp
    sel <- list(lapply(seq_len(nc), function(cc) oriented_loading(fit$loadings$X[, cc], fit$variates$X[, cc], Ytr))); names(sel) <- blk
    out <- list(pred = data.frame(sample = rownames(Xte[[blk]]), label = as.character(pr$class[[CV$dist]][, nc]), score = as.numeric(pr$predict[, CV$pos, nc]),
                score_avg = NA_real_, label_c1 = as.character(pr$class[[CV$dist]][, 1]), score_c1 = as.numeric(pr$predict[, CV$pos, 1]),
                label_mgx = NA_character_, score_mgx = NA_real_, label_meta = NA_character_, score_meta = NA_real_, stringsAsFactors = FALSE),
                keepX = keepX, selected = sel, tune_ok = tune_ok, msg = msg)
  }
  out$n_features <- c(mgx = ncol(Xtr$metagenomics), meta = ncol(Xtr$metabolomics))
  out
}

## ---- run all (repeat x fold) tasks in parallel ----------------------------------------------------------
run_nested_cv <- function(model, raw, Y, parts, inner_nrepeat, cores = 18, seed0 = SEED) {
  tasks <- expand.grid(rep = seq_along(parts), fold = seq_len(CV$outer_folds))
  res <- mclapply(seq_len(nrow(tasks)), function(i) {
    r <- tasks$rep[i]; f <- tasks$fold[i]; fo <- parts[[r]]
    test <- names(fo)[fo == f]; train <- setdiff(names(fo), test)
    o <- tryCatch(fit_predict_fold(model, raw, Y, train, test, inner_nrepeat, seed = seed0 * 1000L + r * 10L + f), error = function(e) e)
    if (inherits(o, "error")) return(list(error = conditionMessage(o), rep = r, fold = f))
    o$rep <- r; o$fold <- f; o$test <- test; o
  }, mc.cores = cores, mc.set.seed = TRUE)
  errs <- Filter(function(z) !is.null(z$error), res)
  if (length(errs) > 0) stop("Fold errors: ", paste(unique(vapply(errs, function(z) z$error, "")), collapse = " | "))
  res
}
## <<< end verbatim <<<
## assemble_predictions
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/02_diablo_nested_cv.R L103-105 (code unmodified; comments in English) >>>
assemble_predictions <- function(res, Y) {
  do.call(rbind, lapply(res, function(z) cbind(z$pred, rep = z$rep, fold = z$fold, truth = as.character(Y[z$pred$sample]))))
}
## <<< end verbatim <<<

## ---- (2) NEW: label permutation with the full nested procedure (03_permutation.R, as a function) ---------------------------
## Returns a data.frame (b, BER, error, sens, spec, AUROC) with the null distribution; one 5-fold repeat per permutation.
run_label_permutation <- function(model, raw, Y, B, inner_nrepeat, cores = 1L, seed = SEED) {
  set.seed(seed + 7L, kind = "L'Ecuyer-CMRG")
  perm_Y <- lapply(seq_len(B), function(b) { p <- Y; p[] <- sample(Y); p })
  perm_parts <- lapply(seq_len(B), function(b) make_partitions(perm_Y[[b]], 1, seed = seed + 1000L + b)[[1]])
  tasks <- expand.grid(b = seq_len(B), fold = seq_len(CV$outer_folds))
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i) {
    b <- tasks$b[i]; f <- tasks$fold[i]; fo <- perm_parts[[b]]; test <- names(fo)[fo == f]; train <- setdiff(names(fo), test)
    o <- tryCatch(fit_predict_fold(model, raw, perm_Y[[b]], train, test, inner_nrepeat, seed = (seed + 5000L) * 1000L + b * 10L + f), error = function(e) e)
    if (inherits(o, "error")) return(list(error = conditionMessage(o)))
    cbind(o$pred, b = b, fold = f)
  }, mc.cores = cores, mc.set.seed = TRUE)
  errs <- Filter(function(z) !is.data.frame(z), res); if (length(errs) > 0) stop("permutation fold error: ", errs[[1]]$error)
  pr <- do.call(rbind, res)
  do.call(rbind, lapply(split(pr, pr$b), function(d) {
    yy <- factor(perm_Y[[d$b[1]]][d$sample], levels = levels(Y)); m <- metrics_from(d$label, d$score, yy); data.frame(b = d$b[1], t(m))
  }))
}

## ---- (3) NEW: selection stability (04_feature_stability.R, one nestedcv_*.rds object -> function) ---------------------------
## obj = readRDS("nestedcv_<model>_<level>_<mode>.rds"). Returns list(freq = frequency/sign per variable, jaccard = stability
## of the selected sets across fits from different repeats).
feature_selection_stability <- function(obj, model, level, seed = SEED, n_pairs = 3000L, folds = 5L) {
  nfit <- length(obj$res); blocks <- names(obj$res[[1]]$selected); freq <- list(); jac <- list()
  for (b in blocks) {
    sets <- lapply(obj$res, function(z) unique(unlist(lapply(z$selected[[b]], names))))
    long <- dplyr::bind_rows(lapply(seq_len(nfit), function(i) dplyr::bind_rows(lapply(seq_along(obj$res[[i]]$selected[[b]]), function(cc) {
      l <- obj$res[[i]]$selected[[b]][[cc]]; if (length(l) == 0) return(NULL); tibble::tibble(fit = i, comp = cc, feature = names(l), loading = as.numeric(l)) }))))
    fr <- long %>% dplyr::group_by(feature) %>% dplyr::summarise(
      freq_any_comp = dplyr::n_distinct(fit) / nfit, freq_comp1 = sum(comp == 1) / nfit, freq_comp2 = sum(comp == 2) / nfit,
      mean_oriented_loading_comp1 = mean(loading[comp == 1]), frac_positive_comp1 = ifelse(any(comp == 1), mean(loading[comp == 1] > 0), NA_real_),
      sign_consistency_comp1 = ifelse(any(comp == 1), max(mean(loading[comp == 1] > 0), mean(loading[comp == 1] < 0)), NA_real_), .groups = "drop") %>%
      dplyr::mutate(model = model, level = level, block = b, n_fits = nfit, stable_ge50 = freq_any_comp >= 0.5) %>% dplyr::arrange(dplyr::desc(freq_any_comp))
    freq[[b]] <- fr
    set.seed(seed); pr <- t(replicate(n_pairs, sample(nfit, 2))); pr <- pr[ceiling(pr[, 1] / folds) != ceiling(pr[, 2] / folds), , drop = FALSE]   # only fits from different repeats
    jv <- apply(pr, 1, function(ij) jaccard(sets[[ij[1]]], sets[[ij[2]]]))
    jac[[b]] <- tibble::tibble(model = model, level = level, block = b, mean_jaccard = mean(jv), sd_jaccard = sd(jv), mean_n_selected = mean(lengths(sets)),
      n_features_with_freq_ge50 = sum(fr$freq_any_comp >= 0.5), n_features_ever_selected = nrow(fr))
  }
  list(freq = dplyr::bind_rows(freq), jaccard = dplyr::bind_rows(jac))
}

## ---- (4) NEW: stratified bootstrap of the group-specific Spearman networks (06_network_bootstrap.R, as functions) ---------
## FIXED node set (tx, mt = DIABLO variables); the supervised selection is NOT repeated (its instability is measured in (3)).
## Stability of the edge-selection algorithm != statistical significance of the association.
network_bootstrap <- function(Xm, Xe, grp, tx, mt, K = 30L, B = 1000L, seed = SEED, cores = 1L) {
  grp <- as.character(grp); idx <- list(CA = which(grp == "CA"), NP = which(grp == "NP"))
  rho_mat <- function(ii) cor(rank_cols(Xm[ii, tx, drop = FALSE]), rank_cols(Xe[ii, mt, drop = FALSE]))
  all_nodes <- c(tx, mt)
  orig <- lapply(idx, function(ii) { R <- rho_mat(ii); df <- net_from(R, K = K); list(R = R, df = df, nm = node_metrics(df, all_nodes)) })
  boot_one <- function(s, g) { set.seed(s); ii <- sample(idx[[g]], replace = TRUE); R <- rho_mat(ii); df <- net_from(R, K = K); list(R = R, edges = df$edge, nm = node_metrics(df, all_nodes)) }
  bt <- lapply(c("CA", "NP"), function(g) parallel::mclapply(seq_len(B), function(b) boot_one(seed * 1000L + b + ifelse(g == "NP", 5e5, 0), g),
                                                              mc.cores = cores, mc.set.seed = TRUE)); names(bt) <- c("CA", "NP")
  edge_tab <- dplyr::bind_rows(lapply(c("CA", "NP"), function(g) {
    R0 <- orig[[g]]$R; allp <- expand.grid(taxon = tx, met = mt, stringsAsFactors = FALSE); allp$edge <- paste(allp$taxon, allp$met, sep = " -- ")
    allp$rho_orig <- mapply(function(a, b) R0[a, b], allp$taxon, allp$met)
    Rb <- sapply(bt[[g]], function(z) as.vector(z$R)); rownames(Rb) <- paste(rep(rownames(R0), ncol(R0)), rep(colnames(R0), each = nrow(R0)), sep = " -- ")
    inb <- sapply(bt[[g]], function(z) allp$edge %in% z$edges); rownames(inb) <- allp$edge; Rb <- Rb[allp$edge, , drop = FALSE]
    allp %>% dplyr::mutate(group = g, in_original_topK = edge %in% orig[[g]]$df$edge, boot_freq_in_topK = rowMeans(inb),
      boot_rho_median = apply(Rb, 1, median), boot_rho_lo = apply(Rb, 1, quantile, 0.025), boot_rho_hi = apply(Rb, 1, quantile, 0.975),
      boot_sign_agreement = rowMeans(sign(Rb) == sign(rho_orig)), boot_ci_excludes_0 = (boot_rho_lo > 0) | (boot_rho_hi < 0))
  }))
  node_tab <- dplyr::bind_rows(lapply(c("CA", "NP"), function(g) {
    cen_b <- sapply(bt[[g]], function(z) z$nm$cen); deg_b <- sapply(bt[[g]], function(z) z$nm$deg); rk_b <- apply(-cen_b, 2, rank, ties.method = "min")
    tibble::tibble(group = g, node = all_nodes, layer = ifelse(all_nodes %in% tx, "Microbiota", "Metabolomics"),
      centrality_orig = orig[[g]]$nm$cen[all_nodes], degree_orig = orig[[g]]$nm$deg[all_nodes],
      centrality_boot_median = apply(cen_b, 1, median), centrality_boot_lo = apply(cen_b, 1, quantile, 0.025), centrality_boot_hi = apply(cen_b, 1, quantile, 0.975),
      degree_boot_median = apply(deg_b, 1, median), prob_top3_centrality = rowMeans(rk_b <= 3), prob_top1_centrality = rowMeans(rk_b == 1),
      prob_node_in_network = rowMeans(deg_b > 0), rank_orig = rank(-orig[[g]]$nm$cen[all_nodes], ties.method = "min"), rank_boot_median = apply(rk_b, 1, median))
  }))
  global <- dplyr::bind_rows(lapply(c("CA", "NP"), function(g) tibble::tibble(group = g,
    spearman_centrality_vs_original = sapply(bt[[g]], function(z) suppressWarnings(cor(z$nm$cen[all_nodes], orig[[g]]$nm$cen[all_nodes], method = "spearman"))),
    jaccard_edges_vs_original = sapply(bt[[g]], function(z) jaccard(z$edges, orig[[g]]$df$edge)))))
  list(edges = edge_tab, nodes = node_tab, global = global, orig = lapply(orig, function(o) o["df"]), tx = tx, mt = mt, K = K, B = B)
}

## CA vs NP network contrast: difference (CA - NP) of network statistics with independent stratified bootstrap
network_contrast_bootstrap <- function(Xm, Xe, grp, tx, mt, K = 30L, B = 1000L, seed = SEED, cores = 1L) {
  grp <- as.character(grp); idx <- list(CA = which(grp == "CA"), NP = which(grp == "NP")); all_nodes <- c(tx, mt)
  rho_mat <- function(ii) cor(rank_cols(Xm[ii, tx, drop = FALSE]), rank_cols(Xe[ii, mt, drop = FALSE]))
  net_stats <- function(R) { df <- net_from(R, K = K); nm <- node_metrics(df, all_nodes)
    c(mean_abs_rho_topK = mean(abs(df$rho)), frac_pos = mean(df$rho > 0), modularity = nm$mod, n_comm = nm$ncl,
      mean_abs_rho_all_pairs = mean(abs(R)), density_abs_ge_0.4 = mean(abs(R) >= 0.4), density_abs_ge_0.5 = mean(abs(R) >= 0.5)) }
  sb <- parallel::mclapply(seq_len(B), function(b) { set.seed(seed * 77L + b)
    rbind(CA = net_stats(rho_mat(sample(idx$CA, replace = TRUE))), NP = net_stats(rho_mat(sample(idx$NP, replace = TRUE)))) }, mc.cores = cores, mc.set.seed = TRUE)
  arr <- simplify2array(sb); obs <- rbind(CA = net_stats(rho_mat(idx$CA)), NP = net_stats(rho_mat(idx$NP)))
  tibble::tibble(statistic = colnames(obs), CA_obs = obs["CA", ], NP_obs = obs["NP", ], diff_obs = obs["CA", ] - obs["NP", ],
    diff_boot_lo = apply(arr["CA", , ] - arr["NP", , ], 1, quantile, 0.025, na.rm = TRUE),
    diff_boot_hi = apply(arr["CA", , ] - arr["NP", , ], 1, quantile, 0.975, na.rm = TRUE)) %>%
    dplyr::mutate(CI_excludes_0 = diff_boot_lo > 0 | diff_boot_hi < 0)
}

## Sensitivity to |rho| thresholds (pre-specified grid, no retrospective choice)
network_threshold_sensitivity <- function(Xm, Xe, grp, tx, mt, thresholds = c(0.3, 0.4, 0.5, 0.6)) {
  grp <- as.character(grp); all_nodes <- c(tx, mt)
  dplyr::bind_rows(lapply(c("CA", "NP"), function(g) { ii <- which(grp == g); R <- cor(rank_cols(Xm[ii, tx, drop = FALSE]), rank_cols(Xe[ii, mt, drop = FALSE]))
    dplyr::bind_rows(lapply(thresholds, function(th) {
      df <- net_from(R, thr = th); nm <- if (nrow(df) >= 2) node_metrics(df, all_nodes) else list(cen = setNames(rep(0, length(all_nodes)), all_nodes))
      tibble::tibble(group = g, threshold_abs_rho = th, n_edges = nrow(df), density = nrow(df) / (length(tx) * length(mt)),
                     n_nodes = length(unique(c(df$taxon, df$met))), top3_hubs = paste(names(sort(nm$cen, decreasing = TRUE))[1:3], collapse = "; ")) })) }))
}

## Sample influence: leave-one-out within each group
network_loo_influence <- function(Xm, Xe, grp, tx, mt, K = 30L) {
  grp <- as.character(grp); idx <- list(CA = which(grp == "CA"), NP = which(grp == "NP")); all_nodes <- c(tx, mt)
  rho_mat <- function(ii) cor(rank_cols(Xm[ii, tx, drop = FALSE]), rank_cols(Xe[ii, mt, drop = FALSE]))
  dplyr::bind_rows(lapply(c("CA", "NP"), function(g) {
    d0 <- net_from(rho_mat(idx[[g]]), K = K); n0 <- node_metrics(d0, all_nodes)
    dplyr::bind_rows(lapply(idx[[g]], function(i) { df <- net_from(rho_mat(setdiff(idx[[g]], i)), K = K); nm <- node_metrics(df, all_nodes)
      tibble::tibble(group = g, left_out = rownames(Xm)[i], jaccard_edges = jaccard(df$edge, d0$edge),
                     spearman_centrality = suppressWarnings(cor(nm$cen[all_nodes], n0$cen[all_nodes], method = "spearman")), top_hub = names(which.max(nm$cen))) })) }))
}
