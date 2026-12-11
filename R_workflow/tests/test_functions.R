## test_functions.R -- checks that the functions of R_workflow/ reproduce results ALREADY STORED in the revision
## (real data; no simulated data). Run inside the container:
##   docker exec mixomics Rscript /mnt/data/facility/2026_00035/R_workflow/tests/test_functions.R
## Each check prints [OK] / [FAIL]; the script stops with an error if any check fails.
PROJ <- "/mnt/data/facility/2026_00035"; WF <- file.path(PROJ, "R_workflow"); REV <- file.path(PROJ, "Revision_Manuscript")
DATA <- file.path(PROJ, "data"); RES <- file.path(REV, "03_results"); SEED <- 123L; RNGkind("L'Ecuyer-CMRG")
for (f in c("analysis-diablo", "stats-diablo", "plot-diablo", "stats-spearman", "analysis-spearman", "plot-spearman",
            "stats-cv-bootstrap", "analysis-cv-bootstrap", "plot-cv-bootstrap")) source(file.path(WF, paste0(f, ".R")))
CHK <- character(); chk <- function(ok, msg) { CHK <<- c(CHK, sprintf("[%s] %s", if (isTRUE(ok)) "OK  " else "FAIL", msg)); cat(tail(CHK, 1), "\n") }
## 0. all the functions of the catalogue exist
fns <- c("load_inputs","aggregate_taxa","metabo_global_norm","build_original_blocks","design_matrix","learn_metabo_preproc","apply_mgx_preproc","get_raw_matrices","check_blocks","fit_diablo",
 "diablo_selected_vars","diablo_signature_table","get_top_mgx_loading_taxa","adjust_sex","adjust_sex_train_apply","get_diablo_error","extract_diablo_ber","compute_diablo_roc_auc","diablo_ber_table",
 "plotIndivGGplot","plotLoadingsGGplot","plotDiabloPairsGGplot","cimDiabloPlotggplot","networkGGplot","circosPlotGGplot","plot_diablo_roc_auc","rank_cols","t_p","bw_ci","partial_spearman_group",
 "delta_rho_bw","perm_delta_rho","boot_rho_ci","classify_evidence","run_spearman_diablo_network","make_spearman_edge_table","net_from","node_metrics","net_summary","spearman_pairs_table",
 "plot_spring_network","plot_rho_scatter_CA_NP","plot_delta_rho_forest","make_partitions","fit_predict_fold","run_nested_cv","assemble_predictions","run_label_permutation","feature_selection_stability",
 "network_bootstrap","network_contrast_bootstrap","network_threshold_sensitivity","network_loo_influence","auc_rank","metrics_from","cv_pred_matrices","cv_summarise_model","cv_paired_comparison",
 "perm_pvalue","jaccard","plot_oof_vs_apparent","plot_feature_stability","plot_edge_bootstrap","plot_permutation_null","save_fig")
chk(all(vapply(fns, exists, TRUE)), paste0("catalogue: ", length(fns), " functions defined", if (!all(vapply(fns, exists, TRUE))) paste(" - MISSING:", paste(fns[!vapply(fns, exists, TRUE)], collapse = ", ")) else ""))

## 1. real data (corrected, family): original blocks and stored baseline model
base <- readRDS(file.path(RES, "validation/baseline/baseline_corrected_family.rds"))
cb <- check_blocks(base$X, base$Y); print(as.data.frame(cb))
chk(all(cb$n_NA == 0) && all(cb$ids_identical_across_blocks) && all(cb$Y_length_matches) && all(cb$n_dup_ids == 0), "check_blocks: IDs aligned, no NA or duplicates")
selm <- diablo_selected_vars(base$final, "metagenomics"); selt <- diablo_selected_vars(base$final, "metabolomics")
sig <- diablo_signature_table(base$final); chk(nrow(sig) == sum(unlist(base$final$keepX)) && all(selm %in% sig$Feature), "diablo_selected_vars / signature_table consistent with keepX")

## 2. BER: extract_diablo_ber on a real perf() (reduced nrepeat, structure test only)
set.seed(123); pf <- suppressWarnings(perf(base$final, validation = "Mfold", folds = 5, nrepeat = 3, dist = "centroids.dist"))
bt <- diablo_ber_table(pf, comps = 2); print(as.data.frame(bt))
chk(!anyNA(bt$BER) && !anyNA(bt$ER), "extract_diablo_ber / diablo_ber_table: BER and ER without NA")
chk(is.numeric(get_diablo_error(pf, "metagenomics", 2)), "get_diablo_error returns the global error (not BER)")

## 3. Spearman: reproduces pairs_family_corrected.csv (B_perm = 5000 and B_boot = 1000 with cores = 18, same seeds)
raw <- get_raw_matrices("corrected", "family"); Y <- raw$Y
Xm <- apply_mgx_preproc(learn_mgx_preproc(raw$R), raw$R); Xe <- apply_metabo_preproc(learn_metabo_preproc(raw$M), raw$M)
grp <- as.character(Y[rownames(Xm)])
t0 <- Sys.time(); tab <- spearman_pairs_table(Xm, Xe, grp, selm, selt, B_perm = 5000L, B_boot = 1000L, seed = SEED, cores = 18L); cat("spearman_pairs_table:", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
old <- read.csv(file.path(RES, "correlations/pairs_family_corrected.csv"))
chk(nrow(tab) == nrow(old) && identical(tab$taxon, old$taxon) && identical(tab$metabolite, old$metabolite), sprintf("pairs: %d (identical to the stored table)", nrow(tab)))
for (cn in c("rho_all","p_all","rho_CA","p_CA","rho_NP","p_NP","rho_CA_lo","rho_NP_hi","rho_partial_group","delta_rho","p_delta_BW","FDR_CA","FDR_NP","FDR_delta_BW","FDR_CA_subset"))
  chk(isTRUE(all.equal(tab[[cn]], old[[cn]], tolerance = 1e-9)), paste("deterministic column", cn, "= stored"))
for (cn in c("p_delta_perm","FDR_delta_perm","rho_CA_boot_lo","delta_boot_hi"))
  chk(isTRUE(all.equal(tab[[cn]], old[[cn]], tolerance = 1e-9)), paste("seeded column", cn, "= stored"))
chk(identical(substr(tab$evidence_class, 1, 1), substr(old$evidence_class, 1, 1)), "evidence_class A/B/C = stored")

## 4. CV: cv_summarise_model reproduces cv_metrics_corrected.csv (DIABLO family, comp 1-2)
M <- cv_pred_matrices(file.path(RES, "validation/nested_cv/nestedcv_diablo_family_corrected.rds"))
S <- cv_summarise_model(M, NB = 2000L); cvold <- read.csv(file.path(RES, "validation/cv_metrics_corrected.csv"))
o <- cvold[cvold$model == "DIABLO (integrated, comp 1-2)" & cvold$level == "family", ]; s <- setNames(S$summary$mean, S$summary$metric)
chk(isTRUE(all.equal(unname(s["BER"]), o$BER_mean, tolerance = 1e-9)) && isTRUE(all.equal(unname(s["AUROC"]), o$AUROC_mean, tolerance = 1e-9)), sprintf("CV DIABLO family: BER %.4f, AUROC %.4f = stored", s["BER"], s["AUROC"]))
sb <- S$summary[S$summary$metric == "AUROC", ]; chk(isTRUE(all.equal(unname(c(sb$boot_lo, sb$boot_hi)), c(o$AUROC_boot_lo, o$AUROC_boot_hi), tolerance = 1e-6)), "bootstrap CI of AUROC = stored")

## 5. Selection stability: reproduces feature_selection_frequency_corrected.csv
o2 <- readRDS(file.path(RES, "validation/nested_cv/nestedcv_diablo_family_corrected.rds")); fs <- feature_selection_stability(o2, "diablo", "family")
fold <- read.csv(file.path(RES, "validation/feature_selection_frequency_corrected.csv")); fold <- fold[fold$model == "diablo" & fold$level == "family", ]
m <- merge(fs$freq, fold, by = c("block", "feature"), suffixes = c("", ".old")); chk(nrow(m) == nrow(fold) && isTRUE(all.equal(m$freq_any_comp, m$freq_any_comp.old)), sprintf("selection frequencies (%d variables) = stored", nrow(m)))

## 6. Network bootstrap: reproduces edge_bootstrap_family_corrected.csv (B = 1000, K = 30)
tx <- intersect(selm, colnames(Xm)); mt <- intersect(selt, colnames(Xe))
t0 <- Sys.time(); nb <- network_bootstrap(Xm, Xe, grp, tx, mt, K = 30L, B = 1000L, seed = SEED, cores = 18L); cat("network_bootstrap:", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
eo <- read.csv(file.path(RES, "networks/edge_bootstrap_family_corrected.csv")); e1 <- nb$edges
k1 <- paste(e1$group, e1$edge); k0 <- paste(eo$group, eo$edge); ii <- match(k0, k1)
chk(!anyNA(ii) && isTRUE(all.equal(e1$boot_freq_in_topK[ii], eo$boot_freq_in_topK, tolerance = 1e-9, check.attributes = FALSE)) && isTRUE(all.equal(e1$boot_rho_lo[ii], eo$boot_rho_lo, tolerance = 1e-9, check.attributes = FALSE)), sprintf("edge bootstrap (%d) = stored", nrow(eo)))

## 7. New plots are built (no error)
chk(inherits(plot_rho_scatter_CA_NP(tab), "ggplot") && inherits(plot_edge_bootstrap(nb$edges), "ggplot") && inherits(plot_feature_stability(fs$freq), "ggplot"), "new plot_* functions return ggplot")
cat("\n==== SUMMARY ====\n", paste(CHK, collapse = "\n"), "\n", sep = "")
if (any(grepl("FAIL", CHK))) stop("some checks failed")
