## =====================================================================================================
## analysis-diablo.R  --  ANALYSIS layer, DIABLO branch
## Data loading and harmonisation, preprocessing (global and leakage-free), DIABLO fit, variable extraction.
## Origin of each function: see the header ">>> VERBATIM from <file> L<a>-<b>" (original code, code unmodified)
## or the "NEW" tag (code written for this workflow; consolidates code that was in Rmd blocks/scripts).
## Dependencies: tidyverse, mixOmics, compositions, limma (sex adjustment), MetaboAnalystR (only metabo_global_norm).
## Expected global variables (defined by the workflow Rmd): DATA, RES, SEED.
## =====================================================================================================
suppressMessages({ library(tidyverse); library(mixOmics); library(compositions) })

## ---- settings of the original analysis (report_2026_00018_spearman_corr.Rmd) -------------------------------
## Origin: 00_setup.R L17-23 (PAR). Redefined only if it does not exist.
if (!exists("SEED")) SEED <- 123L
if (!exists("PAR")) PAR <- list(
  ncomp = 2, design = 0.3, keepX_grid = c(5, 15), folds = 5, nrepeat = 50, dist = "centroids.dist",
  mgx_pseudocount = 1e-6, mgx_abund_cutoff = 0.01, mgx_min_samples = 2,
  metabo = list(impute = "knn_var", norm = "QuantileNorm", trans = "LogNorm", scale = "AutoNorm"),
  groups = c("CA", "NP")
)

## ---- (1) data loading, taxonomic aggregation, ORIGINAL GLOBAL normalisation, original blocks, design matrix -----------------
## load_inputs(), aggregate_taxa(), metabo_global_norm(), build_original_blocks(), design_matrix()
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/00_setup.R L34-129 (code unmodified; comments in English) >>>

## Input loading --------------------------------------------------------------------------
## mgx_mode = "asis"      -> exactly as the original Rmd (corrupted comma-notation cells become NA -> 0 after sum(na.rm=TRUE))
## mgx_mode = "corrected" -> table rebuilt/verified against otu_table_even.biom (02_R_scripts/00_data_integrity_16S.R)
load_inputs <- function(mgx_mode = c("asis", "corrected")) {
  mgx_mode <- match.arg(mgx_mode)
  mgx_file <- if (mgx_mode == "asis") file.path(DATA, "Taxonomía 16S colapsado muestras.txt")
              else file.path(RES, "validation", "taxonomy_16S_collapsed_corrected.txt")
  metagenomics <- read.table(mgx_file, header = TRUE, sep = "\t")
  metadata     <- read.table(file.path(DATA, "Tabla muestras 16S y metabolomica METADATOS.txt"), header = TRUE, sep = "\t")
  metabolomics <- read.table(file.path(DATA, "Table S1-R1 METABOLOMICA.txt"), header = TRUE, sep = "\t",
                             fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
  mapa <- setNames(metadata$Codigo_16S, metadata$Codigo_metabolomica)
  nombres <- names(metabolomics)
  names(metabolomics) <- ifelse(nombres %in% names(mapa), mapa[nombres], nombres)
  cols_meta <- c("Analytical platform", "Retention time (min)", "Metabolite name", "m/z", "Adduct type",
                 "MSI Level", "Molecular Formula", "INCHIKEY")
  orden_muestras <- setdiff(names(metagenomics), c("Taxonomy", "Tax_detail"))
  metabolomics <- metabolomics[, c(cols_meta, orden_muestras)]
  tax_table <- metagenomics %>% transmute(Tax_detail) %>%
    separate(Tax_detail, into = c("Kingdom","Phylum","Class","Order","Family","Genus"), sep = ";", fill = "right", extra = "drop") %>%
    mutate(across(everything(), ~ sub("^[a-z]__", "", .x)))
  muestras_metag <- metagenomics %>% dplyr::select(matches("^M\\d+$"))
  stopifnot(nrow(tax_table) == nrow(muestras_metag))
  list(metagenomics_final = bind_cols(tax_table, muestras_metag), metadata = metadata, metabolomics = metabolomics,
       mgx_mode = mgx_mode)
}

## Aggregation of the taxa table at family / genus level (as in the Rmd) ------------------------
aggregate_taxa <- function(metagenomics_final, level = c("family", "genus")) {
  level <- match.arg(level)
  if (level == "family") {
    num <- metagenomics_final %>% dplyr::select(Family, matches("^M\\d+$")) %>%
      mutate(across(matches("^M\\d+$"), as.numeric))          # NA (with warning) for corrupted strings in "asis" mode
    agg <- num %>% group_by(Family) %>% summarise(across(matches("^M\\d+$"), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
      as.data.frame() %>% mutate(Family = tidyr::replace_na(Family, "Unclassified"))
    rownames(agg) <- agg$Family
  } else {
    num <- metagenomics_final %>% dplyr::select(Family, Genus, matches("^M\\d+$")) %>%
      mutate(Family = tidyr::replace_na(Family, "Unknown_family"), Family = ifelse(Family == "", "Unknown_family", Family),
             Genus_clean = dplyr::case_when(is.na(Genus) | Genus == "" ~ paste0("Unclassified_", Family),
                                            Genus == "Incertae_Sedis" ~ paste0("Incertae_Sedis_", Family), TRUE ~ Genus)) %>%
      dplyr::select(Genus_clean, matches("^M\\d+$")) %>% mutate(across(matches("^M\\d+$"), as.numeric))
    agg <- num %>% group_by(Genus_clean) %>% summarise(across(matches("^M\\d+$"), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% as.data.frame()
    rownames(agg) <- agg$Genus_clean
  }
  t(as.matrix(agg[, grep("^M\\d+$", names(agg))]))             # samples x taxa (relative abundance, 0-1)
}

## ORIGINAL (global) metabolomics normalisation via MetaboAnalystR -------------------------------------
## Faithful to the Rmd: imputation/normalisation use ALL 54 samples (CA, NP and HP) -> used only as BASELINE.
metabo_global_norm <- function(inp, workdir = file.path(RES, "validation", "_metaboanalyst_work")) {
  suppressMessages(library(MetaboAnalystR))
  dir.create(workdir, recursive = TRUE, showWarnings = FALSE); owd <- setwd(workdir); on.exit(setwd(owd))
  mf <- inp$metabolomics %>% dplyr::select(`Metabolite name`, matches("^M\\d+"))
  mm <- data.frame(t(mf)); names(mm) <- mm[1, ]; Sample <- row.names(mm); mm <- cbind(Sample, mm)[-1, ]
  mm$Condition <- inp$metadata$Clasificacion_Anatomia_patologica[match(mm$Sample, inp$metadata$Codigo_16S)]
  mm <- relocate(mm, Condition, .after = Sample)
  f <- file.path(workdir, "metabolomics_to_metaboanalyst.txt")
  write.table(mm, f, sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(capture.output(suppressMessages(suppressWarnings({
    mSet <- InitDataObjects("conc", "stat", FALSE, default.dpi = 72)
    mSet <- Read.TextData(mSet, f, "rowu", "disc")
    mSet <- SanityCheckData(mSet)
    mSet <- MetaboAnalystR::ImputeMissingVar(mSet, method = PAR$metabo$impute)
    mSet <- PreparePrenormData(mSet)
    mSet <- Normalization(mSet, PAR$metabo$norm, PAR$metabo$trans, scaleNorm = PAR$metabo$scale, ratio = FALSE, ratioNum = 20)
  }))))
  list(norm = mSet$dataSet$norm, raw_table = mm)
}

## ORIGINAL block assembly (global filtering/CLR, as in the Rmd) -----------------------------------------
build_original_blocks <- function(mgx_samples_x_taxa, metabo_norm, metadata) {
  keep_s <- metadata$Codigo_16S[metadata$Clasificacion_Anatomia_patologica %in% PAR$groups]
  meta_ord <- metabo_norm[match(rownames(mgx_samples_x_taxa), rownames(metabo_norm)), , drop = FALSE]
  raw_ca_np <- mgx_samples_x_taxa[rownames(mgx_samples_x_taxa) %in% keep_s, , drop = FALSE]
  cutoff <- ifelse(max(raw_ca_np, na.rm = TRUE) > 1, PAR$mgx_abund_cutoff * 100, PAR$mgx_abund_cutoff)
  n_prev <- colSums(raw_ca_np >= cutoff, na.rm = TRUE)
  mgx <- mgx_samples_x_taxa[, names(n_prev)[n_prev >= PAR$mgx_min_samples], drop = FALSE]
  mgx_clr <- compositions::clr(mgx + PAR$mgx_pseudocount)
  nzv <- nearZeroVar(as.data.frame(mgx_clr)); if (length(nzv$Position) > 0) mgx_clr <- mgx_clr[, -nzv$Position, drop = FALSE]
  nzv <- nearZeroVar(as.data.frame(mgx_clr)); if (length(nzv$Position) > 0) mgx_clr <- mgx_clr[, -nzv$Position, drop = FALSE]
  nzv.meta <- nearZeroVar(as.data.frame(meta_ord))
  meta_mat <- if (length(nzv.meta$Position) > 0) meta_ord[, -nzv.meta$Position, drop = FALSE] else meta_ord
  mgx_clr <- mgx_clr[rownames(mgx_clr) %in% keep_s, , drop = FALSE]
  meta_mat <- meta_mat[rownames(meta_mat) %in% keep_s, , drop = FALSE]
  common <- intersect(rownames(mgx_clr), rownames(meta_mat))
  mgx_clr <- mgx_clr[common, , drop = FALSE]; meta_mat <- meta_mat[common, , drop = FALSE]
  Y <- as.factor(metadata$Clasificacion_Anatomia_patologica[match(rownames(mgx_clr), metadata$Codigo_16S)])
  stopifnot(identical(rownames(mgx_clr), rownames(meta_mat)), !anyNA(Y))
  list(X = list(metagenomics = mgx_clr, metabolomics = meta_mat), Y = Y, mgx_prevalent_raw = mgx[common, , drop = FALSE])
}

design_matrix <- function(value = PAR$design) {
  d <- matrix(c(0, value, value, 0), nrow = 2, byrow = TRUE); colnames(d) <- rownames(d) <- c("metagenomics", "metabolomics"); d
}
## <<< end verbatim <<<

## ---- (2) leakage-free preprocessing (learned on training, applied to test) ----------------------------------------
## quant_ref, quant_apply, glog, learn_metabo_preproc, apply_metabo_preproc, caret_nzv,
## learn_mgx_preproc, apply_mgx_preproc, get_raw_matrices
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/01_data_preprocessing.R L11-68 (code unmodified; comments in English) >>>
## ---- metabolomics ---------------------------------------------------------------------------------
quant_ref <- function(M) {                       # M: samples x features; reference = mean of sorted profiles
  stopifnot(!anyNA(M)); rowMeans(apply(M, 1, sort))
}
quant_apply <- function(M, ref) {
  p <- length(ref); stopifnot(ncol(M) == p)
  out <- t(apply(M, 1, function(v) { r <- rank(v, ties.method = "average"); approx(seq_len(p), ref, xout = r)$y }))
  dimnames(out) <- dimnames(M); out
}
glog <- function(x, min.val) log2((x + sqrt(x^2 + min.val^2)) / 2)

learn_metabo_preproc <- function(M, glog_form = c("minpos_div10", "minpos")) {
  glog_form <- match.arg(glog_form)
  stopifnot(is.matrix(M), is.numeric(M), !anyNA(M))            # no missing values -> KNN imputation is a no-op
  ref <- quant_ref(M); Q <- quant_apply(M, ref)
  mv <- min(abs(Q[Q != 0])) / if (glog_form == "minpos_div10") 10 else 1
  G <- glog(Q, mv); mu <- colMeans(G); sdv <- apply(G, 2, sd)
  keep <- sdv > 0 & is.finite(sdv)
  Z <- sweep(sweep(G[, keep, drop = FALSE], 2, mu[keep], "-"), 2, sdv[keep], "/")
  nzv <- caret_nzv(Z); keep_idx <- which(keep)[!nzv]
  list(ref = ref, min.val = mv, mu = mu, sdv = sdv, keep = keep_idx, features = colnames(M)[keep_idx])
}
apply_metabo_preproc <- function(pp, M) {
  M <- M[, names(pp$mu), drop = FALSE]; stopifnot(!anyNA(M))
  G <- glog(quant_apply(M, pp$ref), pp$min.val)
  Z <- sweep(sweep(G, 2, pp$mu, "-"), 2, pp$sdv, "/")
  Z[, pp$features, drop = FALSE]
}
caret_nzv <- function(Z) {                      # logical: TRUE = near-zero variance (same rule as mixOmics::nearZeroVar)
  if (ncol(Z) == 0) return(logical(0))
  r <- mixOmics::nearZeroVar(as.data.frame(Z)); flag <- rep(FALSE, ncol(Z)); if (length(r$Position) > 0) flag[r$Position] <- TRUE; flag
}

## ---- microbiota -------------------------------------------------------------------------------------
learn_mgx_preproc <- function(R, abund_cutoff = PAR$mgx_abund_cutoff, min_samples = PAR$mgx_min_samples, pc = PAR$mgx_pseudocount) {
  stopifnot(is.matrix(R), !anyNA(R)); cutoff <- if (max(R) > 1) abund_cutoff * 100 else abund_cutoff
  keep <- colSums(R >= cutoff) >= min_samples
  C <- compositions::clr(R[, keep, drop = FALSE] + pc); C <- matrix(as.numeric(C), nrow(R), dimnames = list(rownames(R), colnames(R)[keep]))
  nzv <- caret_nzv(C); if (any(nzv)) { keep_names <- colnames(C)[!nzv] } else keep_names <- colnames(C)
  list(prev_keep = colnames(R)[keep], features = keep_names, pc = pc)
}
apply_mgx_preproc <- function(pp, R) {
  C <- compositions::clr(R[, pp$prev_keep, drop = FALSE] + pp$pc)
  C <- matrix(as.numeric(C), nrow(R), dimnames = list(rownames(R), pp$prev_keep)); C[, pp$features, drop = FALSE]
}

## ---- convenience: raw matrices (samples x features), CA/NP only -------------------------------------------
get_raw_matrices <- function(mgx_mode = "corrected", level = "family") {
  inp <- load_inputs(mgx_mode)
  R <- suppressWarnings(aggregate_taxa(inp$metagenomics_final, level))
  mf <- inp$metabolomics %>% dplyr::select(`Metabolite name`, matches("^M\\d+"))
  M <- t(as.matrix(mf[, -1])); colnames(M) <- mf$`Metabolite name`; storage.mode(M) <- "numeric"
  md <- inp$metadata; ids <- md$Codigo_16S[md$Clasificacion_Anatomia_patologica %in% PAR$groups]
  ids <- intersect(ids, intersect(rownames(R), rownames(M)))
  Y <- factor(md$Clasificacion_Anatomia_patologica[match(ids, md$Codigo_16S)], levels = PAR$groups)
  list(R = R[ids, , drop = FALSE], M = M[ids, , drop = FALSE], Y = setNames(Y, ids), metadata = md,
       R_all = R, M_all = M, mgx_mode = mgx_mode, level = level)
}
## <<< end verbatim <<<

## ---- (3) NEW: block integrity checks (Phase I of the audit) ------------------------------------------------------------
check_blocks <- function(X, Y) {
  stopifnot(is.list(X), length(X) >= 2)
  rn <- lapply(X, rownames)
  ok_ids   <- all(vapply(rn, function(r) identical(r, rn[[1]]), logical(1)))
  ok_y     <- length(Y) == nrow(X[[1]])
  tibble(block = names(X), n_samples = vapply(X, nrow, 1L), n_features = vapply(X, ncol, 1L),
         n_NA = vapply(X, function(m) sum(is.na(m)), 1L),
         n_constant = vapply(X, function(m) sum(apply(m, 2, function(v) length(unique(v)) <= 1)), 1L),
         n_dup_ids = vapply(X, function(m) sum(duplicated(rownames(m))), 1L),
         ids_identical_across_blocks = ok_ids, Y_length_matches = ok_y,
         n_per_group = paste(names(table(Y)), table(Y), collapse = "/"))
}

## ---- (4) NEW: DIABLO fit as in the Rmd (tune.block.splsda -> block.splsda -> perf) -------------------------------------
## Reproduces the Rmd block (set.seed(123) before tune and before perf). NOTE: tune and perf use the SAME 45 samples,
## so perf() is NOT an independent validation (see nested CV in analysis-cv-bootstrap.R).
fit_diablo <- function(X, Y, design, ncomp = 2, list.keepX = list(metabolomics = c(5, 15), metagenomics = c(5, 15)),
                       keepX = NULL, folds = 5, nrepeat = 50, dist = "centroids.dist", seed = 123, run_perf = TRUE) {
  tune <- NULL
  if (is.null(keepX)) {                       # keepX = NULL -> tuning by BER (criterion of the original Rmd)
    set.seed(seed)
    tune <- mixOmics::tune.block.splsda(X = X, Y = Y, ncomp = ncomp, test.keepX = list.keepX, design = design,
                                        validation = "Mfold", folds = folds, nrepeat = nrepeat, dist = dist)
    keepX <- tune$choice.keepX
  }
  final <- mixOmics::block.splsda(X = X, Y = Y, ncomp = ncomp, keepX = keepX, design = design)
  perf_obj <- NULL
  if (run_perf) {
    set.seed(seed)
    perf_obj <- mixOmics::perf(final, validation = "Mfold", folds = folds, nrepeat = nrepeat, dist = dist)
  }
  list(tune = tune, final = final, perf = perf_obj, keepX = keepX, design = design,
       params = list(ncomp = ncomp, folds = folds, nrepeat = nrepeat, dist = dist, seed = seed, tuned = is.null(tune) == FALSE))
}

## ---- (5) NEW: selected variables (consolidates sel()/sel_vars()/selv() repeated in >10 scripts) -----------------------
diablo_selected_vars <- function(model, block, comps = 1:2) {
  unique(unlist(lapply(comps, function(cc) rownames(mixOmics::selectVar(model, block = block, comp = cc)[[block]]$value))))
}
## Signature table (Layer, Component, Feature, Loading), same order as 'signature_tbl' of the Rmd
diablo_signature_table <- function(model, blocks = c(metagenomics = "Metagenomics", metabolomics = "Metabolomics"), comps = 1:2) {
  dplyr::bind_rows(lapply(comps, function(cc) dplyr::bind_rows(lapply(names(blocks), function(b) {
    sv <- mixOmics::selectVar(model, block = b, comp = cc)[[b]]
    tibble::tibble(Layer = blocks[[b]], Component = cc, Feature = rownames(sv$value), Loading = as.numeric(sv$value[, 1]))
  }))))
}

## ---- (6) top loadings per block (helper from 2026_00003) ---------------------------------------------------------------
## >>> VERBATIM from Revision_Manuscript/00_original/helpers_from_2026_00003_get_top_taxa_and_spearman_network.R L1-31 (code unmodified; comments in English) >>>
get_top_mgx_loading_taxa <- function(diablo_obj,
                                     block = "metagenomics",
                                     comps = c(1, 2),
                                     top_n = 15) {
  
  loadings_mgx <- diablo_obj$loadings[[block]]
  
  taxa_list <- lapply(comps, function(comp_i) {
    
    data.frame(
      taxon = rownames(loadings_mgx),
      component = paste0("Comp", comp_i),
      loading = loadings_mgx[, comp_i],
      abs_loading = abs(loadings_mgx[, comp_i]),
      stringsAsFactors = FALSE
    ) %>%
      dplyr::arrange(dplyr::desc(abs_loading)) %>%
      dplyr::slice_head(n = top_n)
  })
  
  taxa_df <- dplyr::bind_rows(taxa_list)
  
  # If a taxon appears in comp1 and comp2, keep its largest loading
  taxa_df_unique <- taxa_df %>%
    dplyr::group_by(taxon) %>%
    dplyr::arrange(dplyr::desc(abs_loading), .by_group = TRUE) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup()
  
  return(taxa_df_unique)
}
## <<< end verbatim <<<

## ---- (7) covariate (sex) adjustment with limma; train->test version for CV ---------------------------------------------
## adjust_sex(): uses the 45 samples (descriptive analysis/correlations). adjust_sex_train_apply(): for CV (no leakage).
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/17_sex_adjustment_limma.R L10-19 (code unmodified; comments in English) >>>
adjust_sex <- function(M, sex, grp) {                      # M: samples x features
  des <- model.matrix(~ grp)
  t(limma::removeBatchEffect(t(M), covariates = matrix(sex, ncol = 1, dimnames = list(NULL, "Sex")), design = des))
}
## CV version: coefficients learned on the training set and applied to the test set (without using test labels).
adjust_sex_train_apply <- function(Mtr, sex_tr, grp_tr, Mte, sex_te) {
  fit <- limma::lmFit(t(Mtr), model.matrix(~ grp_tr + sex_tr))
  b <- fit$coefficients[, "sex_tr"]
  list(train = Mtr - outer(sex_tr, b), test = Mte - outer(sex_te, b))
}
## <<< end verbatim <<<
