## =====================================================================================================
## analysis-spearman.R  --  ANALYSIS layer, Spearman branch
## Cross-omic association networks per group (nodes = variables selected by DIABLO), edge table,
## network construction from a rho matrix (top-K / threshold), node metrics, and the full pair table with the CA/NP contrast.
## Requires stats-spearman.R (primitives) and analysis-diablo.R (diablo_selected_vars).
## =====================================================================================================
suppressMessages({ library(tidyverse); library(igraph) })
if (!exists("SEED")) SEED <- 123L

## ---- group-specific Spearman network on DIABLO variables (helper from 2026_00003; used by the Rmd) ------------------------
## >>> VERBATIM from Revision_Manuscript/00_original/helpers_from_2026_00003_get_top_taxa_and_spearman_network.R L33-218 (code unmodified; comments in English) >>>
run_spearman_diablo_network <- function(mgx_clr, meta_mat, metadata, group_value,
                                        diablo_model,
                                        ncomp_use = 1:2,
                                        cor_cutoff = NULL,
                                        fdr_cutoff = NULL,
                                        top_edges = 30) {
  
  samples_keep <- metadata$Codigo_16S[
    metadata$Clasificacion_Anatomia_patologica == group_value
  ]
  
  mgx_g <- mgx_clr[rownames(mgx_clr) %in% samples_keep, , drop = FALSE]
  meta_g <- meta_mat[rownames(meta_mat) %in% samples_keep, , drop = FALSE]
  
  common <- intersect(rownames(mgx_g), rownames(meta_g))
  mgx_g  <- mgx_g[common, , drop = FALSE]
  meta_g <- meta_g[common, , drop = FALSE]
  
  message(group_value, " matched samples: ", nrow(mgx_g))
  
  if (nrow(mgx_g) < 3) {
    stop(paste0("Too few matched samples for group ", group_value))
  }
  
  diablo_mgx_vars <- unique(unlist(lapply(ncomp_use, function(cc) {
    rownames(mixOmics::selectVar(
      diablo_model,
      block = "metagenomics",
      comp = cc
    )$metagenomics$value)
  })))
  
  diablo_meta_vars <- unique(unlist(lapply(ncomp_use, function(cc) {
    rownames(mixOmics::selectVar(
      diablo_model,
      block = "metabolomics",
      comp = cc
    )$metabolomics$value)
  })))
  
  diablo_mgx_vars <- diablo_mgx_vars[diablo_mgx_vars %in% colnames(mgx_g)]
  diablo_meta_vars <- diablo_meta_vars[diablo_meta_vars %in% colnames(meta_g)]
  
  message(group_value, " MGX DIABLO vars found: ", length(diablo_mgx_vars))
  message(group_value, " META DIABLO vars found: ", length(diablo_meta_vars))
  
  if (length(diablo_mgx_vars) == 0 || length(diablo_meta_vars) == 0) {
    stop(paste0("No DIABLO-selected variables found for group ", group_value))
  }
  
  mgx_g  <- as.matrix(mgx_g[, diablo_mgx_vars, drop = FALSE])
  meta_g <- as.matrix(meta_g[, diablo_meta_vars, drop = FALSE])
  
  edge_list <- list()
  k <- 1
  
  for (mgx_var in colnames(mgx_g)) {
    for (meta_var in colnames(meta_g)) {
      
      x <- as.numeric(mgx_g[, mgx_var])
      y <- as.numeric(meta_g[, meta_var])
      
      valid_pair <- all(is.finite(x)) &&
        all(is.finite(y)) &&
        stats::sd(x, na.rm = TRUE) > 0 &&
        stats::sd(y, na.rm = TRUE) > 0
      
      if (valid_pair) {
        ct <- tryCatch(
          suppressWarnings(
            stats::cor.test(
              x,
              y,
              method = "spearman",
              exact = FALSE
            )
          ),
          error = function(e) NULL
        )
        
        if (!is.null(ct)) {
          edge_list[[k]] <- data.frame(
            from = mgx_var,
            to = meta_var,
            weight = as.numeric(ct$estimate),
            p_value = ct$p.value,
            stringsAsFactors = FALSE
          )
          k <- k + 1
        }
      }
    }
  }
  
  if (length(edge_list) == 0) {
    warning(paste0("No valid Spearman pairs for group ", group_value))
    
    return(list(
      graph = igraph::make_empty_graph(),
      edges = data.frame(),
      nodes = data.frame()
    ))
  }
  
  edge_df <- dplyr::bind_rows(edge_list) %>%
    dplyr::mutate(
      p_adj_BH = p.adjust(p_value, method = "BH"),
      sign = dplyr::case_when(
        weight > 0 ~ "Positive",
        weight < 0 ~ "Negative",
        TRUE ~ NA_character_
      ),
      abs_weight = abs(weight)
    )
  
  message(group_value, " valid Spearman pairs before filtering: ", nrow(edge_df))
  
  if (!is.null(cor_cutoff)) {
    edge_df <- edge_df %>%
      dplyr::filter(abs_weight >= cor_cutoff)
  }
  
  if (!is.null(fdr_cutoff)) {
    edge_df <- edge_df %>%
      dplyr::filter(p_adj_BH <= fdr_cutoff)
  }
  
  if (!is.null(top_edges)) {
    edge_df <- edge_df %>%
      dplyr::arrange(dplyr::desc(abs_weight)) %>%
      dplyr::slice_head(n = top_edges)
  }
  
  edge_df <- edge_df %>%
    dplyr::mutate(
      from = paste0("MGX_", from),
      to = paste0("META_", to)
    )
  
  message(group_value, " final edges retained: ", nrow(edge_df))
  
  if (nrow(edge_df) == 0) {
    warning(paste0("No edges retained for group ", group_value))
    
    return(list(
      graph = igraph::make_empty_graph(),
      edges = edge_df,
      nodes = data.frame()
    ))
  }
  
  node_df <- data.frame(
    name = unique(c(edge_df$from, edge_df$to)),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      layer = ifelse(
        grepl("^MGX_", name),
        "Metagenomics",
        "Metabolomics"
      )
    )
  
  g <- igraph::graph_from_data_frame(
    d = edge_df,
    vertices = node_df,
    directed = FALSE
  )
  
  igraph::E(g)$weight_signed <- igraph::E(g)$weight
  igraph::E(g)$weight_abs <- abs(igraph::E(g)$weight)
  
  igraph::V(g)$centrality <- igraph::eigen_centrality(
    g,
    weights = igraph::E(g)$weight_abs
  )$vector
  
  igraph::V(g)$centrality[is.na(igraph::V(g)$centrality)] <- 0
  igraph::V(g)$centrality[is.infinite(igraph::V(g)$centrality)] <- 0
  
  return(list(
    graph = g,
    edges = edge_df,
    nodes = igraph::as_data_frame(g, what = "vertices")
  ))
}
## <<< end verbatim <<<

## ---- top-K edge table (inline block of Rmd 00018) ----------------------------------------------------------------------
## >>> VERBATIM from report_2026_00018_spearman_corr.Rmd L1384-1415 (code unmodified; comments in English) >>>
make_spearman_edge_table <- function(net_obj, group_label, top_n = 30) {
  
  if (is.null(net_obj$edges) || nrow(net_obj$edges) == 0) {
    return(data.frame())
  }
  
  edge_tbl <- net_obj$edges %>%
    dplyr::mutate(
      Group = group_label,
      Taxon = gsub("^MGX_", "", from),
      Metabolite = gsub("^META_", "", to),
      Spearman_rho = weight,
      Abs_Spearman_rho = abs_weight,
      Direction = sign,
      P_value = p_value,
      FDR_BH = p_adj_BH
    ) %>%
    dplyr::arrange(dplyr::desc(Abs_Spearman_rho)) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::select(
      Group,
      Taxon,
      Metabolite,
      Spearman_rho,
      Abs_Spearman_rho,
      Direction,
      P_value,
      FDR_BH
    )
  
  return(edge_tbl)
}
## <<< end verbatim <<<

## ---- network from a rho matrix (taxa x metabolites): top-K |rho| (original rule) or |rho| >= threshold; node metrics ------
## (06_network_bootstrap.R L26-41)
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/06_network_bootstrap.R L26-41 (code unmodified; comments in English) >>>
## network from a rho matrix: top-K |rho| edges (original rule) or |rho| >= thr
net_from <- function(R, K = NULL, thr = NULL) {
  df <- data.frame(taxon = rep(rownames(R), ncol(R)), met = rep(colnames(R), each = nrow(R)), rho = as.vector(R))
  df <- df[order(-abs(df$rho)), ]; df <- if (!is.null(K)) head(df, K) else df[abs(df$rho) >= thr, ]
  df$edge <- paste(df$taxon, df$met, sep = " -- "); df
}
node_metrics <- function(df, all_nodes) {
  cen <- setNames(rep(0, length(all_nodes)), all_nodes); deg <- cen; mod <- NA_real_; ncl <- NA_real_
  if (nrow(df) >= 2) {
    g <- graph_from_data_frame(data.frame(from = df$taxon, to = df$met, w = abs(df$rho)), directed = FALSE)
    ev <- tryCatch(eigen_centrality(g, weights = E(g)$w)$vector, error = function(e) setNames(rep(0, vcount(g)), V(g)$name))
    cen[names(ev)] <- ev; dg <- degree(g); deg[names(dg)] <- dg
    cl <- tryCatch(cluster_fast_greedy(g, weights = E(g)$w), error = function(e) NULL); if (!is.null(cl)) { mod <- modularity(cl); ncl <- length(cl) }
  }
  list(cen = cen, deg = deg, mod = mod, ncl = ncl)
}
## <<< end verbatim <<<

## ---- NEW: network summary (06 L42, with the node sizes as arguments instead of globals) -----------------------------------
net_summary <- function(df, nm, n_tx, n_mt) tibble::tibble(
  n_edges = nrow(df), mean_abs_rho = mean(abs(df$rho)), min_abs_rho = min(abs(df$rho)), frac_positive = mean(df$rho > 0),
  n_nodes = length(unique(c(df$taxon, df$met))), density_selected_pairs = nrow(df) / (n_tx * n_mt), modularity = nm$mod, n_communities = nm$ncl)

## ---- NEW: full table of taxon x metabolite pairs (Phase III) ------------------------------------------------------------
## Explicit hypothesis family: FULL = all prevalence-filtered taxa x all metabolites (BH over all pairs);
## DIABLO = subset in which both nodes were selected (FDR_*_subset reproduces the original supplementary tables).
spearman_pairs_table <- function(Xm, Xe, grp, diablo_mgx = character(0), diablo_met = character(0),
                                 B_perm = 5000L, B_boot = 1000L, seed = SEED, cores = 1L) {
  grp <- as.character(grp)
  stopifnot(identical(rownames(Xm), rownames(Xe)), length(grp) == nrow(Xm), all(c("CA", "NP") %in% grp))
  idx <- list(all = seq_along(grp), CA = which(grp == "CA"), NP = which(grp == "NP")); nn <- sapply(idx, length)
  rho <- lapply(idx, function(i) cor_xy(rank_cols(Xm[i, , drop = FALSE]), rank_cols(Xe[i, , drop = FALSE])))
  part <- partial_spearman_group(Xm, Xe, grp)
  dl <- delta_rho_bw(rho$CA, rho$NP, nn["CA"], nn["NP"])
  p_perm <- perm_delta_rho(Xm, Xe, grp, dl$delta, B = B_perm, seed = seed, cores = cores)
  ci <- boot_rho_ci(Xm, Xe, idx, B = B_boot, seed = seed, cores = cores)
  tx <- colnames(Xm); mt <- colnames(Xe); mk <- function(M) as.vector(M)
  tab <- tibble::tibble(
    taxon = rep(tx, times = length(mt)), metabolite = rep(mt, each = length(tx)),
    n_all = unname(nn["all"]), n_CA = unname(nn["CA"]), n_NP = unname(nn["NP"]),
    rho_all = mk(rho$all), p_all = mk(t_p(rho$all, nn["all"])),
    rho_CA = mk(rho$CA), p_CA = mk(t_p(rho$CA, nn["CA"])), rho_NP = mk(rho$NP), p_NP = mk(t_p(rho$NP, nn["NP"])),
    rho_CA_lo = mk(bw_ci(rho$CA, nn["CA"])$lo), rho_CA_hi = mk(bw_ci(rho$CA, nn["CA"])$hi),
    rho_NP_lo = mk(bw_ci(rho$NP, nn["NP"])$lo), rho_NP_hi = mk(bw_ci(rho$NP, nn["NP"])$hi),
    rho_CA_boot_lo = mk(ci[1, , , 1]), rho_CA_boot_hi = mk(ci[2, , , 1]), rho_NP_boot_lo = mk(ci[1, , , 2]), rho_NP_boot_hi = mk(ci[2, , , 2]),
    rho_partial_group = mk(part$rho), p_partial_group = mk(part$p),
    delta_rho = mk(dl$delta), delta_boot_lo = mk(ci[1, , , 3]), delta_boot_hi = mk(ci[2, , , 3]), p_delta_BW = mk(dl$p), p_delta_perm = mk(p_perm)
  ) %>% dplyr::mutate(
    in_DIABLO_set = taxon %in% diablo_mgx & metabolite %in% diablo_met,
    FDR_CA = p.adjust(p_CA, "BH"), FDR_NP = p.adjust(p_NP, "BH"), FDR_all = p.adjust(p_all, "BH"),
    FDR_delta_perm = p.adjust(p_delta_perm, "BH"), FDR_delta_BW = p.adjust(p_delta_BW, "BH"))
  s <- which(tab$in_DIABLO_set)
  tab$FDR_CA_subset <- NA_real_; tab$FDR_NP_subset <- NA_real_; tab$FDR_delta_perm_subset <- NA_real_
  tab$FDR_CA_subset[s] <- p.adjust(tab$p_CA[s], "BH"); tab$FDR_NP_subset[s] <- p.adjust(tab$p_NP[s], "BH")
  tab$FDR_delta_perm_subset[s] <- p.adjust(tab$p_delta_perm[s], "BH")
  tab <- classify_evidence(tab)
  tab$group_induced <- abs(tab$rho_all) - abs(tab$rho_partial_group)     # >0: pooled correlation partly induced by CA/NP
  tab
}
