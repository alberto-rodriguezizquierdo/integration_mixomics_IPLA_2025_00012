## =====================================================================================================
## plot-cv-bootstrap.R  --  PLOT layer, validation and resampling
## NEW: rewrite as functions of the figure blocks of 09_figures_tables.R (Fig 1, 2, 5) + export utility.
## Each function takes already computed data.frames (stats-cv-bootstrap.R / analysis-cv-bootstrap.R) and returns a ggplot.
## =====================================================================================================
suppressMessages({ library(tidyverse); library(ggplot2); library(patchwork) })

th_cv <- function(base_size = 11) theme_bw(base_size = base_size) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
cols_models <- c("DIABLO (integrated, comp 1-2)" = "#D55E00", "Microbiota only (sPLS-DA)" = "#0072B2", "Metabolomics only (sPLS-DA)" = "#009E73")
cols_CA_NP <- c(CA = "#1F78B4", NP = "#F28E2B")     # CA and NP colours in all manuscript figures (Supp. Fig. 3)

## Exports vector PDF + PNG (configurable dpi)
save_fig <- function(p, path_stem, w, h, dpi = 300) {
  ggplot2::ggsave(paste0(path_stem, ".pdf"), p, width = w, height = h); ggplot2::ggsave(paste0(path_stem, ".png"), p, width = w, height = h, dpi = dpi); invisible(path_stem)
}

## Validated AUROC (out-of-fold, bootstrap CI) against apparent AUROC (training)
## cv: columns model, level, AUROC_mean, AUROC_boot_lo, AUROC_boot_hi [, p_AUROC];  apparent: level, Block, AUROC_apparent_original_def
plot_oof_vs_apparent <- function(cv, apparent = NULL, base_size = 11) {
  short <- c("DIABLO (integrated, comp 1-2)" = "DIABLO", "Microbiota only (sPLS-DA)" = "Metataxonomics only", "Metabolomics only (sPLS-DA)" = "Metabolomics only")
  m <- cv %>% dplyr::filter(model %in% names(cols_models)) %>% dplyr::mutate(mshort = factor(short[model], levels = unname(short)))
  pa <- ggplot(m, aes(mshort, AUROC_mean, colour = model)) + geom_hline(yintercept = 0.5, linetype = 2) +
    geom_pointrange(aes(ymin = AUROC_boot_lo, ymax = AUROC_boot_hi), size = 0.6) + facet_wrap(~level, scales = "free_x") +
    scale_colour_manual(values = cols_models, guide = "none") + coord_cartesian(ylim = c(0.4, 1)) +
    labs(x = NULL, y = "Out-of-fold AUROC (mean, 95% bootstrap CI)", title = "Nested CV, leakage-free") + guides(x = guide_axis(n.dodge = 2)) + th_cv(base_size)
  if (is.null(apparent)) return(pa)
  ap <- apparent %>% dplyr::mutate(Block = dplyr::recode(Block, metagenomics = "Metataxonomics", metabolomics = "Metabolomics"), Block = factor(Block, levels = c("Metataxonomics", "Metabolomics")))
  pb <- ggplot(ap, aes(Block, AUROC_apparent_original_def, fill = Block)) + geom_point(size = 3.5, shape = 21) + geom_hline(yintercept = 0.5, linetype = 2) +
    facet_wrap(~level) + coord_cartesian(ylim = c(0.4, 1)) + scale_fill_manual(values = c("#0072B2", "#009E73"), guide = "none") +
    labs(x = NULL, y = "Apparent (training) AUROC, comp 1", title = "Original: fitted-model scores") + th_cv(base_size)
  (pa + pb + plot_layout(widths = c(1.4, 1))) + patchwork::plot_annotation(tag_levels = "A", tag_suffix = ")")   # panel labels A), B)
}

## Variable selection frequency (top n per level and block). fr: $freq output of feature_selection_stability()
plot_feature_stability <- function(fr, n_top = 12, base_size = 11, model_keep = "diablo") {
  fr <- fr %>% dplyr::filter(model == model_keep) %>% dplyr::group_by(level, block) %>% dplyr::slice_max(freq_any_comp, n = n_top, with_ties = FALSE) %>% dplyr::ungroup()
  fr$lab <- factor(paste(fr$level, fr$block, fr$feature, sep = "|"), levels = rev(unique(paste(fr$level, fr$block, fr$feature, sep = "|"))))
  ggplot(fr, aes(freq_any_comp, lab, fill = block)) + geom_col() + facet_wrap(~paste(level, block), scales = "free_y", ncol = 2) +
    scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) + scale_fill_manual(values = c(metagenomics = "#0072B2", metabolomics = "#009E73"), guide = "none") +
    labs(x = "Selection frequency across training fits", y = NULL, title = "DIABLO feature stability") + th_cv(base_size)
}

## Bootstrap robustness of edges: how often each original top-K edge is re-selected. eb: $edges of network_bootstrap()
plot_edge_bootstrap <- function(eb, base_size = 11) {
  eb <- eb %>% dplyr::filter(in_original_topK)
  ggplot(eb, aes(boot_freq_in_topK, fill = group)) + geom_histogram(bins = 20, position = "dodge") + geom_vline(xintercept = 0.5, linetype = 2) +
    {if ("level" %in% names(eb)) facet_wrap(~level)} + scale_fill_manual(values = cols_CA_NP, name = NULL) +
    labs(x = "Bootstrap frequency of re-selection of each original top-K edge", y = "Edges") + th_cv(base_size)
}

## Null distribution (permutation) against the observed value
plot_permutation_null <- function(null, observed, metric = "AUROC", base_size = 11) {
  ggplot(null, aes(.data[[metric]])) + geom_histogram(bins = 30, fill = "grey70", colour = "white") +
    geom_vline(xintercept = observed, colour = "#D55E00", linewidth = 1) + labs(x = paste("Null", metric), y = "Permutations") + th_cv(base_size)
}
