## =====================================================================================================
## plot-supplementary.R  --  PLOT layer, supplementary
## Bars of rho_CA and rho_NP per pair (one row per pair); asterisk between the bars if the nominal P of the CA-NP contrast < 0.05 (exploratory).
## Manuscript style: CA blue, NP orange (Supp. Fig. 3), legend "Condition", panel labels "A)", "B)".
## Origin: 89_top20_delta_rho_plot.R and 92_node_max_delta.R (NEW wrappers). Requires stats-supplementary.R (tables) and plot-cv-bootstrap.R (save_fig, cols_CA_NP).
## =====================================================================================================
suppressMessages({ library(tidyverse); library(ggplot2); library(patchwork) })

## One panel: dd with label, rho_CA, rho_NP, P_delta (top-to-bottom order)
plot_pair_bars <- function(dd, title = NULL, alpha = 0.05) {
  dd <- dd %>% dplyr::mutate(lab = factor(label, levels = rev(unique(label))))
  lg <- dd %>% dplyr::select(lab, rho_CA, rho_NP) %>% tidyr::pivot_longer(-lab, names_to = "Group", values_to = "rho") %>% dplyr::mutate(Group = sub("rho_", "", Group))
  st <- dd %>% dplyr::filter(P_delta < alpha) %>% dplyr::mutate(ys = ifelse(abs(rho_CA) >= abs(rho_NP), rho_CA, rho_NP), ys = ys + sign(ys) * 0.06)
  ggplot(lg, aes(lab, rho, fill = Group)) + geom_col(position = position_dodge(.8), width = .75) + geom_text(data = st, aes(lab, ys, label = "*"), inherit.aes = FALSE, size = 6, vjust = 0.75) +
    geom_hline(yintercept = 0, linewidth = .3) + coord_flip() + scale_fill_manual(values = cols_CA_NP, name = "Condition") + scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, .5)) +
    labs(title = title, x = NULL, y = "Spearman rho") + theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 10))
}

## Two panels (A family, B genus) from two data.frames with label, rho_CA, rho_NP, P_delta
plot_pair_panels <- function(dd_family, dd_genus) {
  (plot_pair_bars(dd_family, "A) family level") + plot_pair_bars(dd_genus, "B) genus level")) + patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
}

## Fig. 6 / Supp. Fig. 5: top-N distinct pairs (a {node, partner} pair is drawn once). r: output of node_max_delta_table(); figure: "Fig6" | "SuppFig5"
plot_node_max_delta <- function(r, figure, top_n = 20) {
  mk <- function(lv) r %>% dplyr::filter(Figure == figure, Level == lv) %>% dplyr::mutate(key = paste(pmin(node, partner), pmax(node, partner))) %>% dplyr::distinct(key, .keep_all = TRUE) %>%
    dplyr::slice_head(n = top_n) %>% dplyr::mutate(label = paste0(gsub("_", " ", node), " ↔ ", gsub("_", " ", partner)))
  plot_pair_panels(mk("family"), mk("genus"))
}

## Top-N pairs by |Delta rho| over all pairs of Table S3 (not only nodes of Fig. 6). tp: output of top_delta_pairs()
plot_top_delta_pairs <- function(tp) {
  mk <- function(lv) tp %>% dplyr::filter(Level == lv) %>% dplyr::arrange(dplyr::desc(abs(delta))) %>% dplyr::mutate(label = paste0(gsub("_", " ", Taxon), " ↔ ", gsub("_", " ", Metabolite)))
  plot_pair_panels(mk("family"), mk("genus"))
}
