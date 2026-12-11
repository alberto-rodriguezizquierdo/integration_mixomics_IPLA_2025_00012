## =====================================================================================================
## plot-spearman.R  --  PLOT layer, Spearman branch
## plot_spring_network(): draws igraph networks (used by the Rmd for the CA/NP Spearman networks; the name is historical: here
##   no partial correlations are estimated, only the {graph, edges, nodes} object of run_spearman_diablo_network is drawn).
##   VERBATIM from Revision_Manuscript/00_original/plot_functions_2026_00003.R (the R/plot_functions.R version of 20 May 2026 does NOT accept the arguments used by Rmd 00018).
## plot_rho_scatter_CA_NP() and plot_delta_rho_forest(): NEW, from 09_figures_tables.R (Fig 3 and Fig 4).
## run_spring_network() (real SPRING) is NOT in this workflow: Rmd 00018 replaced SPRING by Spearman.
## =====================================================================================================
suppressMessages({ library(tidyverse); library(ggplot2); library(igraph); library(ggraph); library(ggnewscale) })

## >>> VERBATIM from Revision_Manuscript/00_original/plot_functions_2026_00003.R L2585-2901 (code unmodified; comments in English) >>>
plot_spring_network <- function(spring_obj,
                                title = "Cross-omics network",
                                only_cross_layer = TRUE,
                                min_abs_weight = 0,
                                top_edges = NULL,
                                main_component = FALSE,
                                min_component_size = NULL,
                                layout = "fr",
                                layout_weight_power = 0.5,
                                node_alpha = 0.65,
                                node_size_range = c(2.5, 18),
                                label_size = 3.6,
                                label_point_padding = 0.55,
                                label_box_padding = 0.45,
                                label_top_n_centrality = 25,
                                label_min_abs_weight = NULL,
                                show_all_labels = FALSE,
                                cluster_method = "louvain",
                                edge_width_legend = "|Spearman rho|",
                                edge_colour_legend = "Spearman correlation",
                                positive_label = "Positive Spearman",
                                negative_label = "Negative Spearman") {
  
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required.")
  }
  if (!requireNamespace("ggraph", quietly = TRUE)) {
    stop("Package 'ggraph' is required.")
  }
  if (!requireNamespace("tidygraph", quietly = TRUE)) {
    stop("Package 'tidygraph' is required.")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  
  g <- spring_obj$graph
  
  edges_plot <- igraph::as_data_frame(g, what = "edges")
  nodes_plot <- igraph::as_data_frame(g, what = "vertices")
  
  edges_plot <- edges_plot %>%
    dplyr::mutate(
      sign = dplyr::case_when(
        sign %in% c("Positive", "positive", "+", "pos") ~ "Positive",
        sign %in% c("Negative", "negative", "-", "neg") ~ "Negative",
        weight > 0 ~ "Positive",
        weight < 0 ~ "Negative",
        TRUE ~ "Positive"
      ),
      abs_weight = abs(weight)
    )
  
  if (only_cross_layer) {
    edges_plot <- edges_plot %>%
      dplyr::left_join(
        nodes_plot %>% dplyr::select(name, layer_from = layer),
        by = c("from" = "name")
      ) %>%
      dplyr::left_join(
        nodes_plot %>% dplyr::select(name, layer_to = layer),
        by = c("to" = "name")
      ) %>%
      dplyr::filter(layer_from != layer_to) %>%
      dplyr::select(-layer_from, -layer_to)
  }
  
  if (!is.null(min_abs_weight) && min_abs_weight > 0) {
    edges_plot <- edges_plot %>%
      dplyr::filter(abs_weight >= min_abs_weight)
  }
  
  if (!is.null(top_edges)) {
    edges_plot <- edges_plot %>%
      dplyr::arrange(dplyr::desc(abs_weight)) %>%
      dplyr::slice_head(n = top_edges)
  }
  
  if (nrow(edges_plot) == 0) {
    stop("No edges left after applying the selected filters.")
  }
  
  nodes_keep <- unique(c(edges_plot$from, edges_plot$to))
  nodes_plot <- nodes_plot %>%
    dplyr::filter(name %in% nodes_keep)
  
  g_plot <- igraph::graph_from_data_frame(
    d = edges_plot,
    vertices = nodes_plot,
    directed = FALSE
  )
  
  if (main_component && igraph::vcount(g_plot) > 0) {
    comps <- igraph::components(g_plot)
    giant_id <- which.max(comps$csize)
    keep_v <- igraph::V(g_plot)[comps$membership == giant_id]
    g_plot <- igraph::induced_subgraph(g_plot, keep_v)
  }
  
  if (!is.null(min_component_size) && igraph::vcount(g_plot) > 0) {
    comps <- igraph::components(g_plot)
    valid_comps <- which(comps$csize >= min_component_size)
    keep_v <- igraph::V(g_plot)[comps$membership %in% valid_comps]
    g_plot <- igraph::induced_subgraph(g_plot, keep_v)
  }
  
  if (igraph::ecount(g_plot) == 0) {
    stop("No edges left after component filtering.")
  }
  
  igraph::E(g_plot)$abs_weight <- abs(igraph::E(g_plot)$weight)
  
  igraph::E(g_plot)$sign <- ifelse(
    igraph::E(g_plot)$weight > 0,
    "Positive",
    "Negative"
  )
  
  igraph::E(g_plot)$layout_weight <- igraph::E(g_plot)$abs_weight ^ layout_weight_power
  
  if (cluster_method == "fast_greedy") {
    
    cl <- igraph::cluster_fast_greedy(
      g_plot,
      weights = igraph::E(g_plot)$abs_weight
    )
    
  } else if (cluster_method == "louvain") {
    
    cl <- igraph::cluster_louvain(
      g_plot,
      weights = igraph::E(g_plot)$abs_weight
    )
    
  } else if (cluster_method == "walktrap") {
    
    cl <- igraph::cluster_walktrap(
      g_plot,
      weights = igraph::E(g_plot)$abs_weight
    )
    
  } else {
    stop("cluster_method must be 'fast_greedy', 'louvain' or 'walktrap'.")
  }
  
  igraph::V(g_plot)$cluster <- as.factor(igraph::membership(cl))
  
  igraph::V(g_plot)$centrality <- igraph::eigen_centrality(
    g_plot,
    weights = igraph::E(g_plot)$abs_weight
  )$vector
  
  igraph::V(g_plot)$centrality[is.na(igraph::V(g_plot)$centrality)] <- 0
  igraph::V(g_plot)$centrality[is.infinite(igraph::V(g_plot)$centrality)] <- 0
  
  igraph::V(g_plot)$label_clean <- igraph::V(g_plot)$name
  igraph::V(g_plot)$label_clean <- gsub("^MGX_", "", igraph::V(g_plot)$label_clean)
  igraph::V(g_plot)$label_clean <- gsub("^META_", "", igraph::V(g_plot)$label_clean)
  
  nodes_df_tmp <- igraph::as_data_frame(g_plot, what = "vertices")
  edges_df_tmp <- igraph::as_data_frame(g_plot, what = "edges")
  
  strong_edge_nodes <- character(0)
  
  if (!is.null(label_min_abs_weight)) {
    strong_edge_nodes <- edges_df_tmp %>%
      dplyr::filter(abs_weight >= label_min_abs_weight) %>%
      dplyr::select(from, to) %>%
      unlist() %>%
      unique()
  }
  
  top_central_nodes <- nodes_df_tmp %>%
    dplyr::arrange(dplyr::desc(centrality)) %>%
    dplyr::slice_head(n = label_top_n_centrality) %>%
    dplyr::pull(name)
  
  label_nodes <- unique(c(top_central_nodes, strong_edge_nodes))
  
  if (show_all_labels) {
    igraph::V(g_plot)$label_to_show <- igraph::V(g_plot)$label_clean
  } else {
    igraph::V(g_plot)$label_to_show <- ifelse(
      igraph::V(g_plot)$name %in% label_nodes,
      igraph::V(g_plot)$label_clean,
      ""
    )
  }
  
  cluster_levels <- levels(igraph::V(g_plot)$cluster)
  
  cluster_cols <- stats::setNames(
    grDevices::hcl.colors(length(cluster_levels), palette = "Dark 3"),
    cluster_levels
  )
  
  layout_tbl <- ggraph::create_layout(
    tidygraph::as_tbl_graph(g_plot),
    layout = layout,
    weights = igraph::E(g_plot)$layout_weight
  )
  
  p <- ggraph::ggraph(layout_tbl) +
    
    ggraph::geom_edge_link(
      ggplot2::aes(
        edge_colour = sign,
        edge_width = abs_weight
      ),
      alpha = 0.65,
      show.legend = TRUE
    ) +
    
    ggraph::scale_edge_colour_manual(
      values = c(
        "Positive" = "#D73027",
        "Negative" = "#2C7FB8"
      ),
      labels = c(
        "Positive" = positive_label,
        "Negative" = negative_label
      ),
      name = edge_colour_legend
    ) +
    
    ggraph::scale_edge_width(
      range = c(0.2, 2.2),
      name = edge_width_legend
    ) +
    
    ggraph::geom_node_point(
      ggplot2::aes(
        fill = cluster,
        colour = layer,
        size = centrality
      ),
      shape = 21,
      stroke = 1.1,
      alpha = node_alpha,
      show.legend = TRUE
    ) +
    
    ggraph::geom_node_text(
      ggplot2::aes(
        label = label_to_show
      ),
      colour = "black",
      repel = TRUE,
      size = label_size,
      point.padding = grid::unit(label_point_padding, "lines"),
      box.padding = grid::unit(label_box_padding, "lines"),
      segment.alpha = 0.35,
      max.overlaps = Inf,
      show.legend = FALSE
    ) +
    
    ggplot2::scale_fill_manual(
      values = cluster_cols,
      name = "Cluster"
    ) +
    
    ggplot2::scale_colour_manual(
      values = c(
        "Metabolomics" = "#33A02C",
        "Metagenomics" = "#1F78B4"
      ),
      name = "Layer"
    ) +
    
    ggplot2::scale_size(
      range = node_size_range,
      name = "Eigenvector centrality"
    ) +
    
    ggplot2::guides(
      edge_colour = ggplot2::guide_legend(order = 1),
      edge_width  = ggplot2::guide_legend(order = 2),
      size        = ggplot2::guide_legend(order = 3),
      
      fill = ggplot2::guide_legend(
        order = 4,
        title = "Cluster",
        override.aes = list(
          shape = 21,
          colour = "black",
          alpha = 0.85,
          size = 5
        )
      ),
      
      colour = ggplot2::guide_legend(
        order = 5,
        title = "Layer",
        override.aes = list(
          shape = 21,
          fill = "white",
          alpha = 1,
          size = 5,
          stroke = 1.2
        )
      )
    ) +
    
    ggplot2::theme_void() +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      legend.position = "right",
      legend.box = "vertical",
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = 15
      )
    )
  
  return(p)
}
## <<< end verbatim <<<

## ---- NEW: rho_CA vs rho_NP per pair, coloured by evidence class (A/B/C) ------------------------------------------
plot_rho_scatter_CA_NP <- function(pairs, title = NULL, base_size = 11) {
  d <- pairs %>% dplyr::mutate(cls = factor(substr(evidence_class, 1, 1), levels = c("A", "B", "C"),
         labels = c("A: within-group FDR<0.05", "B: between-group FDR<0.05", "C: exploratory")))
  ggplot(d, aes(rho_NP, rho_CA, colour = cls)) +
    geom_point(data = subset(d, cls == "C: exploratory"), alpha = 0.25, size = 0.8) +
    geom_point(data = subset(d, cls != "C: exploratory"), size = 2) +
    geom_abline(linetype = 2) + coord_equal() +
    scale_colour_manual(values = c("#D55E00", "#CC79A7", "grey60"), name = NULL, drop = FALSE) +
    labs(x = "Spearman rho in NP", y = "Spearman rho in CA", title = title) +
    theme_bw(base_size = base_size) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
}

## ---- NEW: Delta_rho with bootstrap CI for selected pairs (forest) --------------------------------------------------------
plot_delta_rho_forest <- function(dd, base_size = 11) {
  dd <- dd %>% dplyr::mutate(lab = factor(paste(taxon, "-", metabolite), levels = rev(unique(paste(taxon, "-", metabolite)))))
  ggplot(dd, aes(delta_rho, lab, colour = FDR_delta_perm < 0.05)) + geom_vline(xintercept = 0, linetype = 2) +
    geom_pointrange(aes(xmin = delta_boot_lo, xmax = delta_boot_hi)) +
    scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#D55E00"), labels = c("FDR >= 0.05 (exploratory)", "FDR < 0.05"), name = NULL) +
    labs(x = "Delta rho = rho_CA - rho_NP (95% percentile bootstrap CI)", y = NULL) +
    theme_bw(base_size = base_size) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
}
