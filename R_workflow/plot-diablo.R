## =====================================================================================================
## plot-diablo.R  --  PLOT layer, DIABLO branch
## Contents: formatting utilities (collapse_or_none, fmt_num, safe_ncomp), CIM (cimDiablo_data, plot_cim_diablo_plotly,
## cimDiabloPlot, cimDiabloPlotggplot), pairs/indiv/loadings (plotDiabloPairsGGplot, plotIndivGGplot, plotLoadingsGGplot),
## relevance network (networkGGplot), circos (circosPlotGGplot) and ROC curve (plot_diablo_roc_auc).
## All the code is VERBATIM. VERSIONS (each function/pair is taken WHOLE from ONE version, without mixing lines):
##   * DIABLO plots (cimDiablo*, plotIndiv/Loadings/Pairs, networkGGplot, circosPlotGGplot): Revision_Manuscript/00_original/plot_functions_2026_00003.R
##     (version used by report_2026_00035_revised_figures.Rmd, which contains plot_spring_network with the arguments of Rmd 00018);
##   * plot_diablo_roc_auc: R/plot_functions.R (manuscript version of 20 May 2026), pair of compute_diablo_roc_auc() in stats-diablo.R.
##     That pair uses 'positive_class' (singular), like the revision scripts; the 2026_00003 version changes to 'positive_classes'.
## NOTE: plot_diablo_roc_auc() draws the APPARENT AUROC computed by compute_diablo_roc_auc() (stats-diablo.R).
## =====================================================================================================
suppressMessages({ library(tidyverse); library(ggplot2); library(patchwork); library(plotly); library(ggdendro); library(RColorBrewer) })

## >>> VERBATIM from Revision_Manuscript/00_original/plot_functions_2026_00003.R L3-17 (code unmodified; comments in English) >>>
collapse_or_none <- function(x, n = 5) {
  x <- x[!is.na(x) & x != ""]
  x <- unique(as.character(x))
  if (length(x) == 0) {
    return("no features identified")
  }
  paste(utils::head(x, n), collapse = ", ")
}
fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), NA, formatC(x, format = "f", digits = digits))
}
safe_ncomp <- function(model) {
  if (!is.null(model$ncomp)) return(model$ncomp)
  return(NA)
}
## <<< end verbatim <<<

## >>> VERBATIM from Revision_Manuscript/00_original/plot_functions_2026_00003.R L22-2472 (code unmodified; comments in English) >>>
cimDiablo_data <- function(object,
                           comp = NULL,
                           clip = 2,
                           cluster_rows = TRUE,
                           cluster_cols = TRUE,
                           dist_rows = "euclidean",
                           dist_cols = "euclidean",
                           hclust_method = "complete") {
  if (!is(object, "block.splsda")) {
    stop("cimDiablo_data is only available for 'block.splsda' objects")
  }
  
  if (length(object$X) <= 1) {
    stop("This function is only available when there are at least 2 X blocks")
  }
  
  ncomp <- min(object$ncomp)
  
  if (is.null(comp)) {
    comp <- seq_len(ncomp)
  } else {
    comp <- unique(as.integer(comp))
    if (any(is.na(comp)) || any(comp < 1) || any(comp > ncomp)) {
      stop("invalid value for 'comp'.", call. = FALSE)
    }
  }
  
  X <- object$X
  Y <- object$Y
  
  indY <- object$indY
  loadings <- c(object$loadings[-indY], object$loadings[indY])
  
  loadings <- lapply(loadings, function(x) x[, comp, drop = FALSE])
  
  keepA <- lapply(loadings, function(x) {
    apply(abs(x), 1, sum) > 0
  })
  
  XDatList <- mapply(
    function(x, keep) x[, keep, drop = FALSE],
    x = X,
    keep = keepA[-length(keepA)],
    SIMPLIFY = FALSE
  )
  
  XDat <- do.call(cbind, XDatList)
  
  XDat[XDat > clip] <- clip
  XDat[XDat < -clip] <- -clip
  
  VarLabels <- factor(
    rep(names(X), sapply(keepA[-length(keepA)], sum)),
    levels = names(X)
  )
  
  RowLabels <- Y
  
  row_order <- seq_len(nrow(XDat))
  col_order <- seq_len(ncol(XDat))
  row_hc <- NULL
  col_hc <- NULL
  
  if (cluster_rows && nrow(XDat) > 1) {
    row_hc <- hclust(dist(XDat, method = dist_rows), method = hclust_method)
    row_order <- row_hc$order
  }
  
  if (cluster_cols && ncol(XDat) > 1) {
    col_hc <- hclust(dist(t(XDat), method = dist_cols), method = hclust_method)
    col_order <- col_hc$order
  }
  
  XDat_ord <- XDat[row_order, col_order, drop = FALSE]
  
  list(
    matrix = XDat_ord,                         # samples x variables
    matrix_t = t(XDat_ord),                   # variables x samples
    matrix_unordered = XDat,
    row_labels = RowLabels[row_order],        # class per sample
    col_block_labels = VarLabels[col_order],  # block per variable
    row_order = row_order,
    col_order = col_order,
    row_hclust = row_hc,
    col_hclust = col_hc,
    selected_features = lapply(XDatList, colnames),
    selected_features_ordered = colnames(XDat_ord),
    sample_names_ordered = rownames(XDat_ord),
    feature_names_ordered = rownames(t(XDat_ord)),
    comp = comp
  )
}

plot_cim_diablo_plotly <- function(
    cim_dat,
    group_colors = c(Control = "#F28E2B", Polyps = "#4E79A7"),
    block_colors = c(metagenomics = "#2C7FB8", metabolomics = "#33A02C")
) {
  mat <- cim_dat$matrix_t  # variables x samples
  
  empty_plot <- function() {
    plotly::plot_ly(
      x = numeric(0),
      y = numeric(0),
      type = "scatter",
      mode = "markers",
      showlegend = FALSE,
      hoverinfo = "none"
    ) %>%
      plotly::layout(
        xaxis = list(visible = FALSE),
        yaxis = list(visible = FALSE),
        paper_bgcolor = "white",
        plot_bgcolor = "white",
        margin = list(l = 0, r = 0, t = 0, b = 0)
      )
  }
  
  dendro_to_plotly <- function(hc, axis = c("column", "row")) {
    axis <- match.arg(axis)
    
    if (is.null(hc)) {
      return(empty_plot())
    }
    
    dd <- ggdendro::dendro_data(as.dendrogram(hc), type = "rectangle")
    seg <- dd$segments
    
    x_vals <- c(rbind(seg$x, seg$xend, NA))
    y_vals <- c(rbind(seg$y, seg$yend, NA))
    
    if (axis == "column") {
      plotly::plot_ly(
        x = x_vals,
        y = y_vals,
        type = "scatter",
        mode = "lines",
        line = list(color = "black", width = 1),
        hoverinfo = "none",
        showlegend = FALSE
      ) %>%
        plotly::layout(
          xaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE),
          yaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE),
          paper_bgcolor = "white",
          plot_bgcolor = "white",
          margin = list(l = 0, r = 0, t = 0, b = 0)
        )
    } else {
      plotly::plot_ly(
        x = y_vals,
        y = x_vals,
        type = "scatter",
        mode = "lines",
        line = list(color = "black", width = 1),
        hoverinfo = "none",
        showlegend = FALSE
      ) %>%
        plotly::layout(
          xaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, autorange = "reversed", fixedrange = TRUE),
          yaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE),
          paper_bgcolor = "white",
          plot_bgcolor = "white",
          margin = list(l = 0, r = 0, t = 0, b = 0)
        )
    }
  }
  
  p_col_dend <- dendro_to_plotly(cim_dat$row_hclust, axis = "column")
  p_row_dend <- dendro_to_plotly(cim_dat$col_hclust, axis = "row")
  
  grp_levels <- names(group_colors)
  grp_num <- matrix(
    as.numeric(factor(cim_dat$row_labels, levels = grp_levels)),
    nrow = 1
  )
  
  p_top_annot <- plotly::plot_ly(
    z = grp_num,
    x = colnames(mat),
    y = "Group",
    type = "heatmap",
    colorscale = list(
      c(0, unname(group_colors[1])),
      c(1, unname(group_colors[length(group_colors)]))
    ),
    zmin = 1,
    zmax = max(2, length(group_colors)),
    showscale = FALSE,
    hoverinfo = "none"
  ) %>%
    plotly::layout(
      xaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE),
      yaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE),
      paper_bgcolor = "white",
      plot_bgcolor = "white",
      margin = list(l = 0, r = 0, t = 0, b = 0)
    )
  
  blk_levels <- names(block_colors)
  blk_num <- matrix(
    as.numeric(factor(cim_dat$col_block_labels, levels = blk_levels)),
    ncol = 1
  )
  
  p_left_annot <- plotly::plot_ly(
    z = blk_num,
    x = "Block",
    y = rownames(mat),
    type = "heatmap",
    colorscale = list(
      c(0, unname(block_colors[1])),
      c(1, unname(block_colors[length(block_colors)]))
    ),
    zmin = 1,
    zmax = max(2, length(block_colors)),
    showscale = FALSE,
    hoverinfo = "none"
  ) %>%
    plotly::layout(
      xaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE),
      yaxis = list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, autorange = "reversed"),
      paper_bgcolor = "white",
      plot_bgcolor = "white",
      margin = list(l = 0, r = 0, t = 0, b = 0)
    )
  
  # full names in a separate column
  p_ylabels <- plotly::plot_ly(
    x = rep(1, nrow(mat)),
    y = rownames(mat),
    type = "scatter",
    mode = "text",
    text = rownames(mat),
    textposition = "middle left",
    textfont = list(size = 11, color = "black"),
    hoverinfo = "none",
    showlegend = FALSE
  ) %>%
    plotly::layout(
      xaxis = list(
        visible = FALSE,
        range = c(0.95, 1.8),
        fixedrange = TRUE
      ),
      yaxis = list(
        autorange = "reversed",
        showticklabels = FALSE,
        showgrid = FALSE,
        zeroline = FALSE,
        fixedrange = TRUE
      ),
      paper_bgcolor = "white",
      plot_bgcolor = "white",
      margin = list(l = 0, r = 0, t = 0, b = 0)
    )
  
  hover_mat <- matrix("", nrow = nrow(mat), ncol = ncol(mat))
  for (i in seq_len(nrow(mat))) {
    for (j in seq_len(ncol(mat))) {
      hover_mat[i, j] <- paste0(
        "Feature: ", rownames(mat)[i],
        "<br>Sample: ", colnames(mat)[j],
        "<br>Value: ", round(mat[i, j], 3),
        "<br>Block: ", as.character(cim_dat$col_block_labels[i]),
        "<br>Group: ", as.character(cim_dat$row_labels[j])
      )
    }
  }
  
  p_heat <- plotly::plot_ly(
    z = mat,
    x = colnames(mat),
    y = rownames(mat),
    type = "heatmap",
    text = hover_mat,
    hoverinfo = "text",
    colorscale = list(
      c(0.00, "#5E4FA2"),
      c(0.20, "#3288BD"),
      c(0.40, "#99D594"),
      c(0.50, "#FFFFBF"),
      c(0.60, "#FEE08B"),
      c(0.80, "#F46D43"),
      c(1.00, "#9E0142")
    ),
    zmin = -2,
    zmax = 2,
    colorbar = list(
      title = "Value",
      len = 0.55,
      thickness = 14,
      x = 1.03,
      y = 0.42
    )
  ) %>%
    plotly::layout(
      xaxis = list(
        tickangle = 90,
        showgrid = FALSE,
        zeroline = FALSE,
        fixedrange = TRUE
      ),
      yaxis = list(
        autorange = "reversed",
        showticklabels = FALSE,
        showgrid = FALSE,
        zeroline = FALSE,
        fixedrange = TRUE
      ),
      paper_bgcolor = "white",
      plot_bgcolor = "white",
      margin = list(l = 0, r = 10, t = 10, b = 80)
    )
  
  p_empty <- empty_plot()
  
  fig <- plotly::subplot(
    p_empty,    p_empty,   p_col_dend,  p_empty,
    p_empty,    p_empty,   p_top_annot, p_empty,
    p_row_dend, p_ylabels, p_heat,      p_left_annot,
    nrows = 3,
    widths = c(0.16, 0.28, 0.50, 0.06),
    heights = c(0.16, 0.04, 0.80),
    margin = 0.001
  ) %>%
    plotly::layout(
      showlegend = FALSE,
      paper_bgcolor = "white",
      plot_bgcolor = "white",
      margin = list(l = 10, r = 180, t = 20, b = 20),
      annotations = c(
        list(
          x = 1.12, y = 0.98, xref = "paper", yref = "paper",
          text = "<b>Groups</b>",
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 12, color = "black")
        ),
        list(
          x = 1.12, y = 0.94, xref = "paper", yref = "paper",
          text = paste0("<span style='color:", unname(group_colors[1]), "'>■</span> ", names(group_colors)[1]),
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 11, color = "black")
        ),
        list(
          x = 1.12, y = 0.90, xref = "paper", yref = "paper",
          text = paste0("<span style='color:", unname(group_colors[2]), "'>■</span> ", names(group_colors)[2]),
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 11, color = "black")
        ),
        list(
          x = 1.12, y = 0.82, xref = "paper", yref = "paper",
          text = "<b>Blocks</b>",
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 12, color = "black")
        ),
        list(
          x = 1.12, y = 0.78, xref = "paper", yref = "paper",
          text = paste0("<span style='color:", unname(block_colors[1]), "'>■</span> ", names(block_colors)[1]),
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 11, color = "black")
        ),
        list(
          x = 1.12, y = 0.74, xref = "paper", yref = "paper",
          text = paste0("<span style='color:", unname(block_colors[2]), "'>■</span> ", names(block_colors)[2]),
          showarrow = FALSE, xanchor = "left", yanchor = "top",
          align = "left", font = list(size = 11, color = "black")
        )
      )
    )
  
  fig
}



cimDiabloPlot = function(object,
                         color = NULL,
                         color.Y,
                         color.blocks,
                         comp = NULL,
                         margins = c(2, 15),
                         legend.position = "topright",
                         transpose = FALSE,
                         row.names = TRUE,
                         col.names = TRUE,
                         size.legend = 1.5,
                         cexRow = 1,
                         cexCol = 1,
                         ...)
{
  # check input object
  if (!is(object, "block.splsda"))
    stop("cimDiablo is only available for 'block.splsda' objects")
  
  if (length(object$X) <= 1)
    stop("This function is only available when there are more than 3 blocks")
  # so 2 blocks in X + the outcome Y
  
  ncomp = min(object$ncomp)
  #-- comp
  if (is.null(comp))
  {
    comp = 1:ncomp
  }
  if (length(comp) > 1) {
    comp = unique(comp)
    if (!is.numeric(comp) || any(comp < 1))
      stop("invalid vector for 'comp'.", call. = FALSE)
    if (any(comp > ncomp))
      stop("the elements of 'comp' must be <= ",
           ncomp,
           ".",
           call. = FALSE)
  }
  
  if (length(comp) == 1) {
    if (is.null(comp) || !is.numeric(comp) || comp <= 0 || comp > ncomp)
      stop("invalid value for 'comp'.", call. = FALSE)
    comp = c(comp, comp)
  }
  
  comp = round(comp)
  
  # color
  if (missing(color.Y))
  {
    color.Y = color.mixo(1:nlevels(object$Y))
  } else {
    if (length(color.Y) != nlevels(object$Y))
      stop("'color.Y' needs to be of length ", nlevels(object$Y))
  }
  
  
  if (missing(color.blocks))
  {
    color.blocks = brewer.pal(n = 12, name = 'Paired')[seq(2, 12, by = 2)]
  } else {
    if (length(color.blocks) != length(object$X))
      stop("'color.blocks' needs to be of length ", length(object$X))
  }
  
  X = object$X
  Y = object$Y
  
  # need to reorder variates and loadings to put 'Y' in last
  indY = object$indY
  object$variates = c(object$variates[-indY], object$variates[indY])
  object$loadings = c(object$loadings[-indY], object$loadings[indY])
  
  # reducing loadings for ncomp
  object$loadings = lapply(object$loadings, function(x) {
    x[, comp, drop = FALSE]
  })
  
  keepA = lapply(object$loadings, function(i)
    apply(abs(i), 1, sum) > 0)
  
  XDatList = mapply(function(x, y) {
    x[, y, drop = FALSE]
  },
  x = X,
  y = keepA[-length(keepA)],
  SIMPLIFY = FALSE)
  
  XDat = do.call(cbind, XDatList)
  XDat[which(XDat > 2)] = 2
  XDat[which(XDat < -2)] = -2
  
  VarLabels = factor(rep(names(X), lapply(keepA[-length(keepA)], sum)),
                     levels = names(X))
  
  ## Plot heatmap
  opar = par()[!names(par()) %in% c("cin", "cra", "csi", "cxy", "din", "page")]
  par(mfrow = c(1, 1))
  
  res <- mixOmics::cim(
    XDat,
    transpose = transpose,
    color = color,
    row.names = row.names,
    col.names = col.names,
    row.cex = cexRow,
    col.cex = cexCol,
    col.sideColors = color.blocks[as.numeric(VarLabels)],
    row.sideColors = color.Y[as.numeric(Y)],
    margins = margins,
    ...
  )
  
  if (!transpose)
  {
    legend(
      legend.position,
      c("Rows", c(
        levels(Y)[order(levels(Y))], "", "Columns", names(X)
      )),
      col = c(1, color.Y, 1, 1,
              color.blocks[1:nlevels(VarLabels)][match(levels(VarLabels), names(X))]),
      pch = c(NA, rep(19, nlevels(Y)), NA, NA, rep(19, nlevels(VarLabels))),
      bty = "n",
      cex = size.legend,
      text.font = c(2, rep(1, nlevels(Y)), NA, 2, rep(1, nlevels(VarLabels)))
    )
    
  } else {
    # if transpose == TRUE, rows and columns must be switched
    legend(
      legend.position,
      c("Rows", names(X), "", "Columns", c(levels(Y)[order(levels(Y))])),
      col = c(1, color.blocks[1:nlevels(VarLabels)][match(levels(VarLabels), names(X))],
              1, 1, color.Y),
      pch = c(NA, rep(19, nlevels(VarLabels)), NA, NA, rep(19, nlevels(Y))),
      bty = "n",
      cex = size.legend,
      text.font = c(2, rep(1, nlevels(VarLabels)), NA, 2, rep(1, nlevels(Y)))
    )
    
  }
  
  par(opar)
  
  return(invisible(res))
}



cimDiabloPlotggplot = function(object,
                               color = NULL,
                               color.Y,
                               color.blocks,
                               comp = NULL,
                               margins = c(2, 15),
                               legend.position = "topright",
                               transpose = FALSE,
                               row.names = TRUE,
                               col.names = TRUE,
                               size.legend = 1.5,
                               cexRow = 1,
                               cexCol = 1,
                               engine = c("base", "ggplot"),
                               cluster.samples = TRUE,
                               ...)
{
  engine <- match.arg(engine)
  
  if (!is(object, "block.splsda"))
    stop("cimDiablo is only available for 'block.splsda' objects")
  
  if (length(object$X) <= 1)
    stop("This function is only available when there are more than 3 blocks")
  
  ncomp = min(object$ncomp)
  
  if (is.null(comp)) {
    comp = 1:ncomp
  }
  if (length(comp) > 1) {
    comp = unique(comp)
    if (!is.numeric(comp) || any(comp < 1))
      stop("invalid vector for 'comp'.", call. = FALSE)
    if (any(comp > ncomp))
      stop("the elements of 'comp' must be <= ", ncomp, ".", call. = FALSE)
  }
  
  if (length(comp) == 1) {
    if (is.null(comp) || !is.numeric(comp) || comp <= 0 || comp > ncomp)
      stop("invalid value for 'comp'.", call. = FALSE)
    comp = c(comp, comp)
  }
  
  comp = round(comp)
  
  if (missing(color.Y)) {
    color.Y = color.mixo(1:nlevels(object$Y))
  } else {
    if (length(color.Y) != nlevels(object$Y))
      stop("'color.Y' needs to be of length ", nlevels(object$Y))
  }
  
  if (missing(color.blocks)) {
    if (!requireNamespace("RColorBrewer", quietly = TRUE))
      stop("Package 'RColorBrewer' is required for default color.blocks.")
    color.blocks = RColorBrewer::brewer.pal(n = 12, name = "Paired")[seq(2, 12, by = 2)]
  } else {
    if (length(color.blocks) != length(object$X))
      stop("'color.blocks' needs to be of length ", length(object$X))
  }
  
  X = object$X
  Y = object$Y
  
  indY = object$indY
  object$variates = c(object$variates[-indY], object$variates[indY])
  object$loadings = c(object$loadings[-indY], object$loadings[indY])
  
  object$loadings = lapply(object$loadings, function(x) {
    x[, comp, drop = FALSE]
  })
  
  keepA = lapply(object$loadings, function(i)
    apply(abs(i), 1, sum) > 0)
  
  XDatList = mapply(function(x, y) {
    x[, y, drop = FALSE]
  },
  x = X,
  y = keepA[-length(keepA)],
  SIMPLIFY = FALSE)
  
  XDat = do.call(cbind, XDatList)
  XDat[XDat > 2] = 2
  XDat[XDat < -2] = -2
  
  VarLabels = factor(
    rep(names(X), lapply(keepA[-length(keepA)], sum)),
    levels = names(X)
  )
  
  if (engine == "base") {
    opar = par(no.readonly = TRUE)
    on.exit(par(opar), add = TRUE)
    par(mfrow = c(1, 1))
    
    res <- mixOmics::cim(
      XDat,
      transpose = transpose,
      color = color,
      row.names = row.names,
      col.names = col.names,
      row.cex = cexRow,
      col.cex = cexCol,
      col.sideColors = color.blocks[as.numeric(VarLabels)],
      row.sideColors = color.Y[as.numeric(Y)],
      margins = margins,
      ...
    )
    
    if (!transpose) {
      legend(
        legend.position,
        c("Rows", c(levels(Y)[order(levels(Y))], "", "Columns", names(X))),
        col = c(1, color.Y, 1, 1,
                color.blocks[1:nlevels(VarLabels)][match(levels(VarLabels), names(X))]),
        pch = c(NA, rep(19, nlevels(Y)), NA, NA, rep(19, nlevels(VarLabels))),
        bty = "n",
        cex = size.legend,
        text.font = c(2, rep(1, nlevels(Y)), NA, 2, rep(1, nlevels(VarLabels)))
      )
      
    } else {
      legend(
        legend.position,
        c("Rows", names(X), "", "Columns", c(levels(Y)[order(levels(Y))])),
        col = c(1,
                color.blocks[1:nlevels(VarLabels)][match(levels(VarLabels), names(X))],
                1, 1, color.Y),
        pch = c(NA, rep(19, nlevels(VarLabels)), NA, NA, rep(19, nlevels(Y))),
        bty = "n",
        cex = size.legend,
        text.font = c(2, rep(1, nlevels(VarLabels)), NA, 2, rep(1, nlevels(Y)))
      )
    }
    
    return(invisible(res))
  }
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  if (!requireNamespace("ggdendro", quietly = TRUE)) stop("Package 'ggdendro' is required.")
  if (!requireNamespace("reshape2", quietly = TRUE)) stop("Package 'reshape2' is required.")
  if (!requireNamespace("cowplot", quietly = TRUE)) stop("Package 'cowplot' is required.")
  if (!requireNamespace("scales", quietly = TRUE)) stop("Package 'scales' is required.")
  
  library(ggplot2)
  library(ggdendro)
  library(reshape2)
  library(cowplot)
  
  # rows = features ; columns = samples
  mat <- t(XDat)
  
  # Clustering of the variables
  row_hc <- hclust(dist(mat))
  row_ord <- rownames(mat)[row_hc$order]
  
  # Group of each sample
  sample_groups <- Y[match(colnames(mat), rownames(XDat))]
  
  if (cluster.samples) {
    
    # Conventional clustering of the samples
    col_hc <- hclust(dist(t(mat)))
    col_ord <- colnames(mat)[col_hc$order]
    
  } else {
    
    # No clustering: samples grouped by the factor Y
    col_hc <- NULL
    
    col_ord <- colnames(mat)[
      order(
        factor(sample_groups, levels = levels(Y)),
        seq_along(sample_groups)
      )
    ]
  }
  
  mat <- mat[row_ord, col_ord, drop = FALSE]
  
  row_blocks <- VarLabels[match(row_ord, colnames(XDat))]
  col_groups <- Y[match(col_ord, rownames(XDat))]
  
  df_heat <- reshape2::melt(mat)
  colnames(df_heat) <- c("feature", "sample", "value")
  df_heat$feature <- factor(df_heat$feature, levels = row_ord)
  df_heat$sample  <- factor(df_heat$sample, levels = col_ord)
  
  df_top <- data.frame(
    sample = factor(col_ord, levels = col_ord),
    strip = 1,
    group = factor(col_groups, levels = levels(Y))
  )
  
  df_left <- data.frame(
    feature = factor(row_ord, levels = row_ord),
    strip = 1,
    block = factor(row_blocks, levels = names(X))
  )
  
  df_row_labels <- data.frame(
    feature = factor(row_ord, levels = row_ord),
    x = 1,
    lab = row_ord
  )
  
  df_col_labels <- data.frame(
    sample = factor(col_ord, levels = col_ord),
    y = 1,
    lab = col_ord
  )
  
  if (is.null(color)) {
    color <- grDevices::colorRampPalette(
      c("#5e4fa2", "#3288bd", "#99d594", "#ffffbf", "#fdae61", "#d53e4f", "#9e0142")
    )(100)
  }
  
  col_group_map <- stats::setNames(color.Y, levels(Y))
  col_block_map <- stats::setNames(color.blocks[seq_along(names(X))], names(X))
  
  if (cluster.samples) {
    
    dcol <- ggdendro::dendro_data(
      as.dendrogram(col_hc),
      type = "rectangle"
    )
    
    dcol_seg <- ggdendro::segment(dcol)
    n_col <- length(col_ord)
    
    p_top_dend <- ggplot(dcol_seg) +
      geom_segment(
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend
        ),
        linewidth = 0.25
      ) +
      scale_x_continuous(
        limits = c(0.5, n_col + 0.5),
        expand = c(0, 0)
      ) +
      theme_void() +
      theme(
        plot.margin = margin(0, 0, 0, 0)
      )
    
  } else {
    
    # Empty panel when the samples are not grouped by dendrogram
    p_top_dend <- ggplot() +
      theme_void() +
      theme(
        plot.margin = margin(0, 0, 0, 0)
      )
  }
  
  drow <- ggdendro::dendro_data(as.dendrogram(row_hc), type = "rectangle")
  drow_seg <- ggdendro::segment(drow)
  n_row <- length(row_ord)
  
  p_left_dend <- ggplot(drow_seg) +
    geom_segment(
      aes(
        x = y,
        y = n_row + 1 - x,
        xend = yend,
        yend = n_row + 1 - xend
      ),
      linewidth = 0.25
    ) +
    scale_y_continuous(limits = c(0.5, n_row + 0.5), expand = c(0, 0)) +
    scale_x_reverse(expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
  
  p_top_annot <- ggplot(df_top, aes(x = sample, y = strip, fill = group)) +
    geom_tile() +
    scale_fill_manual(values = col_group_map, drop = FALSE) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )
  
  p_left_annot <- ggplot(df_left, aes(x = strip, y = feature, fill = block)) +
    geom_tile() +
    scale_y_discrete(limits = rev(row_ord)) +
    scale_fill_manual(values = col_block_map, drop = FALSE) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )
  
  p_row_labels <- ggplot(df_row_labels, aes(x = x, y = feature, label = lab)) +
    geom_text(
      hjust = 1,
      size = 3.2 * cexRow
    ) +
    scale_y_discrete(limits = rev(row_ord)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )
  
  # heatmap WITHOUT Y or X labels and WITHOUT internal legend
  p_heat <- ggplot(df_heat, aes(x = sample, y = feature, fill = value)) +
    geom_tile() +
    scale_y_discrete(limits = rev(row_ord)) +
    scale_fill_gradientn(
      colours = color,
      limits = c(-2, 2),
      oob = scales::squish,
      name = "Value"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.title = element_blank(),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )
  
  p_col_labels <- ggplot(df_col_labels, aes(x = sample, y = y, label = lab)) +
    geom_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 3.2 * cexCol
    ) +
    scale_x_discrete(limits = col_ord) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0)
    )
  
  # legend separated from the heatmap
  p_value_leg_src <- ggplot(df_heat, aes(x = sample, y = feature, fill = value)) +
    geom_tile() +
    scale_y_discrete(limits = rev(row_ord)) +
    scale_fill_gradientn(
      colours = color,
      limits = c(-2, 2),
      oob = scales::squish,
      name = "Value"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    )
  
  leg_value <- cowplot::get_legend(p_value_leg_src)
  
  # Rows = omics blocks
  df_leg_rows <- data.frame(
    block = factor(names(X), levels = names(X)),
    x = 1,
    y = seq_along(names(X))
  )
  
  p_rows_leg_src <- ggplot(df_leg_rows, aes(x = x, y = y, colour = block)) +
    geom_point(size = 3) +
    scale_colour_manual(
      values = col_block_map,
      name = "Rows",
      drop = FALSE
    ) +
    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9)
    )
  
  leg_rows <- cowplot::get_legend(p_rows_leg_src)
  
  
  # Columns = sample groups
  df_leg_cols <- data.frame(
    group = factor(levels(Y), levels = levels(Y)),
    x = 1,
    y = seq_along(levels(Y))
  )
  
  p_cols_leg_src <- ggplot(df_leg_cols, aes(x = x, y = y, colour = group)) +
    geom_point(size = 3) +
    scale_colour_manual(
      values = col_group_map,
      name = "Columns",
      drop = FALSE
    ) +
    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9)
    )
  
  leg_cols <- cowplot::get_legend(p_cols_leg_src)
  
  
  p_leg <- cowplot::plot_grid(
    leg_rows,
    leg_value,
    leg_cols,
    ncol = 1,
    rel_heights = c(1, 1, 1),
    align = "v"
  )
  
  # widths: left dendrogram | block bar | row labels | actual heatmap | legends
  w1 <- 0.22
  w2 <- 0.025
  w3 <- 0.20
  w4 <- 0.42
  w5 <- 0.135
  
  top_dend_row <- cowplot::plot_grid(
    NULL, NULL, NULL, p_top_dend, NULL,
    nrow = 1,
    rel_widths = c(w1, w2, w3, w4, w5),
    align = "h",
    axis = "tb"
  )
  
  top_annot_row <- cowplot::plot_grid(
    NULL, NULL, NULL, p_top_annot, NULL,
    nrow = 1,
    rel_widths = c(w1, w2, w3, w4, w5),
    align = "h",
    axis = "tb"
  )
  
  main_row <- cowplot::plot_grid(
    p_left_dend, p_left_annot, p_row_labels, p_heat, p_leg,
    nrow = 1,
    rel_widths = c(w1, w2, w3, w4, w5),
    align = "h",
    axis = "tb"
  )
  
  bottom_labels_row <- cowplot::plot_grid(
    NULL, NULL, NULL, p_col_labels, NULL,
    nrow = 1,
    rel_widths = c(w1, w2, w3, w4, w5),
    align = "h",
    axis = "tb"
  )
  
  top_dend_height <- if (cluster.samples) 0.18 else 0.001
  
  p_final <- cowplot::plot_grid(
    top_dend_row,
    top_annot_row,
    main_row,
    bottom_labels_row,
    ncol = 1,
    rel_heights = c(
      top_dend_height,
      0.03,
      0.72,
      0.07
    ),
    align = "v",
    axis = "lr"
  )
  
  return(p_final)
}

plotDiabloPairsGGplot <- function(
    object,
    ncomp = 1,
    legend = TRUE,
    legend.ncol = NULL,
    col.per.group = NULL,
    point_size = 1.8,
    alpha = 0.85,
    corr_text_size = 6,
    diag_text_size = 5
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("Package 'patchwork' is required.")
  if (!requireNamespace("cowplot", quietly = TRUE)) stop("Package 'cowplot' is required.")
  
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  
  if (!is(object, "block.splsda")) {
    stop("This function is only available for 'block.splsda' objects")
  }
  
  Y <- object$Y
  
  if (is.null(col.per.group)) {
    col.per.group <- mixOmics::color.mixo(seq_len(nlevels(Y)))
  }
  
  if (length(col.per.group) != nlevels(Y)) {
    stop("'col.per.group' must have length equal to nlevels(Y)")
  }
  
  names(col.per.group) <- levels(Y)
  
  indY <- object$indY
  variates <- c(object$variates[-indY], object$variates[indY])
  
  VarX <- do.call(cbind, lapply(variates, function(i) i[, ncomp]))
  datNames <- colnames(VarX)
  
  if (ncol(VarX) <= 2) {
    stop("This function is only available when there are more than 3 blocks")
  }
  
  if (length(ncomp) != 1 || !is.numeric(ncomp) || ncomp > min(object$ncomp)) {
    stop(paste0("'ncomp' must be a numeric value lower than ", min(object$ncomp), ", which is min(object$ncomp)"))
  }
  
  if (missing(legend.ncol) || is.null(legend.ncol)) {
    legend.ncol <- min(5, nlevels(Y))
  }
  
  # Exclude Y from the pairs panel
  Xvar <- VarX[, seq_len(ncol(VarX) - 1), drop = FALSE]
  block_names <- colnames(Xvar)
  k <- ncol(Xvar)
  
  df <- as.data.frame(Xvar)
  df$.group <- factor(Y, levels = levels(Y))
  
  base_theme <- theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.margin = margin(2, 2, 2, 2)
    )
  
  make_scatter <- function(xname, yname) {
    ggplot(df, aes_string(x = xname, y = yname, colour = ".group")) +
      geom_point(size = point_size, alpha = alpha) +
      scale_colour_manual(values = col.per.group, drop = FALSE) +
      base_theme +
      theme(legend.position = "none")
  }
  
  make_corr <- function(xname, yname) {
    r <- suppressWarnings(cor(df[[xname]], df[[yname]], use = "pairwise.complete.obs"))
    lab <- sprintf("%.2f", r)
    col_txt <- if (is.na(r)) "grey50" else if (r >= 0) "#D55E00" else "#0072B2"
    
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = lab, size = corr_text_size, colour = col_txt, fontface = "bold") +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      theme_void() +
      theme(
        panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.3),
        plot.margin = margin(2, 2, 2, 2)
      )
  }
  
  make_diag <- function(label) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = label, size = diag_text_size, fontface = "bold") +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      theme_void() +
      theme(
        panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.3),
        plot.margin = margin(2, 2, 2, 2)
      )
  }
  
  plot_list <- vector("list", k * k)
  idx <- 1
  
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i == j) {
        plot_list[[idx]] <- make_diag(block_names[i])
      } else if (i < j) {
        plot_list[[idx]] <- make_scatter(block_names[j], block_names[i])
      } else {
        plot_list[[idx]] <- make_corr(block_names[j], block_names[i])
      }
      idx <- idx + 1
    }
  }
  
  p_matrix <- patchwork::wrap_plots(plot_list, ncol = k)
  
  if (!legend) {
    return(p_matrix)
  }
  
  # actual ggplot legend
  leg_df <- data.frame(
    x = seq_along(levels(Y)),
    y = 1,
    group = factor(levels(Y), levels = levels(Y))
  )
  
  p_leg_src <- ggplot(leg_df, aes(x = x, y = y, colour = group)) +
    geom_point(size = 3) +
    scale_colour_manual(values = col.per.group, drop = FALSE, name = NULL) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 11)
    ) +
    guides(colour = guide_legend(ncol = legend.ncol, override.aes = list(size = 4, alpha = 1)))
  
  leg <- cowplot::get_legend(p_leg_src)
  p_leg <- cowplot::ggdraw(leg)
  
  p_final <- p_matrix / p_leg + patchwork::plot_layout(heights = c(1, 0.10))
  
  return(p_final)
}


plotIndivGGplot <- function(
    object,
    comp = c(1, 2),
    block = NULL,
    ind.names = FALSE,
    group = NULL,
    col.per.group = NULL,
    ellipse = FALSE,
    ellipse.level = 0.95,
    centroid = FALSE,
    star = FALSE,
    title = NULL,
    X.label = NULL,
    Y.label = NULL,
    legend = TRUE,
    legend.position = "right",
    abline = FALSE,
    point_size = 2.8,
    point_alpha = 0.9,
    label_size = 3.5,
    ellipse_alpha = 0.15,
    size.title = 14,
    size.xlabel = 12,
    size.ylabel = 12,
    size.axis = 10,
    size.legend = 10,
    size.legend.title = 11
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  if (!requireNamespace("ggrepel", quietly = TRUE)) stop("Package 'ggrepel' is required.")
  
  if (length(comp) != 2) {
    stop("'comp' must be a numeric vector of length 2.")
  }
  if (max(comp) > min(object$ncomp)) {
    stop("'comp' exceeds the available number of components.")
  }
  
  # -------------------------
  # Elegir bloque / variates
  # -------------------------
  if (!is.null(block)) {
    if (is.numeric(block)) {
      block_name <- names(object$variates)[block]
    } else {
      block_name <- block
    }
    if (!block_name %in% names(object$variates)) {
      stop("'block' not found in object$variates.")
    }
    variate_mat <- object$variates[[block_name]]
  } else {
    # simple consensus: mean of the X blocks, excluding Y if indY exists
    indY <- object$indY %||% NA
    variates <- object$variates
    
    if (!is.na(indY) && length(variates) >= indY) {
      variates <- variates[-indY]
    }
    
    mats <- lapply(variates, function(v) v[, comp, drop = FALSE])
    # mean per sample and component
    variate_mat <- Reduce("+", mats) / length(mats)
    colnames(variate_mat) <- paste0("comp", comp)
    block_name <- "average"
  }
  
  # -------------------------
  # Group
  # -------------------------
  if (is.null(group)) {
    if (!is.null(object$Y)) {
      group <- object$Y
    } else {
      group <- factor(rep("All", nrow(variate_mat)))
    }
  }
  if (!is.factor(group)) {
    group <- as.factor(group)
  }
  
  # -------------------------
  # Colores
  # -------------------------
  if (is.null(col.per.group)) {
    if ("mixOmics" %in% loadedNamespaces()) {
      col.per.group <- mixOmics::color.mixo(seq_len(nlevels(group)))
    } else {
      col.per.group <- scales::hue_pal()(nlevels(group))
    }
  }
  if (length(col.per.group) != nlevels(group)) {
    stop("'col.per.group' must have length equal to nlevels(group).")
  }
  names(col.per.group) <- levels(group)
  
  # -------------------------
  # Sample names
  # -------------------------
  if (isTRUE(ind.names)) {
    if (!is.null(object$names$sample)) {
      ind.names <- object$names$sample
    } else if (!is.null(rownames(variate_mat))) {
      ind.names <- rownames(variate_mat)
    } else {
      ind.names <- as.character(seq_len(nrow(variate_mat)))
    }
  }
  
  show_names <- length(ind.names) == nrow(variate_mat)
  
  # -------------------------
  # Data frame
  # -------------------------
  df <- data.frame(
    x = variate_mat[, comp[1]],
    y = variate_mat[, comp[2]],
    group = group,
    stringsAsFactors = FALSE
  )
  
  if (show_names) {
    df$label <- ind.names
  }
  
  # -------------------------
  # Axis labels
  # -------------------------
  if (is.null(X.label)) {
    X.label <- paste0("Component ", comp[1])
    if (!is.null(block_name)) X.label <- paste0(X.label, " (", block_name, ")")
  }
  if (is.null(Y.label)) {
    Y.label <- paste0("Component ", comp[2])
    if (!is.null(block_name)) Y.label <- paste0(Y.label, " (", block_name, ")")
  }
  
  # -------------------------
  # Base plot
  # -------------------------
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, colour = group))
  
  if (abline) {
    p <- p +
      ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
      ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60")
  }
  
  # estrellas
  if (star || centroid) {
    centers <- stats::aggregate(cbind(x, y) ~ group, data = df, FUN = mean)
    names(centers) <- c("group", "x0", "y0")
    df2 <- merge(df, centers, by = "group", sort = FALSE)
    
    if (star) {
      p <- p + ggplot2::geom_segment(
        data = df2,
        ggplot2::aes(x = x0, y = y0, xend = x, yend = y, colour = group),
        linewidth = 0.3,
        alpha = 0.6,
        show.legend = FALSE
      )
    }
    
    if (centroid) {
      p <- p + ggplot2::geom_point(
        data = centers,
        ggplot2::aes(x = x0, y = y0, fill = group),
        shape = 21,
        colour = "black",
        size = point_size + 1.2,
        inherit.aes = FALSE,
        show.legend = FALSE
      )
    }
  }
  
  # elipses
  if (ellipse && nlevels(group) > 1) {
    p <- p + ggplot2::stat_ellipse(
      ggplot2::aes(fill = group),
      geom = "polygon",
      type = "norm",
      level = ellipse.level,
      alpha = ellipse_alpha,
      colour = NA,
      show.legend = FALSE
    )
  }
  
  # puntos
  p <- p + ggplot2::geom_point(size = point_size, alpha = point_alpha)
  
  # labels
  if (show_names) {
    p <- p + ggrepel::geom_text_repel(
      ggplot2::aes(label = label),
      size = label_size,
      show.legend = FALSE,
      max.overlaps = Inf
    )
  }
  
  # escalas
  p <- p +
    ggplot2::scale_colour_manual(values = col.per.group, name = NULL) +
    ggplot2::scale_fill_manual(values = col.per.group, guide = "none")
  
  # tema
  p <- p +
    ggplot2::labs(
      title = title,
      x = X.label,
      y = Y.label
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = size.title, face = "bold"),
      axis.title.x = ggplot2::element_text(size = size.xlabel),
      axis.title.y = ggplot2::element_text(size = size.ylabel),
      axis.text.x = ggplot2::element_text(size = size.axis),
      axis.text.y = ggplot2::element_text(size = size.axis),
      legend.position = if (legend) legend.position else "none",
      legend.text = ggplot2::element_text(size = size.legend),
      legend.title = ggplot2::element_text(size = size.legend.title, face = "bold")
    )
  
  return(p)
}


plotLoadingsGGplot <- function(object,
                               block,
                               comp = 1,
                               ndisplay = 15,
                               title = NULL,
                               fill_pos = "#D55E00",
                               fill_neg = "#0072B2",
                               base_size = 11) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  
  if (is.numeric(block)) {
    block_name <- names(object$loadings)[block]
  } else {
    block_name <- block
  }
  
  if (!block_name %in% names(object$loadings)) {
    stop("'block' not found in object$loadings")
  }
  
  load_vec <- object$loadings[[block_name]][, comp]
  load_vec <- load_vec[!is.na(load_vec)]
  
  if (length(load_vec) == 0) {
    stop("No loadings found for this block/component.")
  }
  
  ord <- order(abs(load_vec), decreasing = TRUE)
  load_vec <- load_vec[ord]
  load_vec <- head(load_vec, ndisplay)
  
  df <- data.frame(
    feature = names(load_vec),
    loading = unname(load_vec),
    sign = ifelse(load_vec >= 0, "positive", "negative"),
    stringsAsFactors = FALSE
  )
  
  df$feature <- factor(df$feature, levels = rev(df$feature))
  
  if (is.null(title)) {
    title <- paste0(block_name, " - comp", comp)
  }
  
  ggplot2::ggplot(df, ggplot2::aes(x = feature, y = loading, fill = sign)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(
      values = c(positive = fill_pos, negative = fill_neg),
      guide = "none"
    ) +
    ggplot2::labs(
      title = title,
      x = NULL,
      y = "Loading"
    ) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(size = base_size * 0.9)
    )
}


networkGGplot <- function(
    mat,
    comp = NULL,
    blocks = c(1, 2),
    cutoff = 0,
    row.names = TRUE,
    col.names = TRUE,
    block.var.names = TRUE,
    graph.scale = 0.5,
    size.node = 4,
    size.node.range = c(2, 22),
    edge.width.range = c(0.3, 2.8),
    node.importance = c("strength", "eigenvector"),
    color.node = NULL,
    shape.node = NULL,
    alpha.node = 0.85,
    cex.node.name = 4.5,
    color.edge = colorRampPalette(c("#0072B2", "white", "#D55E00"))(101),
    lty.edge = c("solid", "solid"),
    lwd.edge = c(0.5, 0.5),
    show.edge.labels = FALSE,
    cex.edge.label = 3,
    layout = "fr",
    plot.title = NULL
) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Package 'igraph' is required.")
  if (!requireNamespace("ggraph", quietly = TRUE)) stop("Package 'ggraph' is required.")
  if (!requireNamespace("tidygraph", quietly = TRUE)) stop("Package 'tidygraph' is required.")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  
  node.importance <- match.arg(node.importance)
  
  `%||%` <- function(a, b) if (!is.null(a)) a else b
  
  class.object  <- class(mat)
  object.blocks <- c("sgcca", "rgcca")
  
  # -------------------------------------------------
  # Construction of the relationship matrix and nodes
  # -------------------------------------------------
  if (any(class.object %in% object.blocks) || 
      (is.list(mat) && all(c("X", "variates", "loadings", "names") %in% names(mat)))) {
    
    obj <- mat
    
    obj$X <- mapply(
      obj$X, names(obj$X),
      FUN = function(x, y) {
        colnames(x) <- paste0(colnames(x), "_", y)
        x
      },
      SIMPLIFY = FALSE
    )
    
    if (!is.null(obj$indY) && !is.null(obj$names$blocks) && length(obj$names$blocks) == length(obj$X)) {
      if (obj$indY <= length(obj$names$blocks)) {
        obj$names$blocks <- obj$names$blocks[-obj$indY]
      }
      if (!is.null(obj$names$colnames) && obj$indY <= length(obj$names$colnames)) {
        obj$names$colnames <- obj$names$colnames[-obj$indY]
      }
      if (length(obj$ncomp) > 1 && obj$indY <= length(obj$ncomp)) {
        obj$ncomp <- obj$ncomp[-obj$indY]
      }
    }
    
    all_blocks <- obj$names$blocks %||% names(obj$X)
    
    if (is.null(blocks)) {
      blocks <- all_blocks
    } else if (is.numeric(blocks)) {
      blocks <- all_blocks[blocks]
    } else if (is.character(blocks)) {
      if (!all(blocks %in% all_blocks)) {
        stop("Some elements of 'blocks' do not match available block names.")
      }
    } else {
      stop("'blocks' must be NULL, numeric, or character.")
    }
    
    if (length(blocks) < 2) {
      stop("At least two blocks are required.")
    }
    
    if (is.null(comp)) {
      comp <- vector("list", length(blocks))
      names(comp) <- blocks
      
      for (i in blocks) {
        nc <- if (length(obj$ncomp) == 1) obj$ncomp else obj$ncomp[i]
        comp[[i]] <- seq_len(nc)
      }
      
    } else if (!is.list(comp)) {
      stop("'comp' must be NULL or a named list with one entry per block.")
    }
    
    if (!all(blocks %in% names(comp))) {
      stop("Names of 'comp' must include all selected blocks.")
    }
    
    coord <- list()
    jj <- 1
    
    for (k in blocks) {
      load_k <- obj$loadings[[k]]
      var_k  <- obj$variates[[k]]
      X_k    <- obj$X[[k]]
      comp_k <- comp[[k]]
      
      if (length(comp_k) > 1) {
        keep <- apply(abs(load_k[, comp_k, drop = FALSE]), 1, sum) > 0
      } else {
        keep <- abs(load_k[, comp_k, drop = FALSE])[, 1] > 0
      }
      
      keep[is.na(keep)] <- FALSE
      
      if (!any(keep)) {
        stop(paste0("No selected variables left in block '", k, "' for the chosen components."))
      }
      
      coord[[jj]] <- stats::cor(
        X_k[, keep, drop = FALSE],
        var_k[, comp_k, drop = FALSE],
        use = "pairwise.complete.obs"
      )
      
      jj <- jj + 1
    }
    
    node.X <- node.Y <- w <- NULL
    M_block <- list()
    ll <- 1
    
    for (j in 1:(length(blocks) - 1)) {
      for (k in (j + 1):length(blocks)) {
        int.comp <- intersect(comp[[blocks[j]]], comp[[blocks[k]]])
        
        if (length(int.comp) == 0) {
          stop(paste0(
            "No common components between block '", blocks[j],
            "' and block '", blocks[k], "'."
          ))
        }
        
        object_mat <- coord[[j]][, comp[[blocks[j]]] %in% int.comp, drop = FALSE] %*%
          t(coord[[k]][, comp[[blocks[k]]] %in% int.comp, drop = FALSE])
        
        M_block[[ll]] <- object_mat
        ll <- ll + 1
        
        Xn <- rownames(coord[[j]])
        Yn <- rownames(coord[[k]])
        
        rep.X <- rep(Xn, each = length(Yn))
        rep.Y <- rep(Yn, length(Xn))
        
        node.X <- c(node.X, rep.X)
        node.Y <- c(node.Y, rep.Y)
        w <- c(w, as.vector(t(object_mat)))
      }
    }
    
    group <- NULL
    tmp <- lapply(obj$X[blocks], colnames)
    
    for (i in seq_along(tmp)) {
      group <- c(group, rep(names(tmp)[i], length(tmp[[i]])))
    }
    
    nodes <- data.frame(
      name = unlist(tmp),
      group = group,
      stringsAsFactors = FALSE
    )
    nodes$label <- nodes$name
    nodes$label <- gsub("_metagenomics$", "", nodes$label)
    nodes$label <- gsub("_metabolomics$", "", nodes$label)
    
  } else if (is.matrix(mat)) {
    
    if (!is.numeric(mat)) stop("'mat' must be numeric.")
    
    p <- nrow(mat)
    q <- ncol(mat)
    
    rn <- if (isTRUE(is.logical(row.names)) && row.names) rownames(mat) else row.names
    cn <- if (isTRUE(is.logical(col.names)) && col.names) colnames(mat) else col.names
    
    rn <- rn %||% paste0("R", seq_len(p))
    cn <- cn %||% paste0("C", seq_len(q))
    
    node.X <- rep(rn, each = q)
    node.Y <- rep(cn, p)
    w <- as.vector(t(mat))
    
    nodes <- data.frame(
      name = c(rn, cn),
      group = c(rep("x", p), rep("y", q)),
      stringsAsFactors = FALSE
    )
    nodes$label <- nodes$name
    nodes$label <- gsub("_metagenomics$", "", nodes$label)
    nodes$label <- gsub("_metabolomics$", "", nodes$label)
    
  } else {
    stop("This ggplot version currently supports numeric matrices and block objects.")
  }
  
  # -------------------------------------------------
  # Cutoff filter
  # -------------------------------------------------
  if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff < 0 || cutoff > 1) {
    stop("'cutoff' should be a number between 0 and 1.")
  }
  
  idx <- abs(w) >= cutoff
  
  edges <- data.frame(
    from = node.X[idx],
    to = node.Y[idx],
    weight = w[idx],
    stringsAsFactors = FALSE
  )
  
  if (nrow(edges) == 0) {
    stop("No edges left after applying cutoff.")
  }
  
  keep_nodes <- unique(c(edges$from, edges$to))
  nodes <- nodes[nodes$name %in% keep_nodes, , drop = FALSE]
  
  # -------------------------------------------------
  # Visual attributes of nodes
  # -------------------------------------------------
  if (length(unique(nodes$group)) > 2 || any(class.object %in% object.blocks) ||
      (is.list(mat) && !is.matrix(mat))) {
    
    uniq_groups <- unique(nodes$group)
    
    if (is.null(color.node)) {
      if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
        stop("Package 'RColorBrewer' is required for default node colors.")
      }
      
      pal <- RColorBrewer::brewer.pal(
        min(12, max(3, 2 * length(uniq_groups))),
        "Paired"
      )
      
      if (length(uniq_groups) > 6) {
        pal <- grDevices::colorRampPalette(pal)(2 * length(uniq_groups))
      }
      
      color.node <- pal[seq(1, 2 * length(uniq_groups), by = 2)]
      names(color.node) <- uniq_groups
      
    } else {
      if (length(color.node) != length(uniq_groups)) {
        stop("'color.node' must have length equal to the number of groups/blocks.")
      }
      if (is.null(names(color.node))) names(color.node) <- uniq_groups
    }
    
    if (is.null(shape.node)) {
      shape.node <- rep("circle", length(uniq_groups))
      names(shape.node) <- uniq_groups
      
    } else {
      if (length(shape.node) == 1) shape.node <- rep(shape.node, length(uniq_groups))
      
      if (length(shape.node) != length(uniq_groups)) {
        stop("'shape.node' must have length 1 or equal to the number of groups/blocks.")
      }
      
      if (is.null(names(shape.node))) names(shape.node) <- uniq_groups
    }
    
  } else {
    if (is.null(color.node)) color.node <- c(x = "#1f77b4", y = "#ff7f0e")
    if (is.null(shape.node)) shape.node <- c(x = "circle", y = "rectangle")
    if (is.null(names(color.node))) names(color.node) <- c("x", "y")
    if (is.null(names(shape.node))) names(shape.node) <- c("x", "y")
  }
  
  nodes$node_col <- color.node[nodes$group]
  nodes$node_col <- grDevices::adjustcolor(nodes$node_col, alpha.f = alpha.node)
  
  nodes$node_shape <- shape.node[nodes$group]
  
  shape_map <- c(
    circle = 21,
    rectangle = 22,
    none = 21
  )
  
  nodes$node_shape <- ifelse(
    nodes$node_shape %in% names(shape_map),
    nodes$node_shape,
    "circle"
  )
  
  # -------------------------------------------------
  # Visual attributes of edges
  # -------------------------------------------------
  edges$sign <- ifelse(edges$weight >= 0, "positive", "negative")
  
  # Thickness proportional to the association strength
  edges$edge_width <- abs(edges$weight)
  
  # -------------------------------------------------
  # Graph and importance computation
  # -------------------------------------------------
  g <- igraph::graph_from_data_frame(
    edges,
    directed = FALSE,
    vertices = nodes
  )
  
  if (node.importance == "strength") {
    igraph::V(g)$node_importance <- igraph::strength(
      g,
      mode = "all",
      weights = abs(igraph::E(g)$weight)
    )
  }
  
  if (node.importance == "eigenvector") {
    igraph::V(g)$node_importance <- igraph::eigen_centrality(
      g,
      directed = FALSE,
      weights = abs(igraph::E(g)$weight)
    )$vector
  }
  
  igraph::V(g)$node_importance[is.na(igraph::V(g)$node_importance)] <- 0
  igraph::V(g)$node_importance[is.infinite(igraph::V(g)$node_importance)] <- 0
  
  tg <- tidygraph::as_tbl_graph(g)
  
  edge_weights <- abs(igraph::E(g)$weight)
  
  layout_tbl <- ggraph::create_layout(
    tg,
    layout = layout,
    weights = edge_weights
  )
  
  # -------------------------------------------------
  # Plot
  # -------------------------------------------------
  p <- ggraph::ggraph(layout_tbl) +
    ggraph::geom_edge_link(
      ggplot2::aes(
        edge_colour = sign,
        edge_width = edge_width,
        edge_linetype = sign
      ),
      alpha = 0.8,
      show.legend = TRUE
    ) +
    
    ggraph::scale_edge_colour_manual(
      values = c(
        positive = "#F46D43",
        negative = "#2C7FB8"
      ),
      labels = c(
        positive = "Positive association",
        negative = "Negative association"
      ),
      name = "Association sign",
      guide = ggplot2::guide_legend(order = 1)
    ) +
    ggraph::scale_edge_linetype_manual(
      values = c(
        positive = lty.edge[1],
        negative = lty.edge[min(2, length(lty.edge))]
      ),
      guide = "none"
    ) +
    ggraph::scale_edge_width_continuous(
      range = edge.width.range,
      name = "Association strength",
      guide = "none"
    ) +
    ggraph::geom_node_point(
      ggplot2::aes(
        shape = node_shape,
        size = node_importance,
        fill = node_col
      ),
      colour = "black",
      stroke = 0.25,
      show.legend = TRUE
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_continuous(
      range = size.node.range,
      name = "Node importance"
    ) +
    ggraph::geom_node_text(
      ggplot2::aes(label = label),
      size = cex.node.name,
      repel = TRUE,
      point.padding = grid::unit(0.45, "lines"),
      box.padding = grid::unit(0.35, "lines"),
      segment.alpha = 0.4
    ) +
    ggplot2::scale_shape_manual(
      values = shape_map,
      guide = "none"
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "vertical"
    )
  
  if (!is.null(plot.title)) {
    p <- p + ggplot2::ggtitle(plot.title)
  }
  
  if (show.edge.labels) {
    p <- p + ggraph::geom_edge_text(
      ggplot2::aes(label = round(weight, 2)),
      size = cex.edge.label,
      repel = TRUE
    )
  }
  
  return(p)
}

circosPlotGGplot <- function(
    object,
    comp = 1:min(object$ncomp),
    cutoff,
    color.Y = NULL,
    color.blocks = NULL,
    color.cor = c(negative = "#2C7FB8", positive = "#F46D43"),
    var.names = NULL,
    showIntraLinks = FALSE,
    line = FALSE,
    size.legend = 10,
    ncol.legend = 1,
    size.variables = 2.8,
    size.labels = 5,
    legend = TRUE,
    linkWidth = c(0.4, 2.2),
    sector_gap = 0.02,
    track_height = 0.10,
    link_alpha = 0.45,
    block_alpha = 0.95,
    label_every = 1,
    label_offset = 1.95,
    guide_col = 1.45,
    tick_length = 0.045,
    link_n = 80,
    curve_pull = 0.55,
    label_spread = 0.08,
    y_lim = 1.75,
    circle_r = 1.08,
    stub_extra = 0.05,
    start_angle = pi / 2
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Package 'dplyr' is required.")
  if (!requireNamespace("tidyr", quietly = TRUE)) stop("Package 'tidyr' is required.")
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) stop("Package 'RColorBrewer' is required.")
  if (!requireNamespace("scales", quietly = TRUE)) stop("Package 'scales' is required.")
  if (!requireNamespace("ggnewscale", quietly = TRUE)) stop("Package 'ggnewscale' is required.")
  if (!requireNamespace("ggforce", quietly = TRUE)) stop("Package 'ggforce' is required.")
  
  if (!is(object, "block.splsda")) {
    stop("circosPlotGGplot is only available for 'block.splsda' objects")
  }
  if (length(object$X) < 2) {
    stop("Need at least 2 X blocks.")
  }
  if (missing(cutoff)) {
    stop("'cutoff' is missing")
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || cutoff < 0 || cutoff > 1) {
    stop("'cutoff' must be a number between 0 and 1.")
  }
  
  if (is.null(color.Y)) {
    color.Y <- mixOmics::color.mixo(seq_len(nlevels(object$Y)))
  }
  names(color.Y) <- levels(object$Y)
  
  if (is.null(color.blocks)) {
    cb <- RColorBrewer::brewer.pal(12, "Paired")
    if (length(object$X) > 6) {
      cb <- grDevices::colorRampPalette(cb)(2 * length(object$X))
    }
    base_cols <- cb[seq(2, 2 * length(object$X), by = 2)]
  } else {
    if (length(color.blocks) != length(object$X)) {
      stop("'color.blocks' must have length ", length(object$X))
    }
    base_cols <- color.blocks
  }
  names(base_cols) <- names(object$X)
  
  if (length(color.cor) != 2) stop("'color.cor' must have length 2")
  if (is.null(names(color.cor))) names(color.cor) <- c("negative", "positive")
  color.cor <- color.cor[c("negative", "positive")]
  
  if (length(linkWidth) == 1) linkWidth <- c(linkWidth, linkWidth)
  linkWidth <- sort(linkWidth)
  
  X <- object$X
  Y <- object$Y
  
  indY <- object$indY
  object$variates <- c(object$variates[-indY], object$variates[indY])
  object$loadings <- c(object$loadings[-indY], object$loadings[indY])
  object$ncomp    <- c(object$ncomp[-indY], object$ncomp[indY])
  
  if (any(comp > min(object$ncomp))) {
    comp <- comp[comp <= min(object$ncomp)]
  }
  comp <- unique(sort(comp))
  if (length(comp) == 0) stop("No valid components left in 'comp'.")
  
  if (is.null(var.names)) {
    var.names.list <- lapply(object$loadings[-length(object$loadings)], rownames)
  } else if (is.list(var.names)) {
    if (length(var.names) != length(object$X)) {
      stop("'var.names' must be a list of length ", length(object$X))
    }
    var.names.list <- var.names
  } else {
    stop("'var.names' must be NULL or a list.")
  }
  names(var.names.list) <- names(X)
  
  keepA <- lapply(object$loadings, function(i) {
    apply(abs(i)[, comp, drop = FALSE], 1, sum) > 0
  })
  
  cord <- mapply(function(x, y, keep) {
    stats::cor(
      x[, keep, drop = FALSE],
      y[, comp, drop = FALSE],
      use = "pairwise.complete.obs"
    )
  },
  x = object$X,
  y = object$variates[-length(object$variates)],
  keep = keepA[-length(keepA)],
  SIMPLIFY = FALSE)
  
  simMatList <- vector("list", length(X))
  for (i in seq_along(cord)) {
    for (j in seq_along(cord)) {
      simMatList[[i]][[j]] <- cord[[i]] %*% t(cord[[j]])
    }
  }
  simMat <- do.call(rbind, lapply(simMatList, function(i) do.call(cbind, i)))
  
  selected_features_list <- mapply(function(b, keep, vnames) {
    feats <- rownames(object$loadings[[b]])[keep]
    if (length(feats) == 0) return(NULL)
    
    nice <- vnames[match(feats, rownames(object$loadings[[b]]))]
    nice[is.na(nice)] <- feats[is.na(nice)]
    
    data.frame(
      block = b,
      feature = feats,
      feature_id = paste(b, feats, sep = "___"),
      label = nice,
      stringsAsFactors = FALSE
    )
  },
  b = names(X),
  keep = keepA[names(X)],
  vnames = var.names.list,
  SIMPLIFY = FALSE)
  
  selected_features_list <- selected_features_list[!vapply(selected_features_list, is.null, logical(1))]
  selected_features <- dplyr::bind_rows(selected_features_list)
  selected_features$block <- factor(selected_features$block, levels = names(X))
  
  new_names <- unlist(lapply(names(X), function(b) {
    feats <- rownames(object$loadings[[b]])[keepA[[b]]]
    paste(b, feats, sep = "___")
  }), use.names = FALSE)
  
  rownames(simMat) <- new_names
  colnames(simMat) <- new_names
  
  block_counts <- table(selected_features$block)
  
  block_df <- data.frame(
    block = names(block_counts),
    n = as.numeric(block_counts),
    stringsAsFactors = FALSE
  )
  
  usable_angle <- 2 * pi - length(block_counts) * sector_gap
  block_df$width <- usable_angle * block_df$n / sum(block_df$n)
  
  cur <- start_angle
  block_df$start <- NA_real_
  block_df$end <- NA_real_
  
  for (i in seq_len(nrow(block_df))) {
    block_df$start[i] <- cur
    block_df$end[i] <- cur + block_df$width[i]
    cur <- block_df$end[i] + sector_gap
  }
  
  block_df$mid <- (block_df$start + block_df$end) / 2
  block_df$fill <- base_cols[block_df$block]
  
  build_curve <- function(theta1, theta2, n = 80, pull = 0.55) {
    p0 <- c(cos(theta1), sin(theta1))
    p2 <- c(cos(theta2), sin(theta2))
    mid_theta <- atan2(sin(theta1) + sin(theta2), cos(theta1) + cos(theta2))
    p1 <- c(pull * cos(mid_theta), pull * sin(mid_theta))
    
    t <- seq(0, 1, length.out = n)
    data.frame(
      x = (1 - t)^2 * p0[1] + 2 * (1 - t) * t * p1[1] + t^2 * p2[1],
      y = (1 - t)^2 * p0[2] + 2 * (1 - t) * t * p1[2] + t^2 * p2[2]
    )
  }
  
  arrange_labels_diagram <- function(df, side = c("left", "right"),
                                     y_lim = 1.75,
                                     x_bend = 1.45,
                                     x_lab = 1.95) {
    side <- match.arg(side)
    if (nrow(df) == 0) return(df)
    
    df <- df[order(df$y2, decreasing = TRUE), , drop = FALSE]
    n <- nrow(df)
    
    df$y_lab <- if (n == 1) 0 else seq(y_lim, -y_lim, length.out = n)
    
    if (side == "right") {
      df$x_bend <- x_bend
      df$x_lab <- x_lab
      df$x_text <- x_lab + 0.04
      df$hjust <- 0
    } else {
      df$x_bend <- -x_bend
      df$x_lab <- -x_lab
      df$x_text <- -x_lab - 0.04
      df$hjust <- 1
    }
    
    df
  }
  
  feature_df <- selected_features |>
    dplyr::group_by(block) |>
    dplyr::mutate(idx = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::left_join(
      block_df[, c("block", "start", "end", "n", "fill")],
      by = "block"
    ) |>
    dplyr::mutate(
      block_chr = as.character(block),
      
      theta = start + (idx - 0.5) / n * (end - start),
      
      feature_start = start + (idx - 1) / n * (end - start),
      feature_end   = start + idx / n * (end - start),
      
      feature_col = unname(base_cols[block_chr]),
      label_col   = unname(base_cols[as.character(block)]),
      
      # IMPORTANT: the side is decided by the position, NOT the block
      right_side = cos(theta) >= 0,
      
      show_label = (idx - 1) %% label_every == 0,
      
      x0 = circle_r * cos(theta),
      y0 = circle_r * sin(theta),
      
      x1 = (circle_r + tick_length) * cos(theta),
      y1 = (circle_r + tick_length) * sin(theta),
      
      x2 = (circle_r + tick_length + stub_extra) * cos(theta),
      y2 = (circle_r + tick_length + stub_extra) * sin(theta)
    )
  feature_df$block <- factor(feature_df$block, levels = names(base_cols))
  feature_right <- feature_df |>
    dplyr::filter(show_label, right_side)
  
  feature_left <- feature_df |>
    dplyr::filter(show_label, !right_side)
  
  feature_right <- arrange_labels_diagram(
    feature_right,
    side = "right",
    y_lim = y_lim,
    x_bend = guide_col,
    x_lab = label_offset
  )
  
  feature_left <- arrange_labels_diagram(
    feature_left,
    side = "left",
    y_lim = y_lim,
    x_bend = guide_col,
    x_lab = label_offset
  )
  
  feature_labels <- dplyr::bind_rows(feature_left, feature_right) |>
    dplyr::mutate(
      block_chr = as.character(block),
      label_col = unname(base_cols[block_chr])
    )
  
  
  sim_long <- as.data.frame(as.table(simMat), stringsAsFactors = FALSE)
  colnames(sim_long) <- c("from", "to", "value")
  sim_long <- sim_long[sim_long$from != sim_long$to, , drop = FALSE]
  
  block_map <- setNames(as.character(selected_features$block), selected_features$feature_id)
  
  if (!showIntraLinks) {
    sim_long <- sim_long[block_map[sim_long$from] != block_map[sim_long$to], , drop = FALSE]
  }
  
  sim_long <- sim_long[abs(sim_long$value) >= cutoff, , drop = FALSE]
  
  sim_long$key <- apply(sim_long[, c("from", "to")], 1, function(z) {
    paste(sort(z), collapse = "___PAIR___")
  })
  sim_long <- sim_long[!duplicated(sim_long$key), , drop = FALSE]
  
  curve_df <- NULL
  
  if (nrow(sim_long) > 0) {
    sim_long <- sim_long |>
      dplyr::left_join(
        feature_df[, c("feature_id", "theta")],
        by = c("from" = "feature_id")
      ) |>
      dplyr::rename(theta_from = theta) |>
      dplyr::left_join(
        feature_df[, c("feature_id", "theta")],
        by = c("to" = "feature_id")
      ) |>
      dplyr::rename(theta_to = theta) |>
      dplyr::mutate(
        sign = ifelse(value >= 0, "positive", "negative"),
        sign = factor(sign, levels = c("positive", "negative")),
        link_size = scales::rescale(abs(value), to = linkWidth, from = c(cutoff, 1)),
        link_col = ifelse(sign == "positive", color.cor["positive"], color.cor["negative"])
      )
    
    curve_df <- do.call(rbind, lapply(seq_len(nrow(sim_long)), function(i) {
      tmp <- build_curve(
        sim_long$theta_from[i],
        sim_long$theta_to[i],
        n = link_n,
        pull = curve_pull
      )
      tmp$group <- i
      tmp$link_col <- sim_long$link_col[i]
      tmp$link_size <- sim_long$link_size[i]
      tmp$sign <- sim_long$sign[i]
      tmp
    }))
  }
  
  x_lim_left <- -max(label_offset + 0.35, 1.95)
  x_lim_right <- max(label_offset + 0.95, 2.10)
  
  p <- ggplot2::ggplot() +
    ggplot2::coord_equal(
      xlim = c(x_lim_left, x_lim_right),
      ylim = c(-y_lim - 0.10, y_lim + 0.10),
      clip = "off"
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5,
        size = size.labels * 5
      ),
      legend.position = if (legend) "right" else "none",
      legend.title = ggplot2::element_text(size = size.legend + 1, face = "bold"),
      legend.text = ggplot2::element_text(size = size.legend),
      plot.margin = ggplot2::margin(15, 120, 15, 20)
    )
  
  feature_df <- feature_df |>
    dplyr::mutate(
      block_chr = as.character(block),
      arc_col = label_col
    )
  
#  p <- p +
#    ggforce::geom_arc_bar(
#      data = feature_df,
#      ggplot2::aes(
#        x0 = 0,
#        y0 = 0,
#        r0 = 1.00,
#        r = circle_r,
#        start = feature_start,
#        end = feature_end,
#        fill = arc_col
#      ),
#      colour = "white",
#      linewidth = 0.15,
#      alpha = block_alpha,
#      inherit.aes = FALSE
#    ) +
#    ggplot2::scale_fill_identity(
#      name = "Blocks",
#      breaks = unname(base_cols),
#      labels = names(base_cols),
#      guide = "legend"
#    )
  make_arc_piece <- function(start, end, r0 = 1.00, r1 = circle_r, n = 12) {
    th <- seq(start, end, length.out = n)
    
    data.frame(
      x = c(r1 * cos(th), rev(r0 * cos(th))),
      y = c(r1 * sin(th), rev(r0 * sin(th)))
    )
  }
  
  arc_df <- do.call(rbind, lapply(seq_len(nrow(feature_df)), function(i) {
    tmp <- make_arc_piece(
      start = feature_df$feature_start[i],
      end   = feature_df$feature_end[i],
      r0    = 1.00,
      r1    = circle_r,
      n     = 10
    )
    
    tmp$feature_id <- feature_df$feature_id[i]
    tmp$block_chr  <- as.character(feature_df$block[i])
    tmp$arc_col    <- feature_df$label_col[i]
    tmp$piece      <- i
    tmp
  }))
  
  p <- p +
    ggplot2::geom_polygon(
      data = arc_df,
      ggplot2::aes(
        x = x,
        y = y,
        group = piece,
        fill = arc_col
      ),
      colour = "white",
      linewidth = 0.15,
      alpha = block_alpha,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_identity(
      name = "Blocks",
      breaks = unname(base_cols),
      labels = names(base_cols),
      guide = "legend"
    )
  p <- p +
    ggplot2::geom_segment(
      data = feature_df,
      ggplot2::aes(
        x = x0,
        y = y0,
        xend = x1,
        yend = y1
      ),
      inherit.aes = FALSE,
      linewidth = 0.28,
      colour = "grey35"
    )
  
  p <- p +
    ggplot2::geom_segment(
      data = feature_labels,
      ggplot2::aes(
        x = x1,
        y = y1,
        xend = x_bend,
        yend = y_lab
      ),
      inherit.aes = FALSE,
      linewidth = 0.28,
      colour = "grey35"
    )
  
  p <- p +
    ggplot2::geom_segment(
      data = feature_labels,
      ggplot2::aes(
        x = x_bend,
        y = y_lab,
        xend = x_lab,
        yend = y_lab
      ),
      inherit.aes = FALSE,
      linewidth = 0.28,
      colour = "grey35"
    )
  
  p <- p +
    ggplot2::geom_text(
      data = feature_labels,
      ggplot2::aes(
        x = x_text,
        y = y_lab,
        label = label,
        hjust = hjust,
        colour = label_col
      ),
      size = size.variables,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity()
  
  if (!is.null(curve_df) && nrow(curve_df) > 0) {
    p <- p +
      ggplot2::geom_path(
        data = curve_df,
        ggplot2::aes(
          x = x,
          y = y,
          group = group,
          colour = link_col,
          linewidth = link_size
        ),
        alpha = link_alpha,
        lineend = "round",
        inherit.aes = FALSE,
        show.legend = FALSE
      ) +
      ggplot2::scale_colour_identity()
  }
  
  if (legend && !is.null(curve_df) && nrow(curve_df) > 0) {
    df_cor_legend <- data.frame(
      x = NA,
      y = NA,
      lab = c("Positive correlation", "Negative correlation"),
      col = c(unname(color.cor["positive"]), unname(color.cor["negative"]))
    )
    
    p <- p +
      ggplot2::geom_point(
        data = df_cor_legend,
        ggplot2::aes(x = x, y = y, colour = col),
        inherit.aes = FALSE,
        show.legend = TRUE
      ) +
      ggplot2::scale_colour_identity(
        name = "Correlations",
        breaks = df_cor_legend$col,
        labels = df_cor_legend$lab,
        guide = "legend"
      )
  }
  
  p <- p +
    ggplot2::ggtitle(
      paste0("Comp ", paste(comp, collapse = "-"), " | cutoff r = ", cutoff)
    )
  
  list(
    plot = p,
    simMat = simMat,
    selected_features = feature_df,
    selected_feature_labels = feature_labels,
    links = sim_long,
    blocks = block_df
  )
}
## <<< end verbatim <<<

## >>> VERBATIM from R/plot_functions.R L2886-2974 (code unmodified; comments in English) >>>
plot_diablo_roc_auc <- function(roc_auc_obj,
                                title = "DIABLO ROC curve",
                                x_as_specificity = TRUE,
                                save_path = NULL,
                                width = 8,
                                height = 6,
                                dpi = 300) {
  
  roc_df <- roc_auc_obj$roc
  
  auc_tbl <- roc_auc_obj$auc %>%
    dplyr::mutate(
      Curve_label = paste0(
        Block,
        " | comp ", Component,
        " | AUROC = ", round(AUROC, 3)
      )
    )
  
  roc_df <- roc_df %>%
    dplyr::left_join(
      auc_tbl %>% dplyr::select(Block, Component, Curve_label),
      by = c("Block", "Component")
    )
  
  if (x_as_specificity) {
    roc_df <- roc_df %>%
      dplyr::mutate(
        X = FPR * 100,
        Y = TPR * 100
      )
    
    x_lab <- "100 - Specificity (%)"
    y_lab <- "Sensitivity (%)"
    
  } else {
    roc_df <- roc_df %>%
      dplyr::mutate(
        X = FPR,
        Y = TPR
      )
    
    x_lab <- "False positive rate"
    y_lab <- "True positive rate"
  }
  
  p <- ggplot2::ggplot(
    roc_df,
    ggplot2::aes(
      x = X,
      y = Y,
      colour = Curve_label
    )
  ) +
    ggplot2::geom_step(linewidth = 1.1) +
    ggplot2::geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "black",
      linewidth = 0.5
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      x = x_lab,
      y = y_lab,
      colour = "Model score",
      title = title
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold")
    )
  
  if (!is.null(save_path)) {
    ggplot2::ggsave(
      filename = save_path,
      plot = p,
      width = width,
      height = height,
      dpi = dpi,
      units = "in"
    )
  }
  
  return(p)
}
## <<< end verbatim <<<


## =====================================================================================================
## NEW (2026-12-04): figure-format helpers for the manuscript (CSBJ). They do not alter any computed value.
##  * tag_panels_paren(): panel labels "A)", "B)", ... (uppercase + closing parenthesis) on a ggplot/patchwork.
##  * relabel_blocks_display(): for DRAWING only, "metagenomics" -> "metataxonomics" (name used in the manuscript; the mixOmics objects keep "metagenomics").
##  * plot_diablo_roc_auc_display(): plot_diablo_roc_auc() (verbatim, above) applied to roc_auc_obj with the renamed blocks.
## =====================================================================================================
tag_panels_paren <- function(p, size = NULL) {
  p <- p + patchwork::plot_annotation(tag_levels = "A", tag_suffix = ")")
  if (!is.null(size)) p <- p & ggplot2::theme(plot.tag = ggplot2::element_text(size = size, face = "bold"))
  p
}
relabel_blocks_display <- function(x) {
  f <- function(v) if (is.factor(v)) { levels(v) <- sub("metagenomics", "metataxonomics", levels(v)); v } else if (is.character(v)) sub("metagenomics", "metataxonomics", v) else v
  if (is.data.frame(x)) as.data.frame(lapply(x, f), check.names = FALSE) else f(x)
}
plot_diablo_roc_auc_display <- function(roc_auc_obj, ...) {
  roc_auc_obj <- lapply(roc_auc_obj, function(o) if (is.data.frame(o)) relabel_blocks_display(o) else o)
  plot_diablo_roc_auc(roc_auc_obj = roc_auc_obj, ...)
}
