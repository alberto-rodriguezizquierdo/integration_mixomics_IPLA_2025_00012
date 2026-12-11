## =====================================================================================================
## stats-supplementary.R  --  STATS layer, supplementary
## Descriptive tables of the pairs of Table S3 (all taxon x metabolite pairs): degree of the nodes of Fig. 6 and Supp. Fig. 5,
## connection with the largest |Delta rho| per node and top-N pairs by |Delta rho|. Criterion: NOMINAL P of the CA-NP contrast (Bonett-Wright),
## without multiplicity control (no contrast reaches FDR < 0.05): EXPLORATORY results. Degree is descriptive.
## Origin: 89_top20_delta_rho_plot.R, 90_node_degree_fig6_suppfig5.R, 92_node_max_delta.R (NEW wrappers; same arithmetic).
## =====================================================================================================
suppressMessages({ library(tidyverse); library(readxl) })

## ---- NEW: reads the sheet "Table S3" (row 1 = title, row 2 = header) and checks rows, NA and Delta rho = rho_CA - rho_NP -----
read_pairs_S3 <- function(xlsx, sheet = "Table S3", n_expected = 23023L) {
  x <- read_excel(xlsx, sheet = sheet, skip = 1, .name_repair = "minimal")
  stopifnot(grepl("Fig. 6", names(x)[32]), grepl("Supp. Fig. 5", names(x)[35]))        # flag columns 32-35 by position (repeated headers)
  d <- tibble(Level = x[["Level"]], Taxon = x[["Taxon"]], Metabolite = x[["Metabolite"]], rho_CA = x[["Spearman rho, CA (n=25)"]], P_CA = x[["P, CA"]],
              rho_NP = x[["Spearman rho, NP (n=20)"]], P_NP = x[["P, NP"]], delta = x[["Delta rho (CA - NP)"]], P_delta = x[["P, Delta rho (analytic, Bonett-Wright)"]],
              FDR_delta = x[["FDR, Delta rho (analytic)"]], Fig6_CA = x[[32]] == "Yes", Fig6_NP = x[[33]] == "Yes", Supp5_CA = x[[34]] == "Yes", Supp5_NP = x[[35]] == "Yes")
  stopifnot(nrow(d) == n_expected, !anyNA(d$delta), isTRUE(all.equal(d$delta, d$rho_CA - d$rho_NP, tolerance = 1e-8)))
  d
}

## ---- NEW: top-N pairs by |Delta rho| among those with nominal P < alpha, per level ----------------------------------------------
top_delta_pairs <- function(d, n = 20, alpha = 0.05)
  d %>% dplyr::filter(P_delta < alpha) %>% dplyr::group_by(Level) %>% dplyr::slice_max(abs(delta), n = n, with_ties = FALSE) %>% dplyr::ungroup()

## ---- NEW: degree of each node per panel (figure x group x level); n_edges_P_lt_0.05 = edges of the node with P < 0.05 in that group -----
node_degree_table <- function(d) {
  do.call(rbind, lapply(expand.grid(lv = c("family", "genus"), g = c("CA", "NP"), fg = c("Fig6", "Supp5"), stringsAsFactors = FALSE) %>% purrr::transpose(), function(a) {
    e <- d %>% dplyr::filter(Level == a$lv, .data[[paste0(a$fg, "_", a$g)]]) %>% dplyr::transmute(Taxon, Metabolite, rho = .data[[paste0("rho_", a$g)]], P = .data[[paste0("P_", a$g)]])
    dplyr::bind_rows(e %>% dplyr::transmute(node = Taxon, type = "Microbiota", rho, P), e %>% dplyr::transmute(node = Metabolite, type = "Metabolite", rho, P)) %>%
      dplyr::group_by(node, type) %>% dplyr::summarise(degree = dplyr::n(), n_edges_P_lt_0.05 = sum(P < 0.05), max_abs_rho = max(abs(rho)), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(degree), dplyr::desc(max_abs_rho)) %>%
      dplyr::mutate(Figure = ifelse(a$fg == "Fig6", "Fig6", "SuppFig5"), Group = a$g, Level = a$lv, marker = ifelse(n_edges_P_lt_0.05 > 0, "*", ""), n_edges_total = nrow(e)) }))[, c("Figure", "Level", "Group", "node", "type", "degree", "n_edges_P_lt_0.05", "marker", "max_abs_rho", "n_edges_total")]
}

## ---- NEW: for each node drawn (in CA or NP) in Fig. 6 / Supp. Fig. 5, the connection with the largest |Delta rho|; marker "*" if nominal P < 0.05 ----
node_max_delta_table <- function(d) {
  do.call(rbind, lapply(expand.grid(lv = c("family", "genus"), fg = c("Fig6", "Supp5"), stringsAsFactors = FALSE) %>% purrr::transpose(), function(a) {
    e <- d %>% dplyr::filter(Level == a$lv, .data[[paste0(a$fg, "_CA")]] | .data[[paste0(a$fg, "_NP")]])
    dplyr::bind_rows(e %>% dplyr::mutate(node = Taxon, type = "Microbiota", partner = Metabolite), e %>% dplyr::mutate(node = Metabolite, type = "Metabolite", partner = Taxon)) %>%
      dplyr::group_by(node, type) %>% dplyr::mutate(n_connections = dplyr::n()) %>% dplyr::slice_max(abs(delta), n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
      dplyr::transmute(Figure = ifelse(a$fg == "Fig6", "Fig6", "SuppFig5"), Level = a$lv, node, type, n_connections, partner, rho_CA, rho_NP, delta, P_delta, marker = ifelse(P_delta < 0.05, "*", "")) %>%
      dplyr::arrange(dplyr::desc(abs(delta))) }))
}
