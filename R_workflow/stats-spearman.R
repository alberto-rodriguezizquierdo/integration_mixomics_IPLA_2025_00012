## =====================================================================================================
## stats-spearman.R  --  STATS layer, Spearman branch
## Statistical primitives of the microbiota-metabolite correlations: rank-based Spearman, P (t), Bonett-Wright CI,
## partial correlation adjusted for group, Delta_rho = rho_CA - rho_NP contrast (Bonett-Wright, permutation on
## within-group normal scores, stratified bootstrap) and A/B/C evidence classification.
## Origin: 05_differential_correlations.R (L37-92), rewritten as functions with explicit arguments (NEW wrappers; the
## arithmetic is that of the script). The chunk seeds reproduce those of the original script if cores = 18.
## Always distinguish: Spearman (here) != DIABLO associations (loadings) != SPRING partial correlations.
## =====================================================================================================
suppressMessages({ library(tidyverse); library(parallel) })
if (!exists("SEED")) SEED <- 123L

## ---- primitivas VERBATIM (05_differential_correlations.R L37-41) --------------------------------------------------
## >>> VERBATIM from Revision_Manuscript/02_R_scripts/05_differential_correlations.R L37-41 (code unmodified; comments in English) >>>
rank_cols <- function(M) apply(M, 2, rank)                          # average ranks
cor_xy <- function(Rx, Ry) cor(Rx, Ry)                              # Pearson of ranks = Spearman
t_p <- function(r, n) { r <- pmax(pmin(r, 1 - 1e-12), -1 + 1e-12); 2 * pt(-abs(r * sqrt((n - 2) / (1 - r^2))), df = n - 2) }
bw_se <- function(r, n) sqrt((1 + r^2 / 2) / (n - 3))               # Bonett-Wright SE of atanh(Spearman rho)
bw_ci <- function(r, n, lvl = 0.95) { z <- atanh(pmax(pmin(r, 1 - 1e-12), -1 + 1e-12)); h <- qnorm(1 - (1 - lvl) / 2) * bw_se(r, n); list(lo = tanh(z - h), hi = tanh(z + h)) }
## <<< end verbatim <<<

## ---- NEW: Spearman partial correlation controlling for group (ranks over pooled data, residualised) ------------------------
partial_spearman_group <- function(Xm, Xe, grp) {
  Rm <- rank_cols(Xm); Re <- rank_cols(Xe); n <- nrow(Xm); G <- cbind(1, as.numeric(grp == "CA"))
  resid_g <- function(M) M - G %*% solve(crossprod(G), crossprod(G, M))
  rho <- cor(resid_g(Rm), resid_g(Re))
  list(rho = rho, p = 2 * pt(-abs(rho * sqrt((n - 3) / (1 - rho^2))), df = n - 3))
}

## ---- NEW: CA vs NP contrast, Bonett-Wright on atanh(rho) --------------------------------------------------------------------
delta_rho_bw <- function(rho_CA, rho_NP, n_CA, n_NP) {
  z <- (atanh(rho_CA) - atanh(rho_NP)) / sqrt(bw_se(rho_CA, n_CA)^2 + bw_se(rho_NP, n_NP)^2)
  list(delta = rho_CA - rho_NP, z = z, p = 2 * pnorm(-abs(z)))
}

## ---- NEW: label permutation on within-group normal scores (removes differences in location/scale/shape
##      of the marginals; H0: same Spearman correlation in both groups) ------------------------------------------------------
nscore_within_group <- function(M, idx) {
  out <- M
  for (g in c("CA", "NP")) { i <- idx[[g]]; out[i, ] <- qnorm((apply(M[i, , drop = FALSE], 2, rank) - 0.5) / length(i)) }
  out
}
perm_delta_rho_chunk <- function(seed, nb, Zm, Ze, grp, delta) {
  set.seed(seed); cnt <- matrix(0L, ncol(Zm), ncol(Ze))
  for (b in seq_len(nb)) {
    pg <- sample(grp); iC <- which(pg == "CA"); iN <- which(pg == "NP")
    d <- cor(rank_cols(Zm[iC, , drop = FALSE]), rank_cols(Ze[iC, , drop = FALSE])) -
         cor(rank_cols(Zm[iN, , drop = FALSE]), rank_cols(Ze[iN, , drop = FALSE]))
    cnt <- cnt + (abs(d) >= abs(delta) - 1e-12)
  }
  cnt
}
perm_delta_rho <- function(Xm, Xe, grp, delta, B = 5000L, seed = SEED, cores = 1L) {
  idx <- list(CA = which(grp == "CA"), NP = which(grp == "NP"))
  Zm <- nscore_within_group(Xm, idx); Ze <- nscore_within_group(Xe, idx)
  chunks <- rep(ceiling(B / cores), cores)
  cnts <- parallel::mclapply(seq_along(chunks), function(k) perm_delta_rho_chunk(seed * 100L + k, chunks[k], Zm, Ze, grp, delta),
                             mc.cores = cores, mc.set.seed = TRUE)
  (1 + Reduce(`+`, cnts)) / (sum(chunks) + 1)
}

## ---- NEW: stratified bootstrap of rho_CA, rho_NP and delta (percentiles). With cores > 1 the percentiles of each chunk are
##      averaged (APPROXIMATION of the original script); with cores = 1 it is the exact percentile of B resamples. -------------
boot_rho_chunk <- function(seed, nb, Xm, Xe, idx) {
  set.seed(seed); out <- array(NA_real_, c(nb, ncol(Xm), ncol(Xe), 3))
  for (b in seq_len(nb)) {
    iC <- sample(idx$CA, replace = TRUE); iN <- sample(idx$NP, replace = TRUE)
    rc <- cor(rank_cols(Xm[iC, , drop = FALSE]), rank_cols(Xe[iC, , drop = FALSE]))
    rn <- cor(rank_cols(Xm[iN, , drop = FALSE]), rank_cols(Xe[iN, , drop = FALSE]))
    out[b, , , 1] <- rc; out[b, , , 2] <- rn; out[b, , , 3] <- rc - rn
  }
  out
}
boot_rho_ci <- function(Xm, Xe, idx, B = 1000L, seed = SEED, cores = 1L) {
  bchunks <- rep(ceiling(B / cores), cores)
  bres <- parallel::mclapply(seq_along(bchunks), function(k) {
    a <- boot_rho_chunk(seed * 200L + k, bchunks[k], Xm, Xe, idx); apply(a, c(2, 3, 4), quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  }, mc.cores = cores, mc.set.seed = TRUE)
  Reduce(`+`, bres) / length(bres)        # dims: 2 (lo,hi) x taxa x metabolites x 3 (CA, NP, delta)
}

## ---- NEW: evidence classification (revision plan, phase 6.3): A within-group, B between-group, C exploratory -----------------
classify_evidence <- function(tab, alpha = 0.05) {
  dplyr::mutate(tab, evidence_class = dplyr::case_when(
    FDR_delta_perm < alpha ~ "B: between-group difference (FDR<0.05)",
    FDR_CA < alpha | FDR_NP < alpha ~ "A: within-group association (FDR<0.05)",
    TRUE ~ "C: exploratory (no FDR support)"))
}
