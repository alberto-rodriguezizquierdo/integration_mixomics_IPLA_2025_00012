## docker_package_versions.R -- writes docker_package_versions.md with the ACTUAL versions installed in the container.
## Uso: docker exec mixomics Rscript /mnt/data/facility/2026_00035/R_workflow/docker_package_versions.R <imagen> <image_id> <fecha_creacion>
args <- commandArgs(trailingOnly = TRUE); img <- if (length(args) >= 1) args[1] else "?"; imgid <- if (length(args) >= 2) args[2] else "?"; created <- if (length(args) >= 3) args[3] else "?"
WF <- "/mnt/data/facility/2026_00035/R_workflow"; PROJ <- "/mnt/data/facility/2026_00035"
files <- c(list.files(WF, pattern = "\\.R$", full.names = TRUE), file.path(PROJ, "report_workflow_general.Rmd"))
txt <- unlist(lapply(files, readLines, warn = FALSE))
used <- sort(unique(c(unlist(regmatches(txt, gregexpr("(?<=library\\()[A-Za-z0-9.]+", txt, perl = TRUE))),
                      unlist(regmatches(txt, gregexpr("(?<=requireNamespace\\(\")[A-Za-z0-9.]+", txt, perl = TRUE))),
                      unlist(regmatches(txt, gregexpr("[A-Za-z][A-Za-z0-9.]+(?=::)", txt, perl = TRUE))))))
used <- setdiff(used, c("base", "stats", "utils", "graphics", "grDevices", "methods", "parallel", "tools", "grid", "datasets", "compiler", "mixOmics_", "pkg", "dplyr_"))
used <- used[used %in% rownames(installed.packages()) | TRUE]
ip <- installed.packages(fields = c("Repository", "RemoteType", "biocViews", "Built"))
src <- function(p) { if (!p %in% rownames(ip)) return("NOT INSTALLED"); d <- ip[p, ]; if (!is.na(d["RemoteType"])) return(d["RemoteType"]); if (!is.na(d["biocViews"])) return("Bioconductor"); if (!is.na(d["Repository"])) return(d["Repository"]); "other/base" }
ver <- function(p) if (p %in% rownames(ip)) unname(ip[p, "Version"]) else "NOT INSTALLED"
orig <- c("knitr", "kableExtra", "ggplot2", "tidyverse", "MetaboAnalystR", "MatrixGenerics", "mixOmics", "compositions", "plotly", "dendextend", "ggdendro", "RColorBrewer", "patchwork", "NetCoMi", "igraph", "ggraph", "SPRING", "SpiecEasi", "ggnewscale")
tbl <- function(pk) c("| Package | Version | Source |", "|---|---|---|", vapply(pk, function(p) sprintf("| %s | %s | %s |", p, ver(p), src(p)), ""))
si <- sessionInfo()
out <- c("# Docker package versions - project 2026_00035", "",
  sprintf("Generated: %s (output of `R_workflow/docker_package_versions.R`, run INSIDE the container; nothing is typed by hand).", format(Sys.time(), "%Y-%m-%d %H:%M %Z")), "",
  "## Container", "", sprintf("- Container name: `mixomics`"), sprintf("- Image: `%s`", img), sprintf("- Image ID: `%s`", imgid), sprintf("- Image created: %s", created),
  sprintf("- OS: %s", si$running), sprintf("- %s", R.version.string), sprintf("- Platform: %s", R.version$platform),
  sprintf("- BLAS: %s", si$BLAS), sprintf("- LAPACK: %s", sub(";.*", "", si$LAPACK)), sprintf("- Locale: %s | Timezone: %s", Sys.getlocale("LC_CTYPE"), Sys.timezone()),
  sprintf("- Pandoc: %s", tryCatch(as.character(rmarkdown::pandoc_version()), error = function(e) "n/a")),
  sprintf("- RNG used by the workflow: L'Ecuyer-CMRG, seed 123"), sprintf("- Installed packages (total): %d", nrow(ip)), "",
  "## Packages called by the workflow (R_workflow/*.R and report_workflow_general.Rmd)", "",
  "Detected automatically from `library()`, `requireNamespace()` and `pkg::` calls in the files.", "", tbl(used), "",
  "## Packages of the original Rmd (report_2026_00018_spearman_corr.Rmd) and their status in this container", "", tbl(orig), "",
  "Note: `SPRING`, `SpiecEasi` and `NetCoMi` are loaded by the original Rmd but the Spearman workflow does not call them; their status is given for completeness.", "",
  "## Full list of installed packages", "", "| Package | Version | Source |", "|---|---|---|",
  vapply(sort(rownames(ip)), function(p) sprintf("| %s | %s | %s |", p, ver(p), src(p)), ""), "")
writeLines(out, file.path(PROJ, "response_reviewer/scripts/docker_package_versions.md"))
cat("written:", length(out), "lines;", length(used), "workflow packages\n")
