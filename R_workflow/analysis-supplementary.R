## =====================================================================================================
## analysis-supplementary.R  --  ANALYSIS layer, supplementary
## Exports each sheet of a supplementary .xlsx to CSV (UTF-8, comma, "\n"; row 1 = table title, row 2 = header).
## Origin: export of Supplementary_tables_COMPACT_v3.xlsx (NEW).
## =====================================================================================================
suppressMessages({ library(readxl) })

## Sheet -> CSV; returns sheet, file, rows and columns (shape check)
xlsx_sheets_to_csv <- function(xlsx, outdir, sheets = readxl::excel_sheets(xlsx)) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  do.call(rbind, lapply(sheets, function(s) {
    m <- as.data.frame(suppressMessages(read_excel(xlsx, sheet = s, col_names = FALSE, col_types = "text", .name_repair = "minimal")), stringsAsFactors = FALSE)
    f <- file.path(outdir, paste0(gsub("[^A-Za-z0-9]+", "_", s), ".csv"))
    write.table(m, f, sep = ",", row.names = FALSE, col.names = FALSE, na = "", qmethod = "double", fileEncoding = "UTF-8", eol = "\n")
    data.frame(sheet = s, file = basename(f), n_rows = nrow(m), n_cols = ncol(m)) }))
}
