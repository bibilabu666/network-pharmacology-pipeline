np_clean_gene_symbol <- function(x, case = 'upper') {
  y <- trimws(as.character(x))
  invalid <- c('', 'NA', 'N/A', 'na', 'n/a', 'None', 'none', 'NULL', 'null',
               'Unknown', 'unknown', '-', '.')
  y[y %in% invalid] <- NA_character_
  if (tolower(case) == 'upper') y <- toupper(y)
  y
}

np_normalize_col_name <- function(x) {
  tolower(gsub('[ ._\\-#/()\\[\\]:]+', '', as.character(x), perl = TRUE))
}

np_find_column <- function(names_vec, candidates) {
  if (is.null(names_vec) || !length(names_vec)) return(NA_character_)
  n_raw <- tolower(as.character(names_vec))
  c_raw <- tolower(as.character(candidates))
  hit <- match(c_raw, n_raw)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(names_vec[[hit[[1]]]])
  n_norm <- np_normalize_col_name(names_vec)
  c_norm <- np_normalize_col_name(candidates)
  hit <- match(c_norm, n_norm)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(names_vec[[hit[[1]]]])
  for (cand in c_raw) {
    idx <- which(grepl(cand, n_raw, fixed = TRUE))
    if (length(idx)) return(names_vec[[idx[[1]]]])
  }
  NA_character_
}

# 只按列名精确匹配（不分大小写、忽略空格和标点），不做"包含"匹配。用于统计量列：
# np_find_column 最后一步是子串匹配，会把 abs_log2FC 当成 log2FC（方向全变成上调）、把 adj_p_value 当成原始 P 值
# （2026-11-02 复查发现，与第三方审查 Q10 同类）。
np_find_column_exact <- function(names_vec, candidates) {
  if (is.null(names_vec) || !length(names_vec)) return(NA_character_)
  hit <- match(np_normalize_col_name(candidates), np_normalize_col_name(names_vec))
  hit <- hit[!is.na(hit)]
  if (length(hit)) names_vec[[hit[[1]]]] else NA_character_
}

# GEO 差异表统计量列的候选列名：界面上传检查、第 1 步输入检查、第 6 步清洗共用这一份
# （以前三处各写一份：第 1 步认 "adjusted P value"，清洗不认，检查通过后第 6 步才报缺列）
NP_GEO_STAT_COLS <- list(
  log2_fold_change = c('log2_fold_change', 'log2FC', 'logFC', 'log2 Fold Change', 'log2FoldChange'),
  p_value = c('p_value', 'P.Value', 'pvalue', 'P value', 'PValue'),
  adj_p_value = c('adj_p_value', 'adj.P.Val', 'padj', 'FDR', 'adjusted P value')
)

np_gene_col <- function(df) {
  col <- np_find_column(names(df), c('gene_symbol','target_gene','gene','symbol','target','Gene Symbol','Common name'))
  if (is.na(col)) stop('No gene column found. Columns: ', paste(names(df), collapse=', '))
  col
}

np_first_existing_col <- function(df, candidates, required = TRUE) {
  col <- np_find_column(names(df), candidates)
  if (is.na(col) && required) {
    stop('Missing required column among: ', paste(candidates, collapse = ', '))
  }
  col
}
