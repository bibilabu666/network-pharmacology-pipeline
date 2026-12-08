if (exists('.np_stage_config', inherits = FALSE)) {
  cfg <- .np_stage_config
} else {
  .np_step_dir <- if (exists('script_dir', inherits = FALSE)) script_dir else {
    files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
    argv <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
    if (length(files)) dirname(tail(files, 1L)[[1L]]) else if (length(argv)) dirname(argv[1L])
    else if (file.exists(file.path('code', '_stage_setup.R'))) 'code' else '.'
  }
  source(file.path(.np_step_dir, '_stage_setup.R'), local = TRUE, encoding = 'UTF-8')
}
p <- np_paths(cfg)

metadata <- np_study_metadata(cfg)
geo_path <- np_input(cfg, 'geo_deg.csv')
if (!cfg$enable_geo || !file.exists(geo_path)) {
  np_write_csv(data.frame(enable_geo = cfg$enable_geo,
                          status = 'missing_geo_deg'),
               file.path(p$qc, 'geo_validation_qc.csv'))
  if (isTRUE(cfg$require_geo)) stop('GEO input missing and require_geo=TRUE')
  np_skip_step('GEO differential expression step skipped - enable_geo=',
       cfg$enable_geo, ', geo_deg.csv found=', file.exists(geo_path))
}

# Data prep only. GEO figures are rendered in step 10 after step 07 produces
# phase8_candidate_core_targets.csv, so labels and legends use real candidates.
d <- np_clean_geo(cfg)
np_write_csv(np_geo_status(cfg, d, include_candidates = FALSE),
             file.path(p$tables, 'phase7_geo_intersection_target_status.csv'))

np_write_csv(data.frame(enable_geo = TRUE,
                        geo_rows = nrow(d),
                        evidence_role = 'expression_support',
                        study_design = if (is.null(metadata)) 'not_supplied' else 'declared',
                        significant_deg = sum(np_geo_is_significant(d$deg_status)),
                        # 多探针折叠（2026-11-09 自查 T4）：geo_rows 是折叠后的基因数
                        valid_input_rows = attr(d, 'n_valid_rows') %||% nrow(d),
                        multi_probe_genes = attr(d, 'n_multi_probe_genes') %||% 0L,
                        probe_direction_conflict_genes = attr(d, 'n_direction_conflict_genes') %||% 0L,
                        multi_probe_rule = 'one row per gene: prefer the row whose input name is the official symbol, then smallest adj_p_value, then larger |log2FC|; pharmacology alias overrides (e.g. COX2 -> PTGS2) are not applied to GEO'),
             file.path(p$qc, 'geo_validation_qc.csv'))
