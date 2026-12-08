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
inter <- np_read_csv(file.path(p$cleaned, 'phase3_drug_disease_intersection_targets.csv'))
genes <- inter$gene_symbol

background <- np_enrichment_background(cfg)
go <- np_go_enrichment(cfg, genes, background)
np_write_csv(go, file.path(p$tables, 'go_bp_all.csv'))
gom <- np_select_go_main(go, cfg)
np_write_csv(gom, file.path(p$tables, 'go_bp_main_recommended_v2.csv'))

# B13 GO 冗余合并（2026-11-15）：只新增辅助表，不改主表/评分/H-C-T/原 GO 图。
# 失败不中断流程。
tryCatch({
  source(file.path(NP_FUNCTION_DIR, 'utils_go_dedup.R'), encoding = 'UTF-8')
  invisible(np_go_dedup(go, cfg))
}, error = function(e) message('GO 去冗余失败（不影响主流程）：', conditionMessage(e)))

kegg <- np_kegg_enrichment(cfg, genes, background)
np_write_csv(kegg, file.path(p$tables, 'kegg_all.csv'))
ks <- np_select_kegg(kegg, cfg)
np_write_csv(ks$main, file.path(p$tables, 'kegg_main_recommended_strict_padjust.csv'))
np_write_csv(ks$excluded, file.path(p$tables, 'kegg_excluded_from_main_strict_padjust.csv'))

fmt <- function(x) format(signif(as.numeric(x), 4), scientific = FALSE, trim = TRUE)
kegg_cache <- np_parse_kegg_cache(cfg)
np_write_csv(data.frame(
  input_intersection_genes = length(unique(np_clean_gene_symbol(genes, case = 'keep'))),
  go_rows = nrow(go),
  go_main_rows = nrow(gom),
  kegg_rows = nrow(kegg),
  kegg_main_rows = nrow(ks$main),
  enrichment_padjust_cutoff = np_cfg_get(cfg, 'enrichment_padjust_cutoff', 0.05),
  strict_kegg_rule = sprintf('p.adjust < %s', fmt(np_cfg_get(cfg, 'enrichment_padjust_cutoff', 0.05))),
  go_ontology = np_cfg_get(cfg, 'go_ontology', 'BP'),
  go_main_mode = np_cfg_get(cfg, 'go_main_mode', 'significance'),
  go_main_top_n = np_cfg_get(cfg, 'go_main_top_n', 15),
  kegg_organism = np_cfg_get(cfg, 'kegg_organism', 'hsa'),
  kegg_main_top_n = np_cfg_get(cfg, 'kegg_main_top_n', 20),
  kegg_cache_available = !is.null(kegg_cache),
  kegg_cache_pathway_list = cfg$kegg_cache_files$pathway_list,
  kegg_cache_gene_to_pathway = cfg$kegg_cache_files$gene_to_pathway,
  enrich_min_gs_size = np_cfg_get(cfg, 'enrich_min_gs_size', 10),
  enrich_max_gs_size = np_cfg_get(cfg, 'enrich_max_gs_size', 500),
  mechanism_module_count = length(np_cfg_get(cfg, 'mechanism_modules', list())),
  stringsAsFactors = FALSE
), file.path(p$qc, 'enrichment_qc.csv'))

# Reproducibility provenance: exact annotation-package versions, KEGG run mode
# (offline cache vs live), cache fingerprint and the gene-set-size window.
provenance <- np_enrichment_provenance(cfg, kegg_mode_actual = attr(kegg, 'kegg_mode'))
provenance$background_source <- if (is.null(background$entrez)) 'annotated_database' else background$path
provenance$background_md5 <- background$md5
for (kind in c('go', 'kegg')) {
  values <- attr(if (kind == 'go') go else kegg, 'ora')
  for (key in names(values)) provenance[[paste(kind, key, sep = '_')]] <- values[[key]]
}
np_write_csv(provenance, file.path(p$qc, 'enrichment_provenance.csv'))
if (!is.null(background$entrez)) {
  np_write_csv(data.frame(entrez_id = background$entrez), file.path(p$qc, 'enrichment_background_snapshot.csv'))
  baseline <- list(go = np_go_enrichment(cfg, genes, list(entrez = NULL)),
                   kegg = np_kegg_enrichment(cfg, genes, list(entrez = NULL), cache_override = attr(kegg, 'snapshot')))
  collect <- function(primary, alt, kind) merge(
    transform(primary[, c('ID','p.adjust','Count')], source = rep(kind, nrow(primary))),
    alt[, c('ID','p.adjust','Count')], by = 'ID', all = TRUE, suffixes = c('_project','_database'))
  np_write_csv(rbind(collect(go, baseline$go, 'GO'), collect(kegg, baseline$kegg, 'KEGG')),
               file.path(p$qc, 'enrichment_background_sensitivity.csv'))
}
