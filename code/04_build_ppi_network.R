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
if (!requireNamespace('igraph', quietly = TRUE)) {
  stop('Package igraph is required for PPI centrality scoring. Run _install_packages.R or set cfg$install_missing_packages=TRUE.')
}
if (!requireNamespace('ggplot2', quietly = TRUE)) {
  stop('Package ggplot2 is required to render PPI figures. Run _install_packages.R or set cfg$install_missing_packages=TRUE.')
}
pe <- np_build_ppi_tables(cfg)
main <- np_ppi_main_subgraph(cfg, pe$nodes, pe$edges)
if (!is.null(main$qc) && 'main_subgraph_status' %in% names(main$qc)) {
  main$nodes$main_subgraph_status <- main$qc$main_subgraph_status[1]
}
# 以同一份节点、边和中心性分别输出拓扑图与同心圆图。
net_note <- np_ppi_network_note(cfg, pe$edge_source)
for (layout in c('topology', 'concentric'))
  np_ppi_write_full_figure(cfg, pe$nodes, pe$edges, p$figures, layout, net_note)
core_qc <- np_ppi_write_core_figure(cfg, pe$nodes, pe$edges, p$figures, network_note = net_note)
main_qc <- if (!is.null(main$qc)) main$qc else data.frame()
np_write_csv(data.frame(full_node_count=nrow(pe$nodes),
                        full_edge_count=nrow(pe$edges),
                        main_node_count=nrow(main$nodes),
                        main_edge_count=nrow(main$edges),
                        centrality_method=pe$centrality_method %||% 'igraph_full',
                        edge_color=np_nature()$neutral_dark,
                        edge_alpha='0.16–0.45 (scored); 0.32 (unscored)',
                        label_rule=cfg$ppi_label_rule,
                        main_qc[, setdiff(names(main_qc), 'centrality_method'), drop=FALSE],
                        core_qc,
                        stringsAsFactors=FALSE),
             file.path(p$qc,'ppi_network_qc.csv'))
