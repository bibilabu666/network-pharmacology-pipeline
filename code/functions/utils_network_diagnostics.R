.np_nd_genes <- function(x) {
  x <- as.character(x)
  sort(unique(x[!is.na(x) & nzchar(trimws(x))]), method = 'radix')
}

.np_nd_int <- function(x, lo, hi, label) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x != floor(x) || x < lo || x > hi)
    stop(paste0(label, '必须是', lo, '到', hi, '的整数'))
  as.integer(x)
}

np_nd_graph <- function(edges, vertices = NULL) {
  edges <- edges[!is.na(edges$node1) & !is.na(edges$node2) & nzchar(trimws(edges$node1)) &
                   nzchar(trimws(edges$node2)), c('node1', 'node2'), drop = FALSE]
  edges <- np_ppi_canonical_edges(edges)
  vertices <- .np_nd_genes(c(vertices, edges$node1, edges$node2))
  igraph::graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = vertices))
}

np_nd_centrality <- function(g) {
  nm <- igraph::V(g)$name
  deg <- igraph::degree(g)
  active <- nm[deg > 0]
  out <- data.frame(gene_symbol = nm, degree = as.numeric(deg), score = 0)
  if (!length(active)) return(out)
  h <- if (length(active) == length(nm)) g else igraph::induced_subgraph(g, active)
  basic <- np_ppi_basic_metrics(h)
  out$score[match(basic$gene_symbol, nm)] <- np_ppi_integrated_centrality(basic, np_ppi_distance_centrality(h))
  out
}

np_nd_null <- function(observed, draws, tail = 'lower') {
  if (!tail %in% c('lower', 'upper')) stop('未知的经验检验方向')
  good <- is.finite(draws)
  n <- length(draws)
  if (!is.finite(observed) || n < 2L || !all(good))
    return(list(null_mean = NA_real_, null_sd = NA_real_, z = NA_real_, empirical_p = NA_real_,
                n_null = sum(good), monte_carlo_se = NA_real_, minimum_empirical_p = NA_real_, status = 'incomplete_or_nonfinite_null'))
  mu <- mean(draws); sig <- stats::sd(draws)
  p <- (1 + sum(if (tail == 'lower') draws <= observed else draws >= observed)) / (n + 1)
  degenerate <- !is.finite(sig) || sig <= 1e-12
  list(null_mean = mu, null_sd = sig, z = if (degenerate) NA_real_ else (observed - mu) / sig,
       empirical_p = p, n_null = n, monte_carlo_se = sqrt(p * (1 - p) / (n + 1)),
       minimum_empirical_p = 1 / (n + 1), status = if (degenerate) 'degenerate_null_z_unavailable' else 'ok')
}

np_nd_bins <- function(g, minimum = 100L) {
  minimum <- .np_nd_int(minimum, 1, 1000000, '度分层最少节点数')
  deg <- igraph::degree(g)
  groups <- split(names(deg), as.character(deg))
  groups <- groups[order(as.numeric(names(groups)))]
  bins <- list(); pending <- character()
  for (group in groups) {
    pending <- c(pending, group)
    if (length(pending) >= minimum) {
      bins[[length(bins) + 1L]] <- sort(pending, method = 'radix')
      pending <- character()
    }
  }
  if (length(pending)) {
    if (length(bins)) bins[[length(bins)]] <- c(bins[[length(bins)]], pending)
    else bins <- list(pending)
  }
  membership <- setNames(integer(length(deg)), names(deg))
  for (i in seq_along(bins)) membership[bins[[i]]] <- i
  list(pools = bins, membership = membership,
       table = data.frame(gene_symbol = names(deg), degree = as.numeric(deg), bin = as.integer(membership)))
}

np_nd_sample <- function(genes, bins) {
  genes <- .np_nd_genes(genes)
  ids <- bins$membership[genes]
  if (anyNA(ids)) stop('随机集合包含背景外节点')
  unlist(lapply(split(genes, ids), function(group) {
    pool <- bins$pools[[bins$membership[group[1]]]]
    pool[sample.int(length(pool), length(group), replace = FALSE)]
  }), use.names = FALSE)
}

np_nd_adjacency <- function(g) {
  stats::setNames(lapply(igraph::as_adj_list(g, mode = 'all'), as.integer), igraph::V(g)$name)
}

np_nd_nearest <- function(g, targets, adjacency = np_nd_adjacency(g)) {
  frontier <- match(.np_nd_genes(targets), names(adjacency))
  if (!length(frontier) || anyNA(frontier)) stop('最近距离的目标集为空或不在图中')
  distance <- rep(Inf, length(adjacency))
  distance[frontier] <- 0
  depth <- 0L
  while (length(frontier)) {
    next_level <- unique(unlist(adjacency[frontier], use.names = FALSE))
    frontier <- next_level[is.infinite(distance[next_level])]
    depth <- depth + 1L
    distance[frontier] <- depth
  }
  stats::setNames(distance, names(adjacency))
}

np_nd_distance <- function(g, from, to, adjacency = np_nd_adjacency(g)) {
  from <- .np_nd_genes(from); to <- .np_nd_genes(to)
  if (!length(from) || !length(to)) return(NA_real_)
  if (length(setdiff(from, names(adjacency)))) stop('距离集合包含背景外节点')
  mean(np_nd_nearest(g, to, adjacency)[from])
}

np_nd_overlap <- function(a, b, universe) {
  universe <- .np_nd_genes(universe)
  a <- intersect(.np_nd_genes(a), universe); b <- intersect(.np_nd_genes(b), universe)
  k <- length(intersect(a, b)); n <- length(universe)
  data.frame(universe_n = n, drug_n = length(a), disease_n = length(b), overlap_n = k,
             expected_overlap = if (n) length(a) * length(b) / n else NA_real_,
             upper_tail_p = if (n && length(a) && length(b))
               stats::phyper(k - 1L, length(b), n - length(b), length(a), lower.tail = FALSE) else NA_real_,
             null_model = 'uniform_subsets_conditional_on_network_vertex_universe_not_degree_matched',
             interpretation = '条件集合重叠检验，非网络距离检验；输入靶点数据库的选择偏倚未被消除')
}

# 每批只写新计算的样本，间断后读回连续且校验通过的分片。
.np_nd_draws <- function(path, signature, n, seed, draw) {
  dir <- paste0(path, '.chunks')
  values <- vector('list', n)
  count <- 0L
  validate <- function(x) {
    if (is.null(x)) return(NULL)
    if (!identical(x$signature, signature) || !identical(x$n, n) ||
        (!is.null(x$seed) && !identical(as.integer(x$seed), as.integer(seed))))
      stop('网络诊断检查点与运行设置不匹配。', call. = FALSE)
    if (!is.list(x$values) || length(x$values) > n ||
        (!is.null(x$checksum) && !identical(x$checksum, digest::digest(x$values, algo = 'sha256'))))
      return(NULL)
    x
  }
  read_verified <- function(file) {
    if (!file.exists(file)) return(NULL)
    validate(tryCatch(readRDS(file), error = function(e) NULL))
  }
  state <- read_verified(path)
  if (is.null(state)) state <- read_verified(paste0(path, '.previous'))
  if (!is.null(state)) {
    count <- length(state$values)
    values[seq_len(count)] <- state$values
  }
  for (file in sort(list.files(dir, pattern = '^[0-9]+[.]rds$', full.names = TRUE), method = 'radix')) {
    chunk <- read_verified(file)
    if (is.null(chunk) || !isTRUE(chunk$start <= count + 1L)) break
    last <- chunk$start + length(chunk$values) - 1L
    if (chunk$start < 1L || last > n) break
    if (last > count) {
      take <- seq.int(count + 1L, last)
      values[take] <- chunk$values[take - chunk$start + 1L]
      count <- last
    }
  }
  record <- function(x) list(signature = signature, n = n, seed = seed, values = x,
                             checksum = digest::digest(x, algo = 'sha256'))
  while (count < n) {
    first <- count + 1L
    end <- min(n, 25L * (count %/% 25L + 1L))
    ids <- seq.int(first, end)
    for (id in ids)
      values[id] <- list(.np_with_seed(as.integer((as.double(seed) + id) %% 2147483646), draw(id)))
    chunk <- c(record(values[ids]), list(start = first))
    .np_batch_write_atomic(file.path(dir, sprintf('%06d.rds', first)), function(file) saveRDS(chunk, file))
    count <- end
    message(sprintf('网络诊断 %s：%d/%d（检查点已保存）', basename(path), count, n))
  }
  if (is.null(state) || length(state$values) != n)
    .np_batch_write_atomic(path, function(file) saveRDS(record(values), file))
  values
}

np_nd_degree_reference <- function(g, centrality) {
  rows <- lapply(seq_len(nrow(centrality)), function(i) {
    peers <- centrality$score[centrality$degree == centrality$degree[i] & centrality$gene_symbol != centrality$gene_symbol[i]]
    st <- np_nd_null(centrality$score[i], peers, 'upper')
    data.frame(gene_symbol = centrality$gene_symbol[i], degree = centrality$degree[i],
               as.data.frame(st), reference = 'same_exact_degree_other_nodes_in_current_intersection_graph')
  })
  tab <- do.call(rbind, rows)
  tab$bh_p <- stats::p.adjust(tab$empirical_p, 'BH')
  tab$interpretation <- '同度其他节点的条件参考，非靶点因果重要性检验；无足够同度节点时不提供z/P'
  tab
}

np_nd_rewire <- function(g, path, signature, n, seed) {
  observed <- np_nd_centrality(g)
  key <- function(e) paste(pmin(e[, 1], e[, 2]), pmax(e[, 1], e[, 2]), sep = ':')
  original <- key(igraph::as_edgelist(g, names = FALSE))
  draws <- .np_nd_draws(path, signature, n, seed, function(i) {
    if (igraph::ecount(g) < 2L) return(list(score = observed$score, edge_overlap = 1, graph_key = 'fixed'))
    h <- igraph::rewire(g, igraph::keeping_degseq(loops = FALSE, niter = 20 * igraph::ecount(g)))
    if (!igraph::is_simple(h) || !identical(as.numeric(igraph::degree(h)), as.numeric(igraph::degree(g))))
      stop('保度重连未保持简单图或逐节点度数')
    current <- key(igraph::as_edgelist(h, names = FALSE))
    list(score = np_nd_centrality(h)$score, edge_overlap = mean(current %in% original),
         graph_key = digest::digest(sort(current), algo = 'sha256'))
  })
  mat <- do.call(rbind, lapply(draws, `[[`, 'score'))
  tab <- do.call(rbind, lapply(seq_len(nrow(observed)), function(j)
    data.frame(gene_symbol = observed$gene_symbol[j], observed_centrality = observed$score[j],
               as.data.frame(np_nd_null(observed$score[j], mat[, j], 'upper')))))
  tab$bh_p <- stats::p.adjust(tab$empirical_p, method = 'BH')
  tab$mean_edge_overlap <- mean(vapply(draws, `[[`, numeric(1), 'edge_overlap'))
  tab$log10_unconstrained_graph_count_upper_bound <- lchoose(choose(igraph::vcount(g), 2), igraph::ecount(g)) / log(10)
  tab$distinct_rewired_graphs <- length(unique(vapply(draws, function(x) x$graph_key, character(1))))
  tab$null_model <- 'independent_from_observed_simple_graph_20_times_edges_swap_trials_degree_fixed_not_mixing_guarantee'
  list(table = tab, draws = mat)
}

.np_nd_components <- function(score, weights, scheme) {
  columns <- np_score_columns(scheme)
  if (any(!unname(columns) %in% names(score)) || any(!c('component', 'active_weight') %in% names(weights)))
    stop('缺少实际生效的评分分项或权重，不能猜测敏感性')
  m <- np_score_matrix(score, columns)
  w <- weights$active_weight[match(names(columns), weights$component)]
  if (any(!is.finite(m)) || any(!is.finite(w)) || any(w < 0)) stop('评分分项或实际权重无效')
  configured <- weights$configured_weight[match(names(columns), weights$component)]
  if (length(configured) != length(w) || any(!is.finite(configured)) || any(configured < 0))
    stop('缺少有效的配置权重，不能重判阈值情景的活跃分项')
  list(matrix = m, weights = setNames(w, names(columns)), configured = setNames(configured, names(columns)))
}

np_nd_rank <- function(score, matrix, weights, ppi_rank, scheme) {
  value <- np_weighted_score(matrix, weights)
  order <- if (scheme == 'default_v1') order(-signif(value, 10), score$gene_symbol) else
    order(-signif(value, 10), ppi_rank, score$gene_symbol)
  rank <- integer(nrow(score)); rank[order] <- seq_len(nrow(score))
  list(score = value, rank = rank)
}

np_nd_sensitivity <- function(score, weights, scheme, threshold_centralities = list()) {
  basis <- .np_nd_components(score, weights, scheme)
  m <- basis$matrix; w <- basis$weights
  base <- np_nd_rank(score, m, w, score$ppi_rank, scheme)
  if (any(abs(base$score - score$integrated_score) > 1e-8) || any(base$rank != score$integrated_rank))
    stop('敏感性基线未复现本次原分数/排名，拒绝继续')
  rows <- list()
  add <- function(label, result) {
    rows[[length(rows) + 1L]] <<- data.frame(gene_symbol = score$gene_symbol, scenario = label,
      baseline_rank = base$rank, diagnostic_rank = result$rank, diagnostic_score = result$score,
      rank_shift = result$rank - base$rank)
  }
  for (key in names(w)[w > 0]) for (factor in c(0.8, 1.2)) {
    alt <- w; alt[key] <- w[key] * factor
    add(paste0('one_weight_', key, '_x', factor), np_nd_rank(score, m, alt, score$ppi_rank, scheme))
  }
  for (key in names(w)[w > 0]) {
    alt <- w
    alt[key] <- 0
    other_ppi <- if (key == 'ppi') rep.int(0L, nrow(score)) else score$ppi_rank
    add(paste0('leave_out_', key), np_nd_rank(score, m, alt, other_ppi, scheme))
  }
  for (key in names(threshold_centralities)) {
    alt_ppi <- threshold_centralities[[key]]
    raw <- alt_ppi$score[match(score$gene_symbol, alt_ppi$gene_symbol)]
    if (any(!is.finite(raw))) stop('阈值敏感性缺少靶点的PPI分数')
    alt <- m
    alt[, 'ppi'] <- if (length(unique(raw)) <= 1L) 0 else (raw - min(raw)) / diff(range(raw))
    ww <- w
    ww['ppi'] <- if (any(alt[, 'ppi'] > 0)) basis$configured['ppi'] else 0
    pr <- integer(nrow(score)); pr[order(-signif(raw, 10), score$gene_symbol)] <- seq_len(nrow(score))
    add(paste0('STRING_threshold_', key, '_PPI_only_other_evidence_frozen'), np_nd_rank(score, alt, ww, pr, scheme))
  }
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

np_nd_proximity <- function(g, drug, disease, bins, path, signature, n, seed) {
  adjacency <- np_nd_adjacency(g)
  observed <- np_nd_distance(g, drug, disease, adjacency)
  draws <- .np_nd_draws(path, signature, n, seed, function(i)
    np_nd_distance(g, np_nd_sample(drug, bins), np_nd_sample(disease, bins), adjacency))
  values <- unlist(draws, use.names = FALSE)
  list(table = data.frame(distance = observed, as.data.frame(np_nd_null(observed, values, 'lower')),
                         metric = 'mean_drug_to_nearest_disease_unweighted_hops_overlap_zero',
                         null_model = 'both_sets_independently_sampled_without_replacement_within_degree_bins',
                         interpretation = '负z仅表示相对该网络随机背景更近，不证明疗效或因果关系'),
       draws = data.frame(replicate = seq_along(values), distance = values))
}

np_nd_herb_swap <- function(sets, trials) {
  if (length(sets) < 2L) return(sets)
  for (i in seq_len(trials)) {
    pair <- sample.int(length(sets), 2L, replace = FALSE)
    a <- setdiff(sets[[pair[1]]], sets[[pair[2]]]); b <- setdiff(sets[[pair[2]]], sets[[pair[1]]])
    if (!length(a) || !length(b)) next
    common <- intersect(sets[[pair[1]]], sets[[pair[2]]])
    pool <- c(a, b)
    take <- sample.int(length(pool), length(a), replace = FALSE)
    sets[[pair[1]]] <- c(common, pool[take])
    sets[[pair[2]]] <- c(common, pool[-take])
  }
  lapply(sets, .np_nd_genes)
}

np_nd_herb_distance <- function(sets, distances, pairs) {
  vapply(seq_len(ncol(pairs)), function(i) {
    a <- sets[[pairs[1, i]]]; b <- sets[[pairs[2, i]]]
    if (!length(a) || !length(b)) return(NA_real_)
    d <- distances[a, b, drop = FALSE]
    (mean(apply(d, 1, min)) + mean(apply(d, 2, min))) / 2
  }, numeric(1))
}

np_nd_herbs <- function(g, sets, path, signature, n, seed) {
  original_sets <- lapply(sets, .np_nd_genes)
  sets <- lapply(original_sets, function(x) intersect(x, igraph::V(g)$name))
  sets <- sets[order(names(sets), method = 'radix')]
  if (length(sets) < 2L) return(list(table = data.frame(), draws = data.frame(), coverage = data.frame()))
  pool <- .np_nd_genes(unlist(sets, use.names = FALSE))
  if (length(pool) > 3000L) stop('药材关系分析目标并集超过3000，未隐式截断；请明确分批分析')
  distances <- igraph::distances(g, v = pool, to = pool, weights = NA)
  pairs <- utils::combn(seq_along(sets), 2L)
  observed <- np_nd_herb_distance(sets, distances, pairs)
  frequencies <- function(x) table(unlist(x, use.names = FALSE))
  draws <- .np_nd_draws(path, signature, n, seed, function(i) {
    alt <- np_nd_herb_swap(sets, max(1L, 10L * length(sets)))
    if (!identical(lengths(alt), lengths(sets)) || !identical(frequencies(alt), frequencies(sets)))
      stop('药材集抽样未保持每味药靶点数及每靶点药材频次')
    list(distance = np_nd_herb_distance(alt, distances, pairs),
         membership_change = mean(vapply(seq_along(sets), function(j) !setequal(sets[[j]], alt[[j]]), logical(1))))
  })
  mat <- do.call(rbind, lapply(draws, `[[`, 'distance'))
  rows <- lapply(seq_len(ncol(pairs)), function(i) {
    a <- original_sets[[names(sets)[pairs[1, i]]]]; b <- original_sets[[names(sets)[pairs[2, i]]]]
    common <- intersect(a, b)
    data.frame(herb_1 = names(sets)[pairs[1, i]], herb_2 = names(sets)[pairs[2, i]],
      targets_1 = length(a), targets_2 = length(b),
      distance_targets_1 = length(sets[[pairs[1, i]]]), distance_targets_2 = length(sets[[pairs[2, i]]]),
      common_n = length(common),
      only_1_n = length(setdiff(a, b)), only_2_n = length(setdiff(b, a)),
      common_genes = paste(common, collapse = ';'), only_1_genes = paste(setdiff(a, b), collapse = ';'),
      only_2_genes = paste(setdiff(b, a), collapse = ';'),
      jaccard = if (length(union(a, b))) length(common) / length(union(a, b)) else NA_real_,
      symmetric_nearest_distance = observed[i], as.data.frame(np_nd_null(observed[i], mat[, i], 'lower')))
  })
  tab <- do.call(rbind, rows)
  tab$bh_p <- stats::p.adjust(tab$empirical_p, 'BH')
  tab$mean_membership_change <- mean(vapply(draws, `[[`, numeric(1), 'membership_change'))
  tab$null_model <- 'herb_target_incidence_swaps_fixed_herb_sizes_and_target_herb_frequencies_within_input_union'
  tab$interpretation <- '仅为当前输入药材集内的关系探索；非随机全库药材对照，不证明协同或疗效'
  h <- igraph::induced_subgraph(g, pool)
  membership <- if (igraph::ecount(h)) .np_with_seed(seed,
    igraph::membership(igraph::cluster_leiden(h, objective_function = 'modularity', weights = NA,
                                           resolution = 1, n_iterations = 10))) else
    setNames(seq_len(igraph::vcount(h)), igraph::V(h)$name)
  modules <- split(names(membership), membership)
  modules <- modules[order(vapply(modules, function(x) sort(x, method = 'radix')[1], character(1)), method = 'radix')]
  coverage <- do.call(rbind, lapply(seq_along(modules), function(i) do.call(rbind, lapply(names(sets), function(herb) {
    hit <- intersect(sets[[herb]], modules[[i]])
    data.frame(module = paste0('M', i), herb = herb, module_size = length(modules[[i]]),
               hit_n = length(hit), fraction_of_module = length(hit) / length(modules[[i]]), genes = paste(hit, collapse = ';'),
               scope = 'Leiden_modularity_resolution1_on_input_target_union_induced_graph_descriptive_not_enrichment')
  }))))
  list(table = tab, draws = mat, coverage = coverage)
}

np_nd_background <- function(cfg) {
  user <- np_input(cfg, 'string_interactions.csv')
  if (file.exists(user)) {
    edges <- np_ppi_user_edges(cfg)
    source <- 'user_uploaded_network_as_given_scope_not_assumed_genome_wide'; path <- user
  } else {
    if (!isTRUE(np_cfg_get(cfg, 'use_builtin_string9606', TRUE))) stop('网络诊断缺少允许使用的背景网络')
    physical <- isTRUE(np_cfg_get(cfg, 'string9606_use_physical', FALSE))
    path <- np_string9606_edges_path(cfg, physical)
    if (!file.exists(path)) stop('网络诊断缺少选定的离线STRING背景')
    edges <- np_ppi_builtin_string9606_edges(cfg)
    if (any(!is.finite(edges$combined_score))) stop('背景网络包含缺失置信度，无法确认阈值。')
    source <- if (physical) 'builtin_STRING_v12_physical' else 'builtin_STRING_v12_combined'
  }
  g <- np_nd_graph(edges)
  if (!igraph::vcount(g) || !igraph::ecount(g)) stop('背景网络无有效边')
  components <- igraph::components(g)
  groups <- split(igraph::V(g)$name, components$membership)
  first <- vapply(groups, function(x) sort(x, method = 'radix')[1], character(1))
  largest <- groups[[order(-lengths(groups), first, method = 'radix')[1]]]
  list(graph = g, lcc = igraph::induced_subgraph(g, largest), source = source, path = path,
       md5 = unname(tools::md5sum(path)))
}

np_nd_read_qc <- function(qc_dir) {
  path <- file.path(qc_dir, 'network_diagnostics_qc.csv')
  if (!file.exists(path)) return(NULL)
  tryCatch(np_read_csv(path), error = function(e) NULL)
}

np_nd_freeze_items <- function(cfg, p) {
  enabled <- isTRUE(np_cfg_get(cfg, 'enable_network_diagnostics', FALSE))
  qc <- if (enabled) np_nd_read_qc(p$qc) else NULL
  success <- !is.null(qc) && nrow(qc) == 1L && identical(qc$status, 'completed')
  tables <- c('network_b6_same_degree_reference.csv', 'network_b6_rewire.csv', 'network_b6_sensitivity.csv',
              'network_b6_seed_sensitivity.csv',
              'network_b7_target_coverage.csv', 'network_b7_overlap.csv', 'network_degree_bins.csv',
              'network_b7_proximity.csv', 'network_b7_null_distances.csv', 'network_b8_target_coverage.csv',
              'network_b8_herb_pairs.csv', 'network_b8_module_coverage.csv', 'network_b8_null_distances.csv')
  sources <- c(file.path(if (success) p$tables else file.path(p$qc, '_network_not_completed'), tables),
               file.path(if (enabled) p$qc else file.path(p$qc, '_network_not_enabled'), 'network_diagnostics_qc.csv'))
  if (!enabled) {
    previous <- file.path(cfg$output_dir, 'manuscript_freeze', 'v1', basename(sources))
    sources <- sources[file.exists(previous)]
  }
  if (!length(sources)) return(data.frame())
  data.frame(source_file = sources, data_layer = 'network_diagnostics', manuscript_use = 'B6/B7/B8网络探索与复现审计',
    why_this_file_is_used = '与原排名分离的零模型诊断、集合检验、距离和覆盖；不证明因果、疗效或协同',
    old_file_to_avoid = '', notes = '仅成功时冻结诊断表；部分/失败结果只冻结QC，检查点不进投稿包')
}

np_nd_methods <- function(qc) {
  fact <- function(item, value, status = 'confirmed') list(section = 'network_diagnostics', item = item,
    value = as.character(value), status = status, source_file = 'network_diagnostics_qc.csv')
  if (is.null(qc) || nrow(qc) != 1L || !identical(qc$status, 'completed')) return(list(
    zh = c('网络诊断已请求但未成功完成，本次不据部分输出作统计结论【本次未记录】。', ''),
    en = c('Network diagnostics were requested but not completed successfully; partial outputs were not treated as statistical results [not recorded in this run].', ''),
    facts = list(fact('completion', 'not completed', 'not_recorded'))))
  zh_threshold <- if (identical(qc$threshold_sensitivity, 'not_applicable_to_uploaded_network'))
    '；本次上传PPI表，未对其应用STRING阈值敏感性' else '；本次内置STRING阈值情景仅替换PPI分项，不重跑富集'
  en_threshold <- if (identical(qc$threshold_sensitivity, 'not_applicable_to_uploaded_network'))
    ' Uploaded PPI was used in this run, so STRING-threshold sensitivity was not applied.' else
    ' Built-in threshold scenarios in this run replaced the PPI axis only, without rerunning enrichment.'
  list(zh = c(sprintf(paste0('附加网络诊断使用%s，背景节点%s个，距离分析限制在最大连通分量的%s个节点（边%s条）；逐靶点覆盖表披露所有排除。',
    'B6保持原排名，报告同度其他节点条件参考、每次从原图出发进行20倍边数交换尝试的简单图保度重连，以及每个活跃权重±20%%和内置STRING 400/700/900的PPI单因素敏感性；其余富集/证据固定。',
    'B7使用药物到最近疾病靶点的无权最短路径均值（重叠记0），两集合独立按连续度分层无放回抽样，每层至少%s节点（小图或末层合并例外）；另以背景网络全部节点为条件背景做超几何上尾集合重叠检验，二者零假设不同。',
    'B8保留完整输入的共同/独有靶点，距离只用连通分量内子集，采用双向最近距离均值；在输入药材-靶点二部关系上做固定两边边际的Curveball式交换（每次从原矩阵开始10倍药材数的交易尝试），不等同于从全药材库抽样。',
    '各随机对照%s次，种子%s；z=(观察值−随机均值)/样本标准差，零方差不报z，经验P=(1+至少同样极端次数)/(B+1)。B6逐靶点及B8逐药对分别BH校正；权重敏感性不报P。',
    '有限交换次数不保证充分混合，负z不证明疗效或协同。模块覆盖仅在输入靶点并集诱导图上用Leiden modularity（resolution=1、10轮）描述，不作模块富集。',
    '方法依据：Guney等2016，doi:10.1038/ncomms10331；Strona等2014，doi:10.1038/ncomms5114；Leiden依据Traag等2019，doi:10.1038/s41598-019-41695-z。'),
    qc$network_source, qc$background_nodes, qc$lcc_nodes, qc$lcc_edges, qc$bin_min, qc$replicates, qc$seed), zh_threshold, ''),
    en = c(sprintf(paste0('Additional diagnostics used %s (%s background vertices); distance analyses were restricted to the largest connected component (%s vertices, %s edges), with all exclusions disclosed per target. ',
    'B6 left the original ranking unchanged and reported conditional same-degree peer references, independent degree-preserving simple-graph rewiring with 20 times the edge count in swap trials, and one-at-a-time active-weight perturbations of ±20%% plus built-in STRING thresholds 400/700/900 for the PPI axis only; other evidence was frozen. ',
    'B7 used the mean unweighted distance from each drug target to its nearest disease target, counting overlaps as zero. Both sets were independently sampled without replacement within contiguous degree bins of at least %s vertices (small-network/final-bin exceptions disclosed). A separate upper-tail hypergeometric overlap test was conditional on all background vertices and tested a different null. ',
    'B8 retained full-input shared/unique target sets while distances used component-covered subsets and averaged both directed nearest-set distances. Curveball-style trades on the input herb-target incidence matrix preserved both margins, starting independently from the original with 10 times the herb count in trade attempts; this was not sampling herbs from a complete herb library. ',
    'There were %s replicates and seed %s. z was (observed minus null mean)/sample standard deviation; zero-variance nulls had no z. Empirical P was (1+at-least-as-extreme)/(B+1); B6 targets and B8 pairs were BH-adjusted separately. Weight sensitivity was descriptive, without P values. ',
    'Finite swaps do not guarantee mixing; negative z does not establish efficacy or synergy. Descriptive module coverage used Leiden modularity at resolution 1 for 10 iterations on the input-target-union induced graph, not module enrichment. ',
    'References: Guney et al. 2016, doi:10.1038/ncomms10331; Strona et al. 2014, doi:10.1038/ncomms5114; Traag et al. 2019, doi:10.1038/s41598-019-41695-z.'),
    qc$network_source, qc$background_nodes, qc$lcc_nodes, qc$lcc_edges, qc$bin_min, qc$replicates, qc$seed), en_threshold, ''),
    facts = list(fact('completion', qc$status), fact('network_source', qc$network_source),
      fact('replicates', qc$replicates), fact('seed', qc$seed), fact('degree_bin_min', qc$bin_min),
      fact('threshold_scope', qc$threshold_sensitivity)))
}

np_nd_run <- function(cfg) {
  if (!isTRUE(np_cfg_get(cfg, 'enable_network_diagnostics', FALSE))) return(invisible(NULL))
  p <- np_paths(cfg)
  qc_path <- file.path(p$qc, 'network_diagnostics_qc.csv')
  np_write_csv(data.frame(status = 'running', message = '网络诊断尚未完成，旧的或部分结果不能视为成功'), qc_path)
  tryCatch({
  if (!requireNamespace('igraph', quietly = TRUE) || !requireNamespace('digest', quietly = TRUE))
    stop('网络诊断需要既有igraph和digest包，未降低方法质量')
  n <- .np_nd_int(np_cfg_get(cfg, 'network_diagnostics_replicates', 1000L), 19L, 10000L, '随机化次数')
  seed <- .np_nd_int(np_cfg_get(cfg, 'network_diagnostics_seed', 20261116L), 1, 2000000000, '随机种子')
  minimum <- .np_nd_int(np_cfg_get(cfg, 'network_diagnostics_bin_min', 100L), 1, 1000000, '度分层下限')
  p <- np_paths(cfg)
  checkpoint <- np_dir(file.path(cfg$output_dir, 'network_diagnostics_checkpoints'))
  score_path <- file.path(p$tables, 'phase8_integrated_core_target_scores.csv')
  local_path <- file.path(p$tables, 'phase5_ppi_edge_table.csv')
  node_path <- file.path(p$tables, 'phase5_ppi_node_table.csv')
  drug_path <- file.path(p$cleaned, 'phase1_compound_drug_targets_cleaned.csv')
  disease_path <- file.path(p$cleaned, 'phase2_unique_disease_targets.csv')
  scheme <- as.character(np_cfg_get(cfg, 'score_scheme', 'chen_ali_v2'))
  weight_path <- file.path(p$qc, if (scheme == 'default_v1') 'core_target_scoring_component_weights.csv' else 'core_target_scoring_component_weights_v2.csv')
  paths <- c(score_path, local_path, node_path, drug_path, disease_path, weight_path,
             file.path(cfg$root_dir, 'code', 'functions', 'utils_network_diagnostics.R'),
             file.path(cfg$root_dir, 'code', 'functions', 'utils_ppi_plot.R'))
  if (!all(file.exists(paths))) stop('网络诊断缺少本次上游文件')
  hashes <- tools::md5sum(paths)
  score <- np_read_csv(score_path); nodes <- np_read_csv(node_path)
  drug <- np_read_csv(drug_path); disease <- np_read_csv(disease_path)
  weights <- np_read_csv(weight_path)
  background <- np_nd_background(cfg)
  g <- background$lcc
  signature <- digest::digest(list(version = 'B6B7B8_v3', upstream = hashes, background = background$md5,
    network = background$source, resolved_background = igraph::as_edgelist(background$graph, names = TRUE),
    threshold = cfg$string9606_min_score, n = n, seed = seed, minimum = minimum,
    igraph = as.character(utils::packageVersion('igraph'))), algo = 'sha256')
  complete_path <- file.path(checkpoint, 'complete.rds')
  if (file.exists(complete_path)) {
    saved <- readRDS(complete_path)
    if (!identical(saved$signature, signature)) stop('网络诊断完整结果与当前输入/参数不匹配，未覆盖')
    if (is.null(saved$output_md5) || !length(saved$output_md5) ||
        anyNA(tools::md5sum(names(saved$output_md5))) ||
        any(unname(tools::md5sum(names(saved$output_md5))) != unname(saved$output_md5)))
      stop('网络诊断结果文件缺失或被修改；未凭旧完成标记判为成功')
    np_write_csv(saved$qc, qc_path)
    return(invisible(saved))
  }
  local <- np_nd_graph(np_read_csv(local_path), nodes$gene_symbol)
  centrality <- np_nd_centrality(local)
  original <- nodes$integrated_ppi_centrality_score[match(centrality$gene_symbol, nodes$gene_symbol)]
  if (any(!is.finite(original)) || any(abs(original - centrality$score) > 1e-8))
    stop('诊断核心未复现原PPI中心性，未给出误导性统计')
  np_write_csv(np_nd_degree_reference(local, centrality), file.path(p$tables, 'network_b6_same_degree_reference.csv'))
  rewired <- np_nd_rewire(local, file.path(checkpoint, 'b6_rewire.rds'), signature, n, seed)
  np_write_csv(rewired$table, file.path(p$tables, 'network_b6_rewire.csv'))
  secondary_seed <- seed + 60000L
  alternative <- np_nd_rewire(local, file.path(checkpoint, 'b6_rewire_other_seed.rds'), signature, n, secondary_seed)
  panel <- data.frame(gene_symbol = rewired$table$gene_symbol, seed_primary = seed, seed_secondary = secondary_seed,
    p_primary = rewired$table$empirical_p, p_secondary = alternative$table$empirical_p,
    mc_se_primary = rewired$table$monte_carlo_se, mc_se_secondary = alternative$table$monte_carlo_se,
    graph_states_primary = rewired$table$distinct_rewired_graphs, graph_states_secondary = alternative$table$distinct_rewired_graphs,
    interpretation = 'two_seed_calibration_not_effective_independent_draw_count')
  np_write_csv(panel, file.path(p$tables, 'network_b6_seed_sensitivity.csv'))
  threshold_centralities <- list()
  threshold_status <- 'not_applicable_to_uploaded_network'
  if (!file.exists(np_input(cfg, 'string_interactions.csv'))) {
    for (threshold in sort(unique(c(400, 700, 900, cfg$string9606_min_score)))) {
      alt <- cfg; alt$string9606_min_score <- threshold
      ee <- np_ppi_builtin_string9606_edges(alt, nodes$gene_symbol)
      threshold_centralities[[as.character(threshold)]] <- np_nd_centrality(np_nd_graph(ee, nodes$gene_symbol))
    }
    threshold_status <- 'PPI_only_other_evidence_frozen_no_enrichment_rerun'
  }
  sensitivity <- np_nd_sensitivity(score, weights, scheme, threshold_centralities)
  np_write_csv(sensitivity, file.path(p$tables, 'network_b6_sensitivity.csv'))
  universe <- igraph::V(background$graph)$name; lcc <- igraph::V(g)$name
  drug_genes <- .np_nd_genes(drug$gene_symbol); disease_genes <- .np_nd_genes(disease$gene_symbol)
  coverage <- do.call(rbind, lapply(list(drug = drug_genes, disease = disease_genes), function(x) {
    data.frame(gene_symbol = x, in_background = x %in% universe, in_analysis_lcc = x %in% lcc)
  }))
  coverage$set <- rep(c('drug', 'disease'), c(length(drug_genes), length(disease_genes)))
  np_write_csv(coverage, file.path(p$tables, 'network_b7_target_coverage.csv'))
  np_write_csv(np_nd_overlap(drug_genes, disease_genes, universe), file.path(p$tables, 'network_b7_overlap.csv'))
  bins <- np_nd_bins(g, minimum)
  np_write_csv(bins$table, file.path(p$tables, 'network_degree_bins.csv'))
  a <- intersect(drug_genes, lcc); b <- intersect(disease_genes, lcc)
  if (length(a) && length(b)) {
    proximity <- np_nd_proximity(g, a, b, bins, file.path(checkpoint, 'b7_proximity.rds'), signature, n, seed + 20000L)
    np_write_csv(proximity$table, file.path(p$tables, 'network_b7_proximity.csv'))
    np_write_csv(proximity$draws, file.path(p$tables, 'network_b7_null_distances.csv'))
  } else np_write_csv(data.frame(status = 'no_drug_or_disease_targets_in_lcc', distance = NA_real_),
                      file.path(p$tables, 'network_b7_proximity.csv'))
  keep <- !is.na(drug$herb) & nzchar(trimws(drug$herb))
  herb_sets <- lapply(split(drug$gene_symbol[keep], drug$herb[keep]), .np_nd_genes)
  herb_coverage <- do.call(rbind, lapply(names(herb_sets), function(herb) data.frame(
    herb = herb, gene_symbol = herb_sets[[herb]], in_background = herb_sets[[herb]] %in% universe,
    in_analysis_lcc = herb_sets[[herb]] %in% lcc)))
  np_write_csv(herb_coverage, file.path(p$tables, 'network_b8_target_coverage.csv'))
  herbs <- np_nd_herbs(g, herb_sets, file.path(checkpoint, 'b8_membership_swaps.rds'), signature, n, seed + 40000L)
  np_write_csv(herbs$table, file.path(p$tables, 'network_b8_herb_pairs.csv'))
  np_write_csv(herbs$coverage, file.path(p$tables, 'network_b8_module_coverage.csv'))
  if (is.matrix(herbs$draws)) {
    null_pairs <- do.call(rbind, lapply(seq_len(nrow(herbs$table)), function(i)
      data.frame(herb_1 = herbs$table$herb_1[i], herb_2 = herbs$table$herb_2[i],
                 replicate = seq_len(nrow(herbs$draws)), distance = herbs$draws[, i])))
  } else null_pairs <- data.frame(herb_1 = character(), herb_2 = character(), replicate = integer(), distance = numeric())
  np_write_csv(null_pairs, file.path(p$tables, 'network_b8_null_distances.csv'))
  if (any(unname(tools::md5sum(paths)) != unname(hashes))) stop('网络诊断期间上游文件发生变化')
  qc <- data.frame(status = 'completed', algorithm = 'B6B7B8_v3', signature = signature,
    network_source = background$source, background_file = background$path, background_md5 = background$md5,
    background_nodes = length(universe), lcc_nodes = length(lcc), lcc_edges = igraph::ecount(g),
    drug_input_n = length(drug_genes), drug_lcc_n = length(a), disease_input_n = length(disease_genes), disease_lcc_n = length(b),
    replicates = n, seed = seed, bin_min = minimum, null_sd_denominator = 'B_minus_1',
    inference_level = if (n < 1000L) 'exploratory_preview' else 'exploratory_full',
    minimum_empirical_p = 1 / (n + 1),
    empirical_p_rule = '(1+as_or_more_extreme)/(B+1)', threshold_sensitivity = threshold_status,
    igraph_version = as.character(utils::packageVersion('igraph')),
    limitation = '只分析最大连通分量并逐靶点披露排除；度分层近似匹配；有限交换次数不保证充分混合；所有结果仅网络探索，不证明因果/疗效/协同')
  np_write_csv(qc, qc_path)
  output_paths <- file.path(p$tables, c('network_b6_same_degree_reference.csv', 'network_b6_rewire.csv',
    'network_b6_sensitivity.csv', 'network_b6_seed_sensitivity.csv', 'network_b7_target_coverage.csv', 'network_b7_overlap.csv',
    'network_degree_bins.csv', 'network_b7_proximity.csv', 'network_b8_target_coverage.csv',
    'network_b8_herb_pairs.csv', 'network_b8_module_coverage.csv', 'network_b8_null_distances.csv'))
  if (length(a) && length(b)) output_paths <- c(output_paths, file.path(p$tables, 'network_b7_null_distances.csv'))
  saved <- list(signature = signature, qc = qc, output_md5 = tools::md5sum(output_paths))
  if (anyNA(saved$output_md5)) stop('网络诊断结果文件未全部写出')
  .np_batch_write_atomic(complete_path, function(f) saveRDS(saved, f))
  invisible(saved)
  }, error = function(e) {
    np_write_csv(data.frame(status = 'error', message = conditionMessage(e)), qc_path)
    stop(e)
  })
}
