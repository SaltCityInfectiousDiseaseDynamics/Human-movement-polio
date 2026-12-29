####
####
#### POLIO ANALYSIS
#### CALCULATE GN STATISTICS ON MOVEMENT DATA
####
####

# Author: Dustin T. Hill
# Written and revised with Claude AI
# Updated December 15, 2026
#
# CHANGE LOG
#   December 15, 2026  Added gnn_fill_node_statistics() (function 2b) and the step that calls it
#                      in both analysis functions. It fills NA values in eccentricity, closeness,
#                      local_efficiency, neighborhood_connectivity and
#                      neighborhood_connectivity_unweighted (rules under "Missing values" below
#                      and in the DECISIONS above the function). No other statistic changed.

# This is the ONE file that holds all of the social network statistics functions.
# The main analysis scripts load it with source() and call the two analysis functions;
# there is no second copy of the core anywhere, so the time-variant and time-invariant
# analyses always use identical statistics. Edit the functions here only.
#
# Functions in this file:
# 1 # gnn_compute_node_statistics()           The core function that computes the same
#                                              statistics for time variant and time invariant data
# 2 # gnn_fill_outbreak_distances()           Fills NA distance / rank columns with the largest
#                                              finite value across all weeks
# 2b # gnn_fill_node_statistics()             Fills NA node-level structural measures (eccentricity =
#                                              largest finite value across all weeks; closeness, local
#                                              efficiency, neighbourhood connectivity x2 = 0)
# 3 # gnn_community_statistics()              Community flow measures for EVERY community method
#                                              (one graph / one week): long table
# 4 # gnn_community_stability()               Week-to-week partition stability (NMI, adjusted Rand)
#                                              on the combined table of all weeks
# 5 # gnn_movement_statistics_function_variant()   Time variant (weekly) analysis: one graph per week
# 6 # gnn_network_statistics_function_invariant()  Time invariant analysis: one graph built from movement
#                                              data already summarized over the whole study period
#
# COMMUNITY MEASURES (functions 3 and 4; output is a LONG table: one row per node per
# community_method, with the community_method column naming the algorithm. Each node
# receives the value of its own community, so it can be merged into node-level models by
# name + week + community_method.)
#   within_comm_flow            visitors with home and destination both in the community
#   comm_inflow_from_positives  visitors arriving from OTHER communities that contain a positive node
#   comm_outflow_to_positives   visitors leaving for OTHER communities that contain a positive node
#   comm_conductance            boundary flow / smaller of (community volume, rest of graph volume)
#   comm_stability_nmi / comm_stability_adj_rand   this week's partition vs. the previous week's
#   Positive node = any_positive set (time invariant: the outbreak centers). Self-loops excluded.
#   Flows are the SAME week (no lag); stability compares the current week with the previous one.
#   No positives = 0; positives unknown = NA. Details are in the comments above each function.
#
# CONVENTIONS (apply to both analyses because they share the one core function)
#
#   Graph      Directed. An edge goes home -> destination (origin -> point of interest).
#
#   Strength   weight = visitors. More visitors = stronger connection.
#              Used wherever an algorithm reads weights as STRENGTH:
#              degree_weighted (= strength; degree_unweighted is the directed edge count),
#              neighborhood_connectivity (mean neighbour strength; the
#              edge-count version is neighborhood_connectivity_unweighted),
#              eigenvector, PageRank, walktrap, infomap, label propagation,
#              Louvain, leading eigenvector, fast greedy, Leiden, spinglass,
#              outbreak influence, highly connected neighbours.
#
#   Distance   distance = 1 / visitors. Strong connection = short path.
#              Used wherever an algorithm reads weights as COST / LENGTH:
#              betweenness, closeness, eccentricity, local efficiency,
#              edge betweenness, all shortest-path / distance outbreak measures, bridging.
#
#   Direction  Basic statistics        : degree_weighted, degree_unweighted, closeness, eccentricity, local
#                                        efficiency, coreness, neighbourhood
#                                        connectivity use mode = "all" (in + out).
#              Directed on purpose     : eigenvector, PageRank, betweenness,
#                                        infomap, edge betweenness.
#              Hops within N           : mode = "all", unweighted count, plus a
#                                        _weighted version (same centers, each
#                                        counted as 1 / shortest path cost).
#              Outbreak distances      : mode = "out" (center -> node, following
#                                        home -> destination flow): distances,
#                                        bridging, BFS, DFS. Nearest / average
#                                        distances INCLUDE the node's own distance
#                                        (0) to itself, so an outbreak / positive
#                                        node gets the lowest distance score.
#              Inherently undirected   : walktrap (run on ig_und / w_und),
#                                        label propagation, Louvain, leading
#                                        eigenvector, fast greedy, Leiden,
#                                        spinglass. These run on the
#                                        undirected graph with visitors summed
#                                        over both directions.
#
#   Self-loops Removed everywhere (home county = destination county rows would
#              otherwise dominate every strength). The ONE exception is
#              community_louvain_self_strength, which is the same Louvain run as
#              community_louvain (same seed, same weights) but with loops kept.
#
#   Data prep  NA / zero visitors are dropped before 1/visitors is computed and
#              before the "both an origin and a destination" filter. Duplicate
#              home -> destination rows are summed. Nodes and edges are put in a
#              canonical (sorted) order and the seed is reset before every
#              stochastic measure, so results are reproducible.
#
#   Errors     Every measure is wrapped in tryCatch; a failure gives NA for that
#              column and a message, never a stopped run.
#
#   Missing    Outbreak columns when a week has no outbreak center / positive node:
#   values       counts, influence sums, bridging, highly_connected_neighbor_positive = 0
#                distances, BFS/DFS ranks and dists = NA, then filled by
#                gnn_fill_outbreak_distances() with the largest finite value of that
#                column across ALL weeks (applied to the combined table, so every
#                week gets the same constant). closest_outbreak_node stays NA.
#                any_outbreak_center_in_graph / any_positive_in_graph (0/1) mark weeks
#                with no source.
#
#   Missing    Node-level structural measures (added December 15, 2026). The core function leaves
#   values       NA when a measure is undefined for a node (isolated node, fewer than 2 neighbours,
#   (node-level) no finite path to another node) or when the whole measure fails. After the weekly
#                results are combined, gnn_fill_node_statistics() replaces these NAs:
#                eccentricity                          -> largest finite value across ALL weeks
#                closeness                             -> 0
#                local_efficiency                      -> 0
#                neighborhood_connectivity             -> 0
#                neighborhood_connectivity_unweighted  -> 0
#                A week in which a column is NA for EVERY node is treated as a FAILED step and is
#                left NA (never filled with 0), in line with "a step that FAILS sets NA, never 0".
#                The weekly .rds files keep the raw NAs.
#
#   Slow community methods (edge betweenness, spinglass) only run when
#   the graph has <= *_max_nodes nodes (0 = never, Inf = always). Spinglass also
#   needs a connected graph.
#   The optimal (exact modularity) community method was removed: it is not needed
#   and is only feasible for very small graphs.

# ----------------------------------
# Packages
# ----------------------------------
# igraph (called as igraph::fn) - no sf / tidygraph / ggraph needed

# ----------------------------------
# Shared core: all graph statistics are calculated here
# ----------------------------------
# >>> BEGIN SHARED CORE (called by both the time-variant and the time-invariant function) >>>
gnn_compute_node_statistics <- function(
    edges,                                # data.frame: from, to, weight  (home -> destination, weight = visitors)
    node_ids,                             # character vector of ALL node ids (unique)
    compute_outbreak            = FALSE,  # TRUE adds the outbreak-dependent columns
    outbreak_ids                = character(0),
    positive_ids                = character(0),
    highly_connected_percentile = 0.90,
    community_seed              = 42,
    spinglass_max_nodes         = 500,    # 0 = never run, Inf = always run
    edge_betweenness_max_nodes  = 500,    # 0 = never run, Inf = always run
    prog                        = function(msg) invisible(NULL)
){
  
  node_ids     <- as.character(node_ids)
  outbreak_ids <- as.character(outbreak_ids)
  positive_ids <- as.character(positive_ids)
  n            <- length(node_ids)
  if(n == 0) stop("No nodes were supplied.")
  if(anyDuplicated(node_ids) > 0) stop("node_ids must be unique.")
  
  # ── helpers ──────────────────────────────────────────────────────────────────
  # Every measure is computed inside tryCatch: if one fails, that column is NA
  # and the rest of the function carries on. The seed is reset immediately
  # before every measure so results do not depend on what ran before it.
  seed_now <- function(){
    set.seed(community_seed, kind = "Mersenne-Twister",
             normal.kind = "Inversion", sample.kind = "Rejection")
  }
  
  safe_num <- function(expr, label){
    tryCatch({
      seed_now()
      v <- as.numeric(expr)
      if(length(v) != n) stop("result has length ", length(v), " but there are ", n, " nodes")
      v
    }, error = function(e){
      prog(paste0(label, " failed (column set to NA): ", conditionMessage(e)))
      rep(NA_real_, n)
    })
  }
  
  safe_memb <- function(expr, label){
    tryCatch({
      seed_now()
      v <- as.integer(igraph::membership(expr))
      if(length(v) != n) stop("result has length ", length(v), " but there are ", n, " nodes")
      v
    }, error = function(e){
      prog(paste0(label, " failed (column set to NA): ", conditionMessage(e)))
      rep(NA_integer_, n)
    })
  }
  
  skip_memb <- function(label, why){
    prog(paste0(label, " skipped (column set to NA): ", why))
    rep(NA_integer_, n)
  }
  
  # ── 1. edges: validate, aggregate duplicates, split loops ───────────────────
  # Direction is home -> destination. weight = visitors = connection STRENGTH.
  edges <- data.frame(
    from   = as.character(edges$from),
    to     = as.character(edges$to),
    weight = as.numeric(edges$weight),
    stringsAsFactors = FALSE
  )
  
  # NA / zero / negative weights must go before 1/visitors is computed
  keep <- !is.na(edges$weight) & is.finite(edges$weight) & edges$weight > 0
  if(any(!keep)) prog(paste("Dropping", sum(!keep), "edge(s) with NA, zero, negative or infinite weight."))
  edges <- edges[keep, , drop = FALSE]
  
  from_i <- match(edges$from, node_ids)
  to_i   <- match(edges$to,   node_ids)
  keep   <- !is.na(from_i) & !is.na(to_i)
  if(any(!keep)) prog(paste("Dropping", sum(!keep), "edge(s) whose end points are not in node_ids."))
  from_i <- from_i[keep]
  to_i   <- to_i[keep]
  w_raw  <- edges$weight[keep]
  if(length(w_raw) == 0) stop("No valid edges remain.")
  
  # one row per directed home -> destination pair (duplicates are summed)
  key     <- paste(from_i, to_i, sep = "_")
  w_sum   <- rowsum(w_raw, key, reorder = FALSE)[, 1]
  first   <- !duplicated(key)
  dir_all <- data.frame(from = from_i[first], to = to_i[first], weight = as.numeric(w_sum))
  dir_all <- dir_all[order(dir_all$from, dir_all$to), , drop = FALSE]   # canonical order => reproducible
  
  # visitors that stay within a node (home = destination, the self-loop rows).
  # Loops are removed from the graphs below, but this value is used as the node's own
  # contribution to the weighted outbreak hop counts. 0 for nodes with no self-loop row.
  self_visitors <- numeric(n)
  loop_rows     <- dir_all[dir_all$from == dir_all$to, , drop = FALSE]
  if(nrow(loop_rows) > 0) self_visitors[loop_rows$from] <- loop_rows$weight
  
  n_loops    <- sum(dir_all$from == dir_all$to)
  dir_noloop <- dir_all[dir_all$from != dir_all$to, , drop = FALSE]
  if(nrow(dir_noloop) == 0) stop("No non-loop edges remain.")
  
  # ── 2. graphs ───────────────────────────────────────────────────────────────
  # ig_dir : DIRECTED, self-loops removed. Edge attributes
  #            weight   = visitors     (strength: bigger = stronger)
  #            distance = 1 / visitors (cost:     bigger = weaker)
  # ig_und : UNDIRECTED, self-loops removed. Reciprocal edges collapsed, visitors summed.
  # ig_und_loops : same as ig_und but self-loops KEPT (only for community_louvain_self_strength).
  make_directed <- function(df){
    igraph::graph_from_data_frame(
      d = data.frame(from = node_ids[df$from], to = node_ids[df$to],
                     weight = df$weight, distance = 1 / df$weight,
                     stringsAsFactors = FALSE),
      directed = TRUE,
      vertices = data.frame(name = node_ids, stringsAsFactors = FALSE)
    )
  }
  
  make_undirected <- function(df, keep_loops){
    if(!keep_loops) df <- df[df$from != df$to, , drop = FALSE]
    lo    <- pmin(df$from, df$to)
    hi    <- pmax(df$from, df$to)
    ukey  <- paste(lo, hi, sep = "_")
    uw    <- rowsum(df$weight, ukey, reorder = FALSE)[, 1]
    ufst  <- !duplicated(ukey)
    igraph::graph_from_data_frame(
      d = data.frame(from = node_ids[lo[ufst]], to = node_ids[hi[ufst]],
                     weight = as.numeric(uw), stringsAsFactors = FALSE),
      directed = FALSE,
      vertices = data.frame(name = node_ids, stringsAsFactors = FALSE)
    )
  }
  
  ig_dir       <- make_directed(dir_noloop)
  ig_und       <- make_undirected(dir_all, keep_loops = FALSE)
  ig_und_loops <- make_undirected(dir_all, keep_loops = TRUE)
  
  w_dir        <- igraph::E(ig_dir)$weight
  d_dir        <- igraph::E(ig_dir)$distance
  w_und        <- igraph::E(ig_und)$weight
  w_und_loops  <- igraph::E(ig_und_loops)$weight
  
  n_isolated <- sum(igraph::degree(ig_dir, mode = "all") == 0)
  prog(paste0("Graph: ", n, " nodes (", n_isolated, " without any non-loop edge), ",
              nrow(dir_noloop), " directed edges; ", n_loops, " self-loop(s) removed."))
  
  # unique-neighbour table built from the simple undirected graph:
  # each neighbour appears ONCE per node, weight = visitors in + out summed
  und_el  <- igraph::as_data_frame(ig_und, what = "edges")
  nb_a    <- match(und_el$from, node_ids)
  nb_b    <- match(und_el$to,   node_ids)
  nb_node <- c(nb_a, nb_b)
  nb_nbr  <- c(nb_b, nb_a)
  nb_w    <- c(und_el$weight, und_el$weight)
  nb_idx  <- split(seq_along(nb_node), factor(nb_node, levels = seq_len(n)))
  
  # ── 3. centrality measures ──────────────────────────────────────────────────
  prog("Computing centrality measures...")
  
  # strength-based (weight = visitors)
  # degree_weighted = STRENGTH: total visitors in + out (self-loops removed).
  # (This column was called `degree` in earlier versions.)
  degree_weighted   <- safe_num(igraph::strength(ig_dir, mode = "all", loops = FALSE, weights = w_dir), "degree_weighted")
  # degree_unweighted = number of DIRECTED edges touching the node (in + out, self-loops removed),
  # so a reciprocal pair (A -> B and B -> A) counts twice. Ignores visitor volume.
  degree_unweighted <- safe_num(igraph::degree(ig_dir, mode = "all", loops = FALSE), "degree_unweighted")
  eigenvector <- safe_num(igraph::eigen_centrality(ig_dir, directed = TRUE, weights = w_dir)$vector, "eigenvector")
  page_rank   <- safe_num(igraph::page_rank(ig_dir, directed = TRUE, weights = w_dir)$vector, "page_rank")
  
  # path-based (distance = 1 / visitors)
  betweenness <- safe_num(igraph::betweenness(ig_dir, directed = TRUE, weights = d_dir), "betweenness")
  closeness   <- safe_num(igraph::closeness(ig_dir, mode = "all", weights = d_dir), "closeness")
  
  # ── 4. community metrics ────────────────────────────────────────────────────
  prog("Computing community metrics...")
  
  # walktrap: undirected, self-loops removed, strength weights (visitors summed over both
  # directions). Walktrap ignores direction, so it is run on the explicit undirected graph
  # (ig_und / w_und), the same as the other undirected methods below, rather than relying
  # on igraph to collapse a directed graph internally.
  comm_walktrap <- lapply(1:6, function(s){
    safe_memb(igraph::cluster_walktrap(ig_und, weights = w_und, steps = s),
              paste0("walktrap_", s))
  })
  
  comm_infomap <- safe_memb(
    igraph::cluster_infomap(ig_dir, e.weights = w_dir, nb.trials = 10),
    "infomap")
  
  # directed graph, path-cost weights (edge betweenness reads weights as distances)
  comm_edge_betweenness <- if(n <= edge_betweenness_max_nodes){
    safe_memb(igraph::cluster_edge_betweenness(ig_dir, weights = d_dir, directed = TRUE),
              "edge_betweenness")
  } else {
    skip_memb("edge_betweenness", paste0(n, " nodes exceeds edge_betweenness_max_nodes (", edge_betweenness_max_nodes, ")"))
  }
  
  # undirected, self-loops removed, strength weights (visitors summed over both directions)
  comm_label_propagation <- safe_memb(igraph::cluster_label_prop(ig_und, weights = w_und), "label_propagation")
  comm_louvain           <- safe_memb(igraph::cluster_louvain(ig_und, weights = w_und), "louvain")
  comm_leading_eigen     <- safe_memb(igraph::cluster_leading_eigen(ig_und, weights = w_und), "leading_eigenvector")
  comm_fast_greedy       <- safe_memb(igraph::cluster_fast_greedy(ig_und, weights = w_und), "fast_greedy")
  comm_leiden            <- safe_memb(igraph::cluster_leiden(ig_und, objective_function = "modularity", weights = w_und), "leiden")
  
  comm_spinglass <- if(n > spinglass_max_nodes){
    skip_memb("spinglass", paste0(n, " nodes exceeds spinglass_max_nodes (", spinglass_max_nodes, ")"))
  } else if(!igraph::is_connected(ig_und)){
    skip_memb("spinglass", "undirected graph is not connected")
  } else {
    safe_memb(igraph::cluster_spinglass(ig_und, weights = w_und), "spinglass")
  }
  
  # comparison run: identical to community_louvain (same seed, same weights)
  # except that self-loops are KEPT in the graph
  comm_louvain_self <- safe_memb(
    igraph::cluster_louvain(ig_und_loops, weights = w_und_loops),
    "louvain_self_strength")
  
  # ── 5. node-level structural measures ───────────────────────────────────────
  prog("Computing node-level structural measures...")
  
  coreness <- safe_num(igraph::coreness(ig_dir, mode = "all"), "coreness")
  
  # eccentricity: largest finite path cost (1/visitors) to any other node, mode "all"
  eccentricity <- safe_num({
    d_mat <- igraph::distances(ig_dir, weights = d_dir, mode = "all")
    apply(d_mat, 1, function(x){
      fv <- x[is.finite(x) & x > 0]
      if(length(fv) == 0) NA_real_ else max(fv)
    })
  }, "eccentricity")
  
  # local efficiency: for each node, mean inverse path cost (1/visitors, mode "all")
  # among its UNIQUE neighbours, using the subgraph of those neighbours only
  local_efficiency <- safe_num(vapply(seq_len(n), function(k){
    tryCatch({
      nbrs <- nb_nbr[nb_idx[[k]]]
      m    <- length(nbrs)
      if(m < 2) return(NA_real_)
      sub_g <- igraph::induced_subgraph(ig_dir, nbrs)
      d_sub <- igraph::distances(sub_g, weights = igraph::E(sub_g)$distance, mode = "all")
      inv   <- 1 / d_sub
      diag(inv) <- 0
      inv[!is.finite(inv)] <- 0
      sum(inv) / (m * (m - 1))
    }, error = function(e) NA_real_)
  }, numeric(1)), "local_efficiency")
  
  # neighbourhood connectivity (STRENGTH-BASED): mean strength of the UNIQUE neighbours of
  # each node, where strength = total visitors in + out (self-loops removed), i.e. the
  # same quantity as the `degree_weighted` column.
  # DECISION: degree_weighted in this script is weighted strength, so neighbourhood
  # connectivity ("average degree of a node's neighbours") uses strength as well, so the two
  # columns are on the same scale. Note it tracks the visitor volume (roughly county size)
  # of a node's neighbours. The edge-count version is kept as
  # neighborhood_connectivity_unweighted below.
  neighborhood_connectivity <- safe_num(vapply(seq_len(n), function(k){
    ix <- nb_idx[[k]]
    if(length(ix) == 0) return(NA_real_)
    mean(degree_weighted[nb_nbr[ix]])
  }, numeric(1)), "neighborhood_connectivity")
  
  # neighbourhood connectivity, UNWEIGHTED (renamed from the old neighborhood_connectivity):
  # mean number of connections (in + out edge count, ignoring visitor volume) of the
  # UNIQUE neighbours of each node. It measures how many other places a node's neighbours
  # connect to, regardless of how many visitors travel on those connections. This is the
  # textbook (topological) definition and the same kind of measure the earlier measles function
  # used (here each unique neighbour is counted once).
  deg_all <- igraph::degree(ig_dir, mode = "all", loops = FALSE)
  neighborhood_connectivity_unweighted <- safe_num(vapply(seq_len(n), function(k){
    ix <- nb_idx[[k]]
    if(length(ix) == 0) return(NA_real_)
    mean(deg_all[nb_nbr[ix]])
  }, numeric(1)), "neighborhood_connectivity_unweighted")
  
  # ── 6. assemble base table ──────────────────────────────────────────────────
  res <- data.frame(
    name                          = node_ids,
    degree_weighted               = degree_weighted,
    degree_unweighted             = degree_unweighted,
    eigenvector                   = eigenvector,
    betweenness                   = betweenness,
    closeness                     = closeness,
    page_rank                     = page_rank,
    community_walktrap_1          = comm_walktrap[[1]],
    community_walktrap_2          = comm_walktrap[[2]],
    community_walktrap_3          = comm_walktrap[[3]],
    community_walktrap_4          = comm_walktrap[[4]],
    community_walktrap_5          = comm_walktrap[[5]],
    community_walktrap_6          = comm_walktrap[[6]],
    community_infomap             = comm_infomap,
    community_edge_betweenness    = comm_edge_betweenness,
    community_label_propagation   = comm_label_propagation,
    community_louvain             = comm_louvain,
    community_louvain_self_strength = comm_louvain_self,
    community_spinglass           = comm_spinglass,
    community_leading_eigenvector = comm_leading_eigen,
    community_fast_greedy         = comm_fast_greedy,
    community_leiden              = comm_leiden,
    coreness                      = coreness,
    eccentricity                  = eccentricity,
    local_efficiency              = local_efficiency,
    neighborhood_connectivity     = neighborhood_connectivity,
    neighborhood_connectivity_unweighted = neighborhood_connectivity_unweighted,
    stringsAsFactors = FALSE
  )
  
  if(!compute_outbreak) return(res)
  
  # ── 7. outbreak-dependent measures ──────────────────────────────────────────
  # Distances run from the outbreak center OUTWARD along the home -> destination
  # direction (mode = "out"), with cost = 1/visitors.
  # Every column exists whenever compute_outbreak = TRUE.
  # MISSING-VALUE RULE when there is no outbreak center / positive node in the graph:
  #   counts, sums, flags and bridging  -> 0  (the true value is zero)
  #   distances, ranks, closest node    -> NA (undefined without a source; the
  #       distance / rank columns are filled with the largest finite value across
  #       ALL weeks by gnn_fill_outbreak_distances() after the weekly results are combined)
  # A step that FAILS (tryCatch) sets its columns to NA, never to 0.
  ob <- list(
    closest_outbreak_node              = rep(NA_character_, n),
    closest_outbreak_dist_weighted     = rep(NA_real_, n),
    nearest_positive_dist_weighted     = rep(NA_real_, n),
    avg_dist_all_positive_nodes        = rep(NA_real_, n),
    avg_dist_all_outbreak_nodes        = rep(NA_real_, n),
    highly_connected_neighbor_positive = integer(n),
    outbreak_inflow_influence          = numeric(n),
    outbreak_outflow_influence         = numeric(n),
    outbreak_combined_influence        = numeric(n),
    outbreak_centers_within_1_hops     = integer(n),
    outbreak_centers_within_2_hops     = integer(n),
    outbreak_centers_within_3_hops     = integer(n),
    outbreak_centers_within_4_hops     = integer(n),
    outbreak_centers_within_5_hops     = integer(n),
    outbreak_centers_within_1_hops_weighted = numeric(n),
    outbreak_centers_within_2_hops_weighted = numeric(n),
    outbreak_centers_within_3_hops_weighted = numeric(n),
    outbreak_centers_within_4_hops_weighted = numeric(n),
    outbreak_centers_within_5_hops_weighted = numeric(n),
    outbreak_bridging_binary           = integer(n),
    outbreak_bridging_count            = integer(n),
    outbreak_bfs_rank                  = rep(NA_real_, n),
    outbreak_bfs_dist                  = rep(NA_real_, n),
    outbreak_dfs_rank                  = rep(NA_real_, n)
  )
  
  outbreak_idx <- which(node_ids %in% outbreak_ids)
  positive_idx <- which(node_ids %in% positive_ids)
  positive_ids <- node_ids[positive_idx]   # keep only positives that are in the graph
  
  prog(paste(length(outbreak_idx), "outbreak node(s) and", length(positive_idx), "positive node(s) found in graph."))
  
  # ── positive-node measures: depend on POSITIVE nodes only, not on outbreak centers ──
  if(length(positive_idx) == 0){
    prog("No positive nodes in graph: positive-distance columns are NA (filled later), neighbour-positive flag is 0.")
  } else {
    
    # distance from positive nodes
    prog("Computing weighted distances to positive nodes...")
    dist_pos <- tryCatch(
      igraph::distances(ig_dir, v = positive_idx, to = igraph::V(ig_dir),
                        weights = d_dir, mode = "out"),
      error = function(e){ prog(paste0("positive-node distances failed: ", conditionMessage(e))); NULL }
    )
    if(!is.null(dist_pos)){
      # DECISION: a positive node's distance to ITSELF (0) is INCLUDED in the nearest and average
      # positive distances, so a positive node is 0 from the nearest positive node (the lowest
      # possible score) and its average is pulled down by its own 0. This is consistent with the
      # unweighted hop counts, where a center counts itself.
      ob$nearest_positive_dist_weighted <- as.numeric(unname(apply(dist_pos, 2, function(x){
        x[is.infinite(x)] <- NA
        if(all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
      })))
      ob$avg_dist_all_positive_nodes <- as.numeric(unname(apply(dist_pos, 2, function(x){
        fv <- x[is.finite(x)]
        if(length(fv) == 0) NA_real_ else mean(fv)
      })))
    }
    
    # highly connected neighbour positive (strength = visitors in + out, one value per UNIQUE neighbour)
    # nodes with no neighbours cannot have a positive neighbour -> 0
    # DECISION: this flag deliberately does NOT count the node itself (it only looks at its
    # neighbours). It is meant to show whether a neighbour may be influencing the node, not
    # whether the node is influencing itself, so a positive node with no positive neighbour
    # gets 0. This is different on purpose from the distance and hop-count columns, where a
    # node counts itself.
    prog("Computing highly connected neighbour positive binary...")
    ob$highly_connected_neighbor_positive <- tryCatch(
      vapply(seq_len(n), function(k){
        ix <- nb_idx[[k]]
        if(length(ix) == 0) return(0L)
        wts <- nb_w[ix]
        thr <- stats::quantile(wts, highly_connected_percentile, names = FALSE)
        top <- nb_nbr[ix][wts >= thr]
        as.integer(any(node_ids[top] %in% positive_ids))
      }, integer(1)),
      error = function(e){ prog(paste0("highly connected neighbour step failed: ", conditionMessage(e))); rep(NA_integer_, n) }
    )
  }
  
  # ── outbreak-center measures ──
  if(length(outbreak_idx) == 0){
    prog("No outbreak centers in graph: counts, influence and bridging are 0; distances / ranks are NA (filled later).")
  } else {
    
    # distance from every outbreak center to every node (rows = centers, in node order)
    prog("Computing weighted distances to outbreak centers...")
    dist_matrix <- tryCatch(
      igraph::distances(ig_dir, v = outbreak_idx, to = igraph::V(ig_dir),
                        weights = d_dir, mode = "out"),
      error = function(e){ prog(paste0("outbreak distances failed: ", conditionMessage(e))); NULL }
    )
    
    closest_row <- rep(NA_integer_, n)
    
    if(!is.null(dist_matrix)){
      # DECISION: a center's distance to ITSELF (0) is INCLUDED, same as for positives above.
      # A center is 0 from the closest center (itself), so closest_outbreak_dist_weighted is 0,
      # closest_outbreak_node is the node itself, and avg_dist_all_outbreak_nodes includes its own 0.
      # The BFS/DFS roots below are each node's closest center, so a center is traversed from itself.
      closest_row <- as.integer(unname(apply(dist_matrix, 2, function(x){
        x[is.infinite(x)] <- NA
        if(all(is.na(x))) NA_integer_ else which.min(x)
      })))
      ob$closest_outbreak_node <- node_ids[outbreak_idx][closest_row]   # NA when unreachable
      
      ob$closest_outbreak_dist_weighted <- as.numeric(unname(apply(dist_matrix, 2, function(x){
        x[is.infinite(x)] <- NA
        if(all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
      })))
      
      ob$avg_dist_all_outbreak_nodes <- as.numeric(unname(apply(dist_matrix, 2, function(x){
        fv <- x[is.finite(x)]
        if(length(fv) == 0) NA_real_ else mean(fv)
      })))
    }
    
    # outbreak influence: visitor flow to / from outbreak centers (direction-specific)
    # DECISION: the three influence columns (inflow, outflow, combined) deliberately do NOT include
    # the node's own self-loop visitors. They measure the external flow between a node and the
    # OTHER outbreak centers, i.e. how much other centers could be influencing the node, not the
    # node's own movement within itself. Self-loops are removed from the graph, so a center's
    # own visitors never enter these sums. This is different on purpose from the distance and
    # hop-count columns, where a node counts itself.
    prog("Computing outbreak influence scores...")
    infl <- tryCatch({
      el     <- igraph::as_data_frame(ig_dir, what = "edges")
      e_from <- match(el$from, node_ids)
      e_to   <- match(el$to,   node_ids)
      sum_by_index <- function(idx, w){
        out <- numeric(n)
        if(length(idx) > 0){
          s <- rowsum(w, idx)
          out[as.integer(rownames(s))] <- s[, 1]
        }
        out
      }
      from_out <- e_from %in% outbreak_idx
      to_out   <- e_to   %in% outbreak_idx
      inflow   <- sum_by_index(e_to[from_out],   el$weight[from_out])   # outbreak center -> node
      outflow  <- sum_by_index(e_from[to_out],   el$weight[to_out])     # node -> outbreak center
      list(inflow = inflow, outflow = outflow)
    }, error = function(e){ prog(paste0("influence step failed: ", conditionMessage(e))); NULL })
    if(!is.null(infl)){
      ob$outbreak_inflow_influence   <- infl$inflow
      ob$outbreak_outflow_influence  <- infl$outflow
      ob$outbreak_combined_influence <- infl$inflow + infl$outflow
    } else {
      ob$outbreak_inflow_influence   <- rep(NA_real_, n)
      ob$outbreak_outflow_influence  <- rep(NA_real_, n)
      ob$outbreak_combined_influence <- rep(NA_real_, n)
    }
    
    # outbreak centers within N hops (mode "all"), unweighted and weighted.
    #   outbreak_centers_within_N_hops          : number of centers within N hops. The node itself is
    #       0 hops away from itself, so an outbreak center COUNTS ITSELF (a center with no other
    #       center nearby has 1 for every N; a non-center with none nearby has 0).
    #       This matches the weighted distance columns, where a center is at distance 0 from itself.
    #   outbreak_centers_within_N_hops_weighted : like the unweighted count, an outbreak center
    #       COUNTS ITSELF. DECISION: a node's cost to itself is 0, so 1 / cost would be infinite;
    #       instead the node itself is added with the visitors that stay within it (its
    #       self-loop: home = destination), floored at 1 so a center never scores below the
    #       unweighted minimum of 1 (nodes with no self-loop row get 1). This is the same kind of
    #       quantity as the other centers' contribution: visitors on the connecting edge.
    #       Each OTHER center is counted as
    #       1 / (shortest path cost), cost = sum of 1/visitors along the cheapest path, mode "all".
    #       A center joined by one edge counts as roughly its visitor count; more hops or weaker
    #       edges shrink its contribution. The cheapest path is not limited to N hops.
    #       NOTE: self-loop visitors are usually much larger than the visitors on any single
    #       connecting edge, so a center's own term tends to dominate its weighted count.
    prog("Computing outbreak centers within 1-5 hops (unweighted and weighted)...")
    dist_all <- tryCatch(
      igraph::distances(ig_dir, v = outbreak_idx, to = igraph::V(ig_dir),
                        weights = d_dir, mode = "all"),
      error = function(e){ prog(paste0("weighted hop distances failed: ", conditionMessage(e))); NULL }
    )
    for(h in 1:5){
      nb_list <- tryCatch(
        igraph::neighborhood(ig_dir, order = h, mode = "all"),
        error = function(e){ prog(paste0(h, "-hop neighbourhoods failed: ", conditionMessage(e))); NULL }
      )
      if(is.null(nb_list)){
        ob[[paste0("outbreak_centers_within_", h, "_hops")]]          <- rep(NA_integer_, n)
        ob[[paste0("outbreak_centers_within_", h, "_hops_weighted")]] <- rep(NA_real_, n)
        next
      }
      
      ob[[paste0("outbreak_centers_within_", h, "_hops")]] <- tryCatch(
        vapply(seq_len(n), function(k){
          nbv <- as.integer(nb_list[[k]])      # includes node k itself (0 hops away)
          sum(nbv %in% outbreak_idx)
        }, integer(1)),
        error = function(e){ prog(paste0(h, "-hop count failed: ", conditionMessage(e))); rep(NA_integer_, n) }
      )
      
      if(!is.null(dist_all)){
        ob[[paste0("outbreak_centers_within_", h, "_hops_weighted")]] <- tryCatch(
          vapply(seq_len(n), function(k){
            nbv  <- as.integer(nb_list[[k]])
            nbv  <- nbv[nbv != k]                  # OTHER nodes within h hops
            self_term <- if(k %in% outbreak_idx) max(self_visitors[k], 1) else 0   # own self-loop visitors, floor 1
            rows <- match(nbv, outbreak_idx)       # row of dist_all = position in outbreak_idx
            rows <- rows[!is.na(rows)]
            if(length(rows) == 0) return(self_term)
            self_term + sum(1 / dist_all[rows, k])
          }, numeric(1)),
          error = function(e){ prog(paste0(h, "-hop weighted count failed: ", conditionMessage(e))); rep(NA_real_, n) }
        )
      } else {
        ob[[paste0("outbreak_centers_within_", h, "_hops_weighted")]] <- rep(NA_real_, n)
      }
    }
    
    # outbreak bridging: for every ORDERED pair of centers (src -> tgt), nodes lying on any
    # shortest path (cost = 1/visitors, direction "out") are counted once per pair
    prog("Computing outbreak bridging...")
    bridging_count <- tryCatch({
      cnt <- integer(n)
      if(length(outbreak_idx) >= 2){
        for(src in outbreak_idx){
          tgts <- outbreak_idx[outbreak_idx != src]
          sp   <- igraph::all_shortest_paths(ig_dir, from = src, to = tgts,
                                             weights = d_dir, mode = "out")$res
          if(length(sp) == 0) next
          paths  <- lapply(sp, as.integer)
          tgt_of <- vapply(paths, function(p) p[length(p)], integer(1))
          inter  <- lapply(paths, function(p) if(length(p) > 2) p[2:(length(p) - 1)] else integer(0))
          for(tg in unique(tgt_of)){
            u <- unique(unlist(inter[tgt_of == tg]))
            if(length(u) > 0) cnt[u] <- cnt[u] + 1L
          }
        }
      }
      cnt
    }, error = function(e){ prog(paste0("bridging step failed: ", conditionMessage(e))); NULL })
    if(!is.null(bridging_count)){
      ob$outbreak_bridging_count  <- as.integer(bridging_count)
      ob$outbreak_bridging_binary <- as.integer(bridging_count > 0)
    } else {
      ob$outbreak_bridging_count  <- rep(NA_integer_, n)
      ob$outbreak_bridging_binary <- rep(NA_integer_, n)
    }
    
    # BFS / DFS from each node's closest outbreak center (mode "out").
    # Assignment uses the 1/visitors distance; rank and dist are hop-based
    # because igraph::bfs / dfs do not accept edge weights.
    # DECISION: there is NO outbreak_dfs_dist column. The DFS "distance" is the depth of a node
    # in the DFS tree, which is not a shortest path (unlike the BFS distance). Because the graph is
    # dense, a DFS runs deep in a long chain, so the depth is almost always the DFS rank - 1 and
    # carries essentially the same information as outbreak_dfs_rank. Only the rank is kept for DFS.
    prog("Computing BFS/DFS from outbreak roots...")
    tryCatch({
      assigned_root <- outbreak_idx[closest_row]          # NA when no center is reachable
      bfs_rank <- rep(NA_real_, n); bfs_dist <- rep(NA_real_, n)
      dfs_rank <- rep(NA_real_, n)
      for(j in unique(stats::na.omit(assigned_root))){
        assigned_nodes <- which(assigned_root == j)
        bfs_res <- igraph::bfs(ig_dir, root = j, mode = "out", dist = TRUE)
        dfs_res <- igraph::dfs(ig_dir, root = j, mode = "out")
        bfs_pos <- match(seq_len(n), as.integer(bfs_res$order))
        dfs_pos <- match(seq_len(n), as.integer(dfs_res$order))
        bfs_rank[assigned_nodes] <- bfs_pos[assigned_nodes]
        bfs_dist[assigned_nodes] <- as.numeric(bfs_res$dist)[assigned_nodes]
        dfs_rank[assigned_nodes] <- dfs_pos[assigned_nodes]
      }
      ob$outbreak_bfs_rank <- bfs_rank
      ob$outbreak_bfs_dist <- bfs_dist
      ob$outbreak_dfs_rank <- dfs_rank
    }, error = function(e){ prog(paste0("BFS/DFS step failed: ", conditionMessage(e))) })
  }
  
  for(nm in names(ob)) res[[nm]] <- ob[[nm]]
  
  # week-level flags (constant within a call): separate "no source this week"
  # from a node that simply has a long distance to a source
  res$any_outbreak_center_in_graph <- as.integer(length(outbreak_idx) > 0)
  res$any_positive_in_graph        <- as.integer(length(positive_idx) > 0)
  res
}
# <<< END SHARED CORE <<<


# ----------------------------------
# Fill distance / rank columns with the largest finite value across ALL weeks
# ----------------------------------
# Distances, BFS/DFS ranks and BFS/DFS hop distances have no value when a week has
# no source (or a node cannot be reached from one). For models that need complete
# data these NAs are replaced by ONE fixed value per column: the largest finite
# value that column takes in ANY week. It must therefore run on the COMBINED table
# of all weeks, never on a single weekly file. closest_outbreak_node is a label and
# stays NA. Pass fill_values (the "distance_fill_values" attribute of an earlier
# result) to reuse the same constants on new data.
gnn_fill_outbreak_distances <- function(
    df,
    fill_values = NULL,
    prog        = function(msg) invisible(NULL)
){
  dist_cols <- c("closest_outbreak_dist_weighted",
                 "nearest_positive_dist_weighted",
                 "avg_dist_all_positive_nodes",
                 "avg_dist_all_outbreak_nodes",
                 "outbreak_bfs_rank", "outbreak_bfs_dist",
                 "outbreak_dfs_rank")
  dist_cols <- dist_cols[dist_cols %in% names(df)]
  if(length(dist_cols) == 0){
    prog("No outbreak distance columns found; nothing to fill.")
    return(df)
  }
  
  used <- stats::setNames(rep(NA_real_, length(dist_cols)), dist_cols)
  for(cn in dist_cols){
    v  <- df[[cn]]
    fv <- if(!is.null(fill_values) && !is.na(fill_values[cn])) as.numeric(fill_values[cn]) else {
      fin <- v[is.finite(v)]
      if(length(fin) == 0) NA_real_ else max(fin)
    }
    if(is.na(fv)){
      prog(paste0(cn, ": no finite value in any week; column left as NA."))
      next
    }
    n_na <- sum(is.na(v))
    v[is.na(v)] <- fv
    df[[cn]] <- v
    used[cn] <- fv
    prog(paste0(cn, ": filled ", n_na, " NA value(s) with ", format(fv, digits = 8), "."))
  }
  attr(df, "distance_fill_values") <- used
  df
}


# ----------------------------------
# Fill node-level structural measures (eccentricity, closeness, local efficiency,
# neighbourhood connectivity weighted and unweighted)
# ----------------------------------
# Added December 15, 2026. These five columns are NA when the measure is undefined for a node.
# For models that need complete data the NAs are replaced as follows:
#
#   eccentricity                          ONE fixed value per column: the largest finite value the
#                                         column takes in ANY week (same rule as
#                                         gnn_fill_outbreak_distances()). Eccentricity is a path
#                                         cost (1/visitors), so a node with no finite path to any
#                                         other node is the most extreme case.
#   closeness                             0   (a node that cannot reach any other node has no
#                                         closeness; igraph can give NaN for such nodes, which is
#                                         also filled)
#   local_efficiency                      0   (fewer than 2 neighbours: there is no neighbour pair
#                                         to communicate; unreachable pairs already count as 0)
#   neighborhood_connectivity             0   (no neighbours: the true neighbour strength is zero)
#   neighborhood_connectivity_unweighted  0   (no neighbours: the true neighbour degree is zero)
#
# DECISIONS
#   Failed steps    A week in which a column is NA for EVERY node means the measure FAILED that
#                   week (see safe_num() in the core function), not that every node is undefined.
#                   Those rows are LEFT NA, never filled, so a failure is not hidden as a real 0
#                   or a real maximum. Counted in the progress message. With time_col = NULL the
#                   whole table is treated as one week.
#   Scale           Fill values are on the raw scale (before any log1p / lag / z-score in the models).
#   Leakage         The "largest finite value" is taken over every week in df. For prediction
#                   models, compute it on the TRAINING weeks only and pass it back through
#                   fill_values for the full data (the "node_fill_values" attribute of that result),
#                   exactly as for the distance columns. The 0 rules do not depend on the data.
#   Columns         Only columns that exist in df are filled. To change a rule, edit fill_rules.
#
# Must be run on the COMBINED table of all weeks, never on a single weekly file (the eccentricity
# constant would differ from week to week). Pass fill_values (the "node_fill_values" attribute of an
# earlier result) to reuse the same constants on new data.
#
# Arguments
#   df           combined node statistics table (output of the variant / invariant analysis)
#   time_col     name of the week column, used only to detect weeks where a measure failed;
#                NULL = the table is a single graph (time invariant analysis)
#   fill_values  optional named numeric vector of constants to use instead of recomputing them
gnn_fill_node_statistics <- function(
    df,
    time_col    = NULL,
    fill_values = NULL,
    prog        = function(msg) invisible(NULL)
){
  fill_rules <- c(eccentricity                         = "max",
                  closeness                            = "zero",
                  local_efficiency                     = "zero",
                  neighborhood_connectivity            = "zero",
                  neighborhood_connectivity_unweighted = "zero")
  fill_rules <- fill_rules[names(fill_rules) %in% names(df)]
  if(length(fill_rules) == 0){
    prog("No node-level structural measure columns found; nothing to fill.")
    return(df)
  }
  if(!is.null(time_col) && !time_col %in% names(df)){
    stop("time_col \"", time_col, "\" is not a column of df.")
  }
  wk <- if(is.null(time_col)) rep("all", nrow(df)) else as.character(df[[time_col]])
  
  used <- stats::setNames(rep(NA_real_, length(fill_rules)), names(fill_rules))
  for(cn in names(fill_rules)){
    v <- df[[cn]]
    
    # rows of weeks in which this column is NA for EVERY node = the measure failed: leave NA
    wk_all_na  <- tapply(is.na(v), wk, all)
    failed_row <- as.logical(wk_all_na[wk])
    failed_row[is.na(failed_row)] <- FALSE
    
    fv <- if(!is.null(fill_values) && !is.na(fill_values[cn])) as.numeric(fill_values[cn]) else
      if(fill_rules[cn] == "zero") 0 else {
        fin <- v[is.finite(v)]
        if(length(fin) == 0) NA_real_ else max(fin)
      }
    if(is.na(fv)){
      prog(paste0(cn, ": no finite value in any week; column left as NA."))
      next
    }
    to_fill  <- is.na(v) & !failed_row      # is.na() is TRUE for NaN too
    n_na     <- sum(to_fill)
    n_failed <- sum(is.na(v) & failed_row)
    v[to_fill] <- fv
    df[[cn]] <- v
    used[cn] <- fv
    prog(paste0(cn, ": filled ", n_na, " NA value(s) with ", format(fv, digits = 8),
                if(n_failed > 0) paste0("; left ", n_failed, " NA row(s) in week(s) where the measure failed") else "",
                "."))
  }
  attr(df, "node_fill_values") <- used
  df
}


# ----------------------------------
# Community flow measures (one graph / one week)
# ----------------------------------
# For EVERY community column of the core output (community_walktrap_1 ... community_leiden)
# this describes how visitor flow moves within and between communities, and gives each
# community's values to every node in it. The result is ONE LONG TABLE with one row per
# node per community method:
#
#   community_method            the core output column name, e.g. "community_louvain"
#   community                   the node's community label under that method (an arbitrary label)
#   within_comm_flow            visitors whose home AND destination are both in the community
#   comm_inflow_from_positives  visitors arriving in the community from OTHER communities that
#                               contain at least one positive node
#   comm_outflow_to_positives   visitors leaving the community for OTHER communities that
#                               contain at least one positive node
#   comm_conductance            boundary flow / the smaller of (community volume, volume of
#                               everything else), on the symmetrized flow. 0 to 1: lower = more
#                               self-contained, higher = porous boundary.
#
# DECISIONS
#   Flow direction  home -> destination: flow[i, j] = visitors with home in community i and
#                   destination in community j.
#   Self-loops      excluded from every flow (visitors who stay within their own node are not
#                   movement between places; same rule as the graphs in the core function).
#                   This applies to ALL methods, including community_louvain_self_strength,
#                   so the methods stay comparable.
#   Positive nodes  the any_positive set (positive_ids), NOT the outbreak centers.
#                   "Communities with a positive node" is yes / no for each community (at least
#                   one positive node in it). A community's own positives never count: inflow and
#                   outflow use OTHER communities only, so a node's own positive status is not
#                   inside these columns.
#   No positives    0 (the true value is zero). positive_ids = NULL (positives were not
#                   computed) gives NA instead.
#   Not computable  conductance is NA when the partition has a single community or there is
#                   no flow. A method that failed or was skipped (all-NA membership) keeps its
#                   rows, with NA values.
#   Timing          the values describe the SAME week as the graph (no lag). Lag them in the models.
#
# Arguments
#   edges          data.frame: from, to, weight (home -> destination, weight = visitors); the same
#                  edges given to gnn_compute_node_statistics()
#   node_ids       the same node ids given to gnn_compute_node_statistics()
#   membership_df  the output of gnn_compute_node_statistics(): a `name` column plus community_* columns
#   positive_ids   positive node ids (any_positive set); NULL = unknown (positive-flow columns are NA)
gnn_community_statistics <- function(
    edges,
    node_ids,
    membership_df,
    positive_ids = NULL,
    prog         = function(msg) invisible(NULL)
){
  
  node_ids <- as.character(node_ids)
  n        <- length(node_ids)
  if(n == 0) stop("No nodes were supplied.")
  if(!"name" %in% names(membership_df)) stop("membership_df needs a `name` column.")
  comm_cols <- grep("^community_", names(membership_df), value = TRUE)
  if(length(comm_cols) == 0) stop("membership_df has no community_* columns.")
  
  row_of <- match(node_ids, as.character(membership_df$name))
  if(anyNA(row_of)) stop("Some node_ids are not in membership_df$name.")
  
  # flow table: home -> destination visitors; self-loops and invalid rows are removed
  e_from <- match(as.character(edges$from), node_ids)
  e_to   <- match(as.character(edges$to),   node_ids)
  w      <- as.numeric(edges$weight)
  keep   <- !is.na(e_from) & !is.na(e_to) & !is.na(w) & is.finite(w) & w > 0 & e_from != e_to
  e_from <- e_from[keep]
  e_to   <- e_to[keep]
  w      <- w[keep]
  
  pos_known <- !is.null(positive_ids)
  is_pos    <- node_ids %in% as.character(positive_ids)   # NULL -> character(0) -> all FALSE
  
  # one row per node, all measures NA (used for failed / skipped methods)
  base_rows <- function(cc){
    data.frame(name                       = node_ids,
               community_method           = cc,
               community                  = as.integer(membership_df[[cc]][row_of]),
               within_comm_flow           = NA_real_,
               comm_inflow_from_positives = NA_real_,
               comm_outflow_to_positives  = NA_real_,
               comm_conductance           = NA_real_,
               stringsAsFactors = FALSE)
  }
  
  one_method <- function(cc){
    out   <- base_rows(cc)
    m_raw <- out$community
    if(anyNA(m_raw)){
      prog(paste0(cc, ": membership is missing (method failed or was skipped); community measures set to NA."))
      return(out)
    }
    u  <- sort(unique(m_raw))
    k  <- length(u)
    mi <- match(m_raw, u)           # community index 1..k for every node
    
    # mixing matrix: M[i, j] = visitors with home in community i and destination in community j
    M <- matrix(0, k, k)
    if(length(w) > 0){
      s <- rowsum(w, (mi[e_to] - 1L) * k + mi[e_from])      # column-major cell number
      M[as.integer(rownames(s))] <- s[, 1]
    }
    
    within <- diag(M)
    vol    <- rowSums(M) + colSums(M)                       # flow touching the community
    denom  <- pmin(vol, 2 * sum(M) - vol)                   # smaller of inside vs. outside volume
    cond   <- ifelse(denom > 0, (vol - 2 * within) / denom, NA_real_)
    
    if(pos_known){
      # does each community contain at least one positive node?
      has_pos <- as.vector(tapply(is_pos, factor(mi, levels = seq_len(k)), any))
      Mb <- M
      diag(Mb) <- 0                                         # between-community flow only
      infl  <- colSums(Mb[has_pos, , drop = FALSE])         # arriving from positive communities
      outfl <- rowSums(Mb[, has_pos, drop = FALSE])         # leaving to positive communities
    } else {
      infl  <- rep(NA_real_, k)
      outfl <- rep(NA_real_, k)
    }
    
    out$within_comm_flow           <- within[mi]
    out$comm_inflow_from_positives <- infl[mi]
    out$comm_outflow_to_positives  <- outfl[mi]
    out$comm_conductance           <- cond[mi]
    out
  }
  
  res <- lapply(comm_cols, function(cc){
    tryCatch(one_method(cc), error = function(e){
      prog(paste0(cc, " community measures failed (set to NA): ", conditionMessage(e)))
      base_rows(cc)
    })
  })
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  res
}


# ----------------------------------
# Community partition stability between weeks
# ----------------------------------
# For each community method, compares every week's partition with the PREVIOUS week's
# partition on the nodes that are in both weeks. Community labels are arbitrary
# ("community 2" in one week has no link to "community 2" in another), so label-invariant
# measures are used:
#   comm_stability_nmi        normalized mutual information: 1 = identical, 0 = unrelated
#   comm_stability_adj_rand   adjusted Rand index: 1 = identical, about 0 = what chance gives
# TIMING: a week is compared with the week before it, so the value belongs to the CURRENT
# week and is known at that week (the first week has NA). It is one value per week and
# method, so every node in that week gets the same value. Lag it in the models.
# NA is returned when fewer than min_shared nodes are shared, or when either week's
# partition has a single community (the measures are undefined).
#
# Must be run on the COMBINED table of all weeks, never on a single weekly file.
#
# Arguments
#   community_df  the long table from gnn_community_statistics() for all weeks, with a week column
#   time_col      name of the week column
#   id_col        name of the node id column
# Returns one row per week and method: <time_col>, community_method, <time_col>_prev (the week
# it was compared with), n_shared, comm_stability_nmi, comm_stability_adj_rand
gnn_community_stability <- function(
    community_df,
    time_col,
    id_col     = "name",
    min_shared = 5,
    prog       = function(msg) invisible(NULL)
){
  
  need <- c(time_col, id_col, "community_method", "community")
  if(!all(need %in% names(community_df))){
    stop("community_df is missing column(s): ", paste(setdiff(need, names(community_df)), collapse = ", "))
  }
  
  wk_all  <- community_df[[time_col]]
  weeks   <- sort(unique(wk_all[!is.na(wk_all)]))
  wk_chr  <- as.character(weeks)
  methods <- unique(as.character(community_df$community_method))
  
  rows <- vector("list", length(methods) * length(weeks))
  r    <- 0L
  for(mm in methods){
    sel   <- which(as.character(community_df$community_method) == mm)
    sub   <- community_df[sel, c(time_col, id_col, "community"), drop = FALSE]
    by_wk <- split(sub, as.character(sub[[time_col]]))
    
    for(i in seq_along(weeks)){
      cur <- by_wk[[wk_chr[i]]]
      if(is.null(cur)) next
      
      prev_wk <- weeks[ifelse(i > 1, i - 1L, NA_integer_)]
      prev    <- if(i > 1) by_wk[[wk_chr[i - 1]]] else NULL
      nmi  <- NA_real_
      ari  <- NA_real_
      n_sh <- NA_integer_
      
      if(!is.null(prev)){
        sh   <- intersect(as.character(prev[[id_col]]), as.character(cur[[id_col]]))
        n_sh <- length(sh)
        if(n_sh >= min_shared){
          ca <- prev$community[match(sh, as.character(prev[[id_col]]))]
          cb <- cur$community[match(sh, as.character(cur[[id_col]]))]
          ok <- !is.na(ca) & !is.na(cb)
          ca <- ca[ok]
          cb <- cb[ok]
          if(length(ca) >= min_shared && length(unique(ca)) > 1 && length(unique(cb)) > 1){
            nmi <- suppressWarnings(igraph::compare(ca, cb, method = "nmi"))
            ari <- suppressWarnings(igraph::compare(ca, cb, method = "adjusted.rand"))
            if(!is.finite(nmi)) nmi <- NA_real_
            if(!is.finite(ari)) ari <- NA_real_
          }
        }
      }
      
      row <- data.frame(weeks[i], mm, prev_wk, n_sh, nmi, ari, stringsAsFactors = FALSE)
      names(row) <- c(time_col, "community_method", paste0(time_col, "_prev"),
                      "n_shared", "comm_stability_nmi", "comm_stability_adj_rand")
      r <- r + 1L
      rows[[r]] <- row
    }
  }
  
  if(r == 0L){
    prog("No weeks found; stability table is empty.")
    return(NULL)
  }
  res <- do.call(rbind, rows[seq_len(r)])
  rownames(res) <- NULL
  res
}


# ----------------------------------
# Time-variant (weekly) function
# ----------------------------------

gnn_movement_statistics_function_variant <- function(
    movement_df,                      # one row per home -> poi pair per week
    spatial_object              = NULL,   # optional: only pois whose id is in spatial_object[[spatial_identifier]] are kept
    time_iteration,                   # e.g. "week"
    poi_name,                         # e.g. "poi_fips"
    home_name,                        # e.g. "home_fips"
    spatial_identifier,               # e.g. "county_fips"
    graph_weight,                     # e.g. "visitors"
    save_intermediate_path,           # folder for the weekly .rds files
    save_combined_file_path,          # folder for the combined file
    save_name,                        # file name of the combined file
    pathogen                    = NULL,   # not used (kept so existing calls still work)
    positives_df                = NULL,   # needs time_iteration, spatial_identifier and the variables below
    outbreak_center_calculate   = "Yes",  # "Yes" or "No"
    outbreak_positive_variable  = NULL,   # outbreak centers = rows where this variable > 0
    any_positive_variable       = NULL,   # positive nodes   = rows where this variable > 0
    highly_connected_percentile = 0.90,
    community_seed              = 42,
    spinglass_max_nodes         = 500,    # 0 = never run, Inf = always run
    edge_betweenness_max_nodes  = 500,    # 0 = never run, Inf = always run
    n_cores                     = NULL,   # NULL = half of the detected cores
    skip_existing               = FALSE,  # FALSE = recompute every week and overwrite existing weekly files
    # TRUE  = skip weeks that already have a weekly .rds in save_intermediate_path
    community_measures          = TRUE,   # TRUE = also compute the community flow measures + week-to-week stability
    # (long table saved as <save_name>_community.rds in save_combined_file_path)
    verbose                     = TRUE
){
  
  library(foreach)
  library(doParallel)
  
  progress_msg <- function(msg, verbose){
    if(verbose) message("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)
  }
  
  # ── check inputs ─────────────────────────────────────────────────────────────
  if(!outbreak_center_calculate %in% c("Yes", "No")){
    stop("outbreak_center_calculate must be \"Yes\" or \"No\".")
  }
  do_outbreak <- outbreak_center_calculate == "Yes"
  
  need_move <- c(time_iteration, poi_name, home_name, graph_weight)
  if(!all(need_move %in% names(movement_df))){
    stop("movement_df is missing column(s): ", paste(setdiff(need_move, names(movement_df)), collapse = ", "))
  }
  
  if(do_outbreak){
    if(is.null(positives_df) || is.null(outbreak_positive_variable) || is.null(any_positive_variable)){
      stop("positives_df, outbreak_positive_variable and any_positive_variable are required when outbreak_center_calculate = \"Yes\".")
    }
    need_pos <- c(time_iteration, spatial_identifier, outbreak_positive_variable, any_positive_variable)
    if(!all(need_pos %in% names(positives_df))){
      stop("positives_df is missing column(s): ", paste(setdiff(need_pos, names(positives_df)), collapse = ", "))
    }
  }
  
  dir.create(save_intermediate_path, showWarnings = FALSE, recursive = TRUE)
  
  # weekly community files go in a subfolder, so they are never mixed up with (or combined
  # with) the weekly node-statistics files in save_intermediate_path
  comm_path <- file.path(save_intermediate_path, "community_measures")
  if(community_measures){
    dir.create(comm_path, showWarnings = FALSE, recursive = TRUE)
  }
  
  # create the folder for the combined file up front, so a missing folder cannot make
  # the run fail at the very end, after all weeks have been computed
  dir.create(save_combined_file_path, showWarnings = FALSE, recursive = TRUE)
  if(!dir.exists(save_combined_file_path)){
    stop("Could not create save_combined_file_path: ", save_combined_file_path)
  }
  
  # ── cluster ──────────────────────────────────────────────────────────────────
  progress_msg("Detecting cores and setting up cluster...", verbose)
  
  if(is.null(n_cores)){
    detected <- parallel::detectCores()
    if(is.na(detected)) detected <- 2
    n.cores <- max(1L, floor(detected / 2))
  } else {
    n.cores <- n_cores
  }
  
  # outfile = "" sends the workers' output (the prog() messages) to the console / job log
  # of the main R process. The default (/dev/null) discards it, which hides all progress.
  my.cluster <- parallel::makeCluster(n.cores, type = "PSOCK", outfile = "")
  on.exit(try(parallel::stopCluster(my.cluster), silent = TRUE), add = TRUE)
  doParallel::registerDoParallel(cl = my.cluster)
  
  # time_vector = ALL weeks in movement_df; these are all combined at the end.
  # todo_vector = the weeks computed in this run. With skip_existing = FALSE (default)
  # that is every week and existing weekly files are overwritten. With
  # skip_existing = TRUE, weeks that already have a weekly .rds file are not recomputed
  # (a week with only an _ERROR.txt file has no .rds, so it is retried).
  # weeks are sorted (oldest first) and NA weeks are removed, so the output order does not
  # depend on the row order of movement_df. Rows with an NA week cannot be assigned to a
  # graph and are ignored.
  tv_raw <- movement_df[[time_iteration]]
  if(anyNA(tv_raw)){
    progress_msg(paste0(sum(is.na(tv_raw)), " row(s) of movement_df have an NA ", time_iteration,
                        " and are ignored."), TRUE)
  }
  time_vector  <- sort(unique(tv_raw[!is.na(tv_raw)]))
  if(length(time_vector) == 0) stop("No non-NA values found in ", time_iteration, ".")
  if(skip_existing){
    already     <- file.exists(file.path(save_intermediate_path, paste0(time_vector, ".rds")))
    if(community_measures){
      # a week counts as done only when BOTH its main file and its community file exist
      already <- already & file.exists(file.path(comm_path, paste0(time_vector, ".rds")))
    }
    todo_vector <- time_vector[!already]
    progress_msg(paste("skip_existing = TRUE:", sum(already), "week(s) already have a result file and will be skipped;",
                       length(todo_vector), "to compute."), verbose)
  } else {
    todo_vector <- time_vector
  }
  n_iterations <- length(todo_vector)
  core_fun     <- gnn_compute_node_statistics   # exported to the workers
  comm_fun     <- gnn_community_statistics      # exported to the workers
  
  # ── pre-split the data by week ───────────────────────────────────────────────
  # Each worker task receives ONLY its own week (as an iterated argument) instead of a
  # copy of the whole movement table, which cuts memory use and start-up time. Only the
  # columns that are used are kept, and only the weeks that will be computed. The slices
  # are in the same order as todo_vector (empty weeks give a zero-row data frame).
  progress_msg("Splitting movement data by week...", verbose)
  week_key  <- as.character(todo_vector)
  move_cols <- unique(c(time_iteration, home_name, poi_name, graph_weight))
  move_slim <- movement_df[as.character(movement_df[[time_iteration]]) %in% week_key, move_cols, drop = FALSE]
  week_slices <- split(move_slim, factor(as.character(move_slim[[time_iteration]]), levels = week_key))
  rm(move_slim)
  
  if(do_outbreak){
    pos_cols <- unique(c(time_iteration, spatial_identifier, outbreak_positive_variable, any_positive_variable))
    pos_slim <- positives_df[as.character(positives_df[[time_iteration]]) %in% week_key, pos_cols, drop = FALSE]
    pos_slices <- split(pos_slim, factor(as.character(pos_slim[[time_iteration]]), levels = week_key))
    rm(pos_slim)
  } else {
    pos_slices <- rep(list(data.frame()), length(week_key))   # placeholders, not used
  }
  
  progress_msg(paste("Starting processing of", n_iterations, "time iterations across", n.cores, "cores..."), verbose)
  
  # ── parallel loop (one task per week; a failed week never stops the others) ──
  # wk_raw / pos_wk are the pre-split slices for this week. movement_df and positives_df
  # are deliberately NOT referenced inside the loop, so they are not copied to the workers.
  results <- foreach(
    iter_idx       = seq_along(todo_vector),
    wk_raw         = week_slices,
    pos_wk         = pos_slices,
    .export        = c("core_fun", "comm_fun"),
    .errorhandling = "pass"
  ) %dopar% {
    
    week_select   <- todo_vector[iter_idx]
    out_file      <- file.path(save_intermediate_path, paste0(week_select, ".rds"))
    comm_out_file <- file.path(comm_path, paste0(week_select, ".rds"))
    err_file    <- file.path(save_intermediate_path, paste0(week_select, "_ERROR.txt"))
    
    prog <- function(msg){
      if(verbose) message("[", format(Sys.time(), "%H:%M:%S"), "] ",
                          "[", iter_idx, "/", n_iterations, " | ", week_select, "] ", msg)
    }
    
    tryCatch({
      
      prog("Filtering movement data...")
      wk <- wk_raw     # this week's rows (pre-split)
      if(!is.null(spatial_object)){
        wk <- wk[wk[[poi_name]] %in% spatial_object[[spatial_identifier]], , drop = FALSE]
      }
      
      # NA / zero visitors are removed BEFORE the home/poi filter and before 1/visitors
      wk <- wk[!is.na(wk[[graph_weight]]) & wk[[graph_weight]] > 0, , drop = FALSE]
      
      # keep nodes that are both an origin and a destination in this week
      home <- unique(wk[[home_name]])
      poi  <- unique(wk[[poi_name]])
      new  <- wk[wk[[poi_name]] %in% home, , drop = FALSE]
      new  <- new[new[[home_name]] %in% poi, , drop = FALSE]
      
      # sort with the radix method so node order does not depend on locale or row order
      node_ids <- sort(unique(as.character(c(new[[home_name]], new[[poi_name]]))), method = "radix")
      edges    <- data.frame(from   = as.character(new[[home_name]]),
                             to     = as.character(new[[poi_name]]),
                             weight = new[[graph_weight]],
                             stringsAsFactors = FALSE)
      
      outbreak_ids <- character(0)
      positive_ids <- character(0)
      if(do_outbreak){
        wk_pos <- pos_wk   # this week's positives rows (pre-split)
        outbreak_ids <- as.character(unique(
          wk_pos[[spatial_identifier]][which(wk_pos[[outbreak_positive_variable]] > 0)]))
        positive_ids <- as.character(unique(
          wk_pos[[spatial_identifier]][which(wk_pos[[any_positive_variable]] > 0)]))
        prog(paste("Found", length(outbreak_ids), "outbreak center(s) and",
                   length(positive_ids), "positive node(s) in the positives data."))
      }
      
      week_df <- core_fun(
        edges                       = edges,
        node_ids                    = node_ids,
        compute_outbreak            = do_outbreak,
        outbreak_ids                = outbreak_ids,
        positive_ids                = positive_ids,
        highly_connected_percentile = highly_connected_percentile,
        community_seed              = community_seed,
        spinglass_max_nodes         = spinglass_max_nodes,
        edge_betweenness_max_nodes  = edge_betweenness_max_nodes,
        prog                        = prog
      )
      
      week_df[[time_iteration]]     <- week_select
      week_df[[spatial_identifier]] <- week_df$name
      
      # community flow measures (same week, same edges and positives as the core call).
      # Positives = the any_positive set; NULL (unknown) when outbreak measures are off.
      if(community_measures){
        prog("Computing community flow measures...")
        comm_df_wk <- comm_fun(
          edges         = edges,
          node_ids      = node_ids,
          membership_df = week_df,
          positive_ids  = if(do_outbreak) positive_ids else NULL,
          prog          = prog
        )
        comm_df_wk[[time_iteration]] <- week_select
        saveRDS(comm_df_wk, file = comm_out_file)
      }
      
      prog("Saving intermediate RDS file...")
      saveRDS(week_df, file = out_file)
      if(file.exists(err_file)) file.remove(err_file)
      prog("Done.")
      "ok"
      
    }, error = function(e){
      # record the failure, remove any stale result for this week, keep going
      try(writeLines(paste0("Week ", week_select, " failed: ", conditionMessage(e)), err_file), silent = TRUE)
      if(file.exists(out_file)) try(file.remove(out_file), silent = TRUE)
      if(community_measures && file.exists(comm_out_file)) try(file.remove(comm_out_file), silent = TRUE)
      paste0("ERROR: ", conditionMessage(e))
    })
  }
  
  # ── stop cluster ─────────────────────────────────────────────────────────────
  progress_msg("All iterations complete. Stopping cluster...", verbose)
  try(parallel::stopCluster(my.cluster), silent = TRUE)
  
  status <- vapply(results, function(r){
    if(is.character(r) && length(r) == 1) r
    else if(inherits(r, "error")) paste0("ERROR: ", conditionMessage(r))
    else "ERROR: unknown"
  }, character(1))
  failed <- todo_vector[status != "ok"]
  
  if(length(failed) > 0){
    progress_msg(paste0("WARNING: ", length(failed), " of ", n_iterations,
                        " time iterations failed: ", paste(failed, collapse = ", "),
                        ". See the *_ERROR.txt files in ", save_intermediate_path, "."), TRUE)
  }
  
  # ── combine the weekly files for ALL weeks in movement_df ────────────────────
  # (weeks computed in this run plus, with skip_existing = TRUE, weeks skipped because
  # their file already existed)
  progress_msg("Loading and combining intermediate RDS files...", verbose)
  wanted <- file.path(save_intermediate_path, paste0(time_vector, ".rds"))
  have   <- wanted[file.exists(wanted)]
  progress_msg(paste("Found", length(have), "files to combine."), verbose)
  if(length(have) == 0) stop("No weekly results were produced; nothing to combine.")
  
  movement_list <- lapply(have, function(f){
    tryCatch(readRDS(f), error = function(e){
      progress_msg(paste0("Could not read ", f, ": ", conditionMessage(e)), TRUE)
      NULL
    })
  })
  
  final_df <- dplyr::bind_rows(movement_list)
  rownames(final_df) <- NULL
  
  # fill NA distances / ranks with the largest finite value across ALL weeks.
  # Done here (after combining) so every week gets the same constant. The weekly
  # .rds files keep the raw NAs.
  if(do_outbreak){
    progress_msg("Filling NA distance / rank columns with the largest finite value across all weeks...", verbose)
    final_df <- gnn_fill_outbreak_distances(final_df, prog = function(msg) progress_msg(msg, verbose))
  }
  
  # fill NA node-level structural measures (eccentricity, closeness, local efficiency,
  # neighbourhood connectivity weighted / unweighted). Also done after combining, so the
  # eccentricity constant is the same for every week. Not tied to the outbreak columns.
  progress_msg("Filling NA node-level structural measures (eccentricity, closeness, local efficiency, neighbourhood connectivity)...", verbose)
  final_df <- gnn_fill_node_statistics(final_df, time_col = time_iteration,
                                       prog = function(msg) progress_msg(msg, verbose))
  
  progress_msg(paste("Final dataset has", nrow(final_df), "rows and",
                     ncol(final_df), "columns."), verbose)
  
  progress_msg(paste("Saving final combined file to:", file.path(save_combined_file_path, save_name)), verbose)
  saveRDS(final_df, file.path(save_combined_file_path, save_name))
  
  # ── community measures: combine weeks, add partition stability, save ─────────
  if(community_measures){
    progress_msg("Combining weekly community measures...", verbose)
    cwanted <- file.path(comm_path, paste0(time_vector, ".rds"))
    chave   <- cwanted[file.exists(cwanted)]
    comm_list <- lapply(chave, function(f){
      tryCatch(readRDS(f), error = function(e){
        progress_msg(paste0("Could not read ", f, ": ", conditionMessage(e)), TRUE)
        NULL
      })
    })
    comm_df <- dplyr::bind_rows(comm_list)
    
    if(nrow(comm_df) > 0){
      # stability needs ALL weeks at once, so it is computed here, after combining.
      # Each week is compared with the previous week; the value belongs to the current week.
      stab <- tryCatch(
        gnn_community_stability(comm_df, time_col = time_iteration, id_col = "name",
                                prog = function(msg) progress_msg(msg, verbose)),
        error = function(e){
          progress_msg(paste0("Community stability failed (columns set to NA): ", conditionMessage(e)), TRUE)
          NULL
        })
      
      if(!is.null(stab)){
        comm_df <- dplyr::left_join(
          comm_df,
          stab[, c(time_iteration, "community_method", "comm_stability_nmi", "comm_stability_adj_rand")],
          by = c(time_iteration, "community_method"))
      } else {
        comm_df$comm_stability_nmi      <- NA_real_
        comm_df$comm_stability_adj_rand <- NA_real_
      }
      
      # order by week, then method (in the order the methods appear), then node
      m_levels <- unique(comm_df$community_method)
      comm_df  <- comm_df[order(comm_df[[time_iteration]],
                                match(comm_df$community_method, m_levels),
                                comm_df$name), , drop = FALSE]
      rownames(comm_df) <- NULL
      comm_df[[spatial_identifier]] <- comm_df$name
      
      base_name <- sub("\\.rds$", "", save_name, ignore.case = TRUE)
      comm_file <- file.path(save_combined_file_path, paste0(base_name, "_community.rds"))
      progress_msg(paste("Saving combined community measures to:", comm_file), verbose)
      saveRDS(comm_df, comm_file)
      
      if(!is.null(stab)){
        stab_file <- file.path(save_combined_file_path, paste0(base_name, "_community_stability.rds"))
        saveRDS(stab, stab_file)
      }
      attr(final_df, "community_file") <- comm_file
    } else {
      progress_msg("No weekly community files found; community table not created.", TRUE)
    }
  }
  
  progress_msg("All done!", verbose)
  attr(final_df, "failed_weeks") <- failed
  invisible(final_df)
}


# ----------------------------------
# Time-invariant function
# ----------------------------------

gnn_network_statistics_function_invariant <- function(
    movement_df,                      # e.g. nys_movement_avg: home_sw_id, poi_sw_id, visitors
    spatial_object              = NULL,   # optional: only pois whose id is in spatial_object[[spatial_identifier]] are kept
    poi_name,                         # e.g. "poi_sw_id"
    home_name,                        # e.g. "home_sw_id"
    spatial_identifier,               # e.g. "sw_id"
    graph_weight,                     # e.g. "visitors"
    positives_df                = NULL,   # e.g. polio_sum: sw_id, total_positives
    positive_variable           = NULL,   # e.g. "total_positives" - defines BOTH outbreak centers and positive nodes
    outbreak_center_calculate   = "Yes",  # "Yes" or "No"
    highly_connected_percentile = 0.90,
    community_seed              = 42,
    spinglass_max_nodes         = 500,    # 0 = never run, Inf = always run
    edge_betweenness_max_nodes  = 500,    # 0 = never run, Inf = always run
    save_path                   = NULL,   # optional full file path (incl. filename) to save the result
    community_measures          = TRUE,   # TRUE = also compute the community flow measures (long table)
    save_community_path         = NULL,   # optional full file path (incl. filename) to save the community table
    verbose                     = TRUE
){
  
  prog <- function(msg){
    if(verbose) message("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)
  }
  
  # ── check inputs ─────────────────────────────────────────────────────────────
  if(!outbreak_center_calculate %in% c("Yes", "No")){
    stop("outbreak_center_calculate must be \"Yes\" or \"No\".")
  }
  do_outbreak <- outbreak_center_calculate == "Yes"
  
  need_move <- c(poi_name, home_name, graph_weight)
  if(!all(need_move %in% names(movement_df))){
    stop("movement_df is missing column(s): ", paste(setdiff(need_move, names(movement_df)), collapse = ", "))
  }
  
  if(do_outbreak){
    if(is.null(positives_df) || is.null(positive_variable)){
      stop("positives_df and positive_variable are required when outbreak_center_calculate = \"Yes\".")
    }
    need_pos <- c(spatial_identifier, positive_variable)
    if(!all(need_pos %in% names(positives_df))){
      stop("positives_df is missing column(s): ", paste(setdiff(need_pos, names(positives_df)), collapse = ", "))
    }
  }
  
  # ── filter movement data ─────────────────────────────────────────────────────
  prog("Filtering movement data...")
  
  wk <- movement_df
  if(!is.null(spatial_object)){
    wk <- wk[wk[[poi_name]] %in% spatial_object[[spatial_identifier]], , drop = FALSE]
  }
  
  # NA / zero visitors are removed BEFORE the home/poi filter and before 1/visitors
  wk <- wk[!is.na(wk[[graph_weight]]) & wk[[graph_weight]] > 0, , drop = FALSE]
  
  # keep nodes that are both an origin and a destination somewhere
  home <- unique(wk[[home_name]])
  poi  <- unique(wk[[poi_name]])
  new  <- wk[wk[[poi_name]] %in% home, , drop = FALSE]
  new  <- new[new[[home_name]] %in% poi, , drop = FALSE]
  
  # sort with the radix method so node order does not depend on locale or row order
  node_ids <- sort(unique(as.character(c(new[[home_name]], new[[poi_name]]))), method = "radix")
  edges    <- data.frame(from   = as.character(new[[home_name]]),
                         to     = as.character(new[[poi_name]]),
                         weight = new[[graph_weight]],
                         stringsAsFactors = FALSE)
  
  # ── outbreak centers / positives ─────────────────────────────────────────────
  # positives_df is already summed over the whole study period, so there is no
  # date filter. Positive nodes = the same set as outbreak centers.
  outbreak_ids <- character(0)
  if(do_outbreak){
    outbreak_ids <- as.character(unique(
      positives_df[[spatial_identifier]][which(positives_df[[positive_variable]] > 0)]))
    prog(paste("Found", length(outbreak_ids), "outbreak center(s) in the positives data."))
  }
  
  # ── statistics (shared core) ─────────────────────────────────────────────────
  df_gnn <- gnn_compute_node_statistics(
    edges                       = edges,
    node_ids                    = node_ids,
    compute_outbreak            = do_outbreak,
    outbreak_ids                = outbreak_ids,
    positive_ids                = outbreak_ids,
    highly_connected_percentile = highly_connected_percentile,
    community_seed              = community_seed,
    spinglass_max_nodes         = spinglass_max_nodes,
    edge_betweenness_max_nodes  = edge_betweenness_max_nodes,
    prog                        = prog
  )
  
  df_gnn[[spatial_identifier]] <- df_gnn$name
  
  # single graph = single "week": fill NA distances / ranks with the largest finite value in this run
  if(do_outbreak){
    df_gnn <- gnn_fill_outbreak_distances(df_gnn, prog = prog)
  }
  
  # single graph: fill NA node-level structural measures (eccentricity = largest finite value in
  # this run; closeness, local efficiency and neighbourhood connectivity = 0)
  df_gnn <- gnn_fill_node_statistics(df_gnn, time_col = NULL, prog = prog)
  
  if(!is.null(save_path)){
    prog(paste("Saving result to:", save_path))
    tryCatch(saveRDS(df_gnn, save_path),
             error = function(e) warning("Could not save to ", save_path, ": ", conditionMessage(e)))
  }
  
  # ── community flow measures (long table, one row per node per community method) ──
  # Positives = the same set as the outbreak centers (positive_variable defines both).
  # No stability here: there is only one graph. The table is attached to the result as
  # attr(df_gnn, "community_table") so the main data frame keeps its shape.
  if(community_measures){
    comm_tab <- tryCatch(
      gnn_community_statistics(edges         = edges,
                               node_ids      = node_ids,
                               membership_df = df_gnn,
                               positive_ids  = if(do_outbreak) outbreak_ids else NULL,
                               prog          = prog),
      error = function(e){
        warning("Community measures failed: ", conditionMessage(e))
        NULL
      })
    if(!is.null(comm_tab)){
      comm_tab[[spatial_identifier]] <- comm_tab$name
      if(!is.null(save_community_path)){
        prog(paste("Saving community measures to:", save_community_path))
        tryCatch(saveRDS(comm_tab, save_community_path),
                 error = function(e) warning("Could not save to ", save_community_path, ": ", conditionMessage(e)))
      }
    }
    attr(df_gnn, "community_table") <- comm_tab
  }
  
  prog("All done!")
  return(df_gnn)
}