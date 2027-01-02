# igraph C library changelog

## [main]

### Added

- `igraph_hamming()` creates a Hamming graph (experimental function). Thanks to @zxawry for contributing this functionality in #2890!
- `igraph_is_triangle_free()` determines whether a graph contains no triangles (experimental function).
- `igraph_is_reciprocal()` checks whether all edges of a directed graph are reciprocated, taking edge multiplicities into account (experimental function).
- `igraph_is_potentially_connected()` determines whether a connected realization exists for a given degree sequence. Thanks to Arnar Bjarni Arnarson @Tagl for contributing this functionality in #2924!
- `igraph_matrix_is_any_nan()` and `igraph_matrix_is_all_finite()` check whether a matrix contains NaN values or non-finite values.
- `igraph_betweenness_subset()` and `igraph_edge_betweenness_subset()` now support normalization with `normalized=true`, which previously returned `IGRAPH_UNIMPLEMENTED`. Scores are divided by the number of source-target pairs that could contribute to them.

### Changed

- `igraph_transitive_closure()` now copies graph and vertex attributes to the result. Edge attributes are not copied, as the edges of the closure do not correspond to edges of the original graph (#2932).
- `igraph_write_graph_dot()` no longer writes numeric attribute values that are NaN. In some contexts, NaN stands for a missing value (e.g. `NA` in R/igraph), but Graphviz does not treat it as such: for example, a vertex with `width=NaN` was drawn with an incorrect size instead of the default one.
- `igraph_read_graph_pajek()` now stores a custom vertex parameter called `id` in the `id` vertex attribute. Previously, it was renamed to `id_`.
- `igraph_write_graph_leda()` no longer writes comment lines, as some programs that read LEDA files do not support them.
- igraph now requires plfit 0.9.4 or later when built with an external plfit library.
- In `igraph_community_leiden_simple()`, the `IGRAPH_LEIDEN_OBJECTIVE_ER` objective function now uses a definition consistent with `IGRAPH_LEIDEN_OBJECTIVE_MODULARITY` for undirected graphs. The definition for directed graphs was already consistent. To exactly reproduce the behaviour of igraph 1.0.x with the `IGRAPH_LEIDEN_OBJECTIVE_ER` objective function for undirected graphs, set `resolution` to a value that is smaller by a factor of `n / (n+1)` than what you used in 1.0.x, where `n` is the vertex count. Note that igraph 1.0.x computed `p` using `igraph_density(..., loops=true)`, but did not document that self-loops were assumed possible. The definition that is used now is fully documented.
- `igraph_community_leiden()` and `igraph_community_leiden_simple()` now reject `n_iterations = 0`. Previously, no optimization was done in this case, and `quality` and `nb_clusters` were left uninitialized. Use a negative `n_iterations` to iterate until the clustering no longer changes.
- `igraph_community_spinglass()` and `igraph_community_spinglass_single()` now reject inputs that they previously handled incorrectly without warning:
  - graphs with self-loops, which were ignored when finding communities, but could make the reported modularity incorrect;
  - directed graphs with the original implementation of `igraph_community_spinglass()` and with `igraph_community_spinglass_single()`, which ignored not only edge directions, as documented, but also one edge of each pair of reciprocal edges;
  - `IGRAPH_SPINCOMM_UPDATE_SIMPLE` with the implementation of `igraph_community_spinglass()` for negative weights and with `igraph_community_spinglass_single()`, which always used the configuration model;
  - negative weights with `igraph_community_spinglass_single()`, which does not support them.
- `igraph_community_spinglass()` and `igraph_community_spinglass_single()` now support disconnected graphs. Graphs with at least two vertices but no edges are still rejected.
- The `modularity` output parameter of `igraph_community_spinglass()` was renamed to `quality`, as in `igraph_community_leiden()`. It returns the value of the objective function, which is not always a modularity.
- The documentation of `igraph_layout_lgl()` now recommends `2 * sqrt(area / vcount)` for `maxdelta` instead of `vcount`, and `1.5 * sqrt(area / vcount)` for `cellsize` instead of `sqrt(sqrt(area))`. The new values produce much less tangled layouts with fewer edge crossings. High-level interfaces that use the old values as defaults should update them. Due to the bug fixes in this release, the old values can result in much longer running times on some large sparse graphs.
- In `interfaces/functions.yaml`, the defaults of `igraph_layout_lgl()` that depend on the graph are now the symbolic constants `LGL_MAXDELTA`, `LGL_AREA`, `LGL_REPULSERAD` and `LGL_CELLSIZE`. Interface generators must define these, using the values recommended in the documentation. The previous default of `cellsize` was incorrect, and made the function much slower.
- In `interfaces/functions.yaml`, the `lambda` and `modularity` parameters of `igraph_community_spinglass()` were renamed to `gamma_minus` and `quality`, to match the C function.

### Removed

- The `STR()` macro, deprecated since 0.10.9, was removed. Use `igraph_strvector_get()` instead: replace `STR(sv, i)` with `igraph_strvector_get(&sv, i)`.

### Fixed

#### Incorrect results

- `igraph_adjlist_init()` would incorrectly set the `IGRAPH_PROP_HAS_MULTI` cache entry to `true` under the following conditions: the input was directed with some mutual edges, but no multi-edges; the `mode=IGRAPH_ALL` and `multiple=IGRAPH_NO_MULTIPLE` parameters were set. An incorrect cache entry may cause various igraph functions to return invalid results.
- `igraph_adjlist_init()` would incorrectly set the `IGRAPH_PROP_HAS_MULTI` cache entry to `true` under the following conditions: the input was undirected with some self-loops, but no multi-edges; the `loops=IGRAPH_LOOPS_TWICE` and `multiple=IGRAPH_NO_MULTIPLE` parameters were set; it was not yet cached whether the graph had multi-edges. An incorrect cache entry may cause various igraph functions to return invalid results.
- When `igraph_adjlist_init()` or `igraph_lazy_adjlist_init()` were called with `multiple=IGRAPH_NO_MULTIPLE`, they would not remove all multi-edges under the following conditions: the input was directed, had some mutual edges, but no multi-edges; `mode=IGRAPH_ALL` was set, meaning that mutual edges effectively act like multi-edges; it was already cached that the graph had no multi-edges. This could have caused several igraph functions that ignore edge directions in directed graphs to return invalid results in some cases.
- `igraph_degree()` counted self-loops twice with `IGRAPH_LOOPS_ONCE` on undirected graphs when `mode` was `IGRAPH_OUT` or `IGRAPH_IN`, even though `mode` is ignored for undirected graphs. This also affected `igraph_maxdegree()`, `igraph_sort_vertex_ids_by_degree()` and `igraph_strength()` without weights. This bug was introduced in igraph 1.0.0 when the function gained support for `IGRAPH_LOOPS_ONCE`.
- `igraph_strength()` with weights counted self-loops twice with `IGRAPH_LOOPS_ONCE` when all vertices were selected, on undirected graphs and with `mode=IGRAPH_ALL` on directed graphs. This bug was introduced in igraph 1.0.0 when the function gained support for `IGRAPH_LOOPS_ONCE`.
- `igraph_strength()` returned incorrect results when called without weights and with a vertex selection whose size differed from the vertex count. The result always had one entry per vertex of the graph: when fewer vertices were selected, it was padded with zeros; when more were selected (i.e. with repetitions), it was truncated. Results computed with weights were not affected. This bug was introduced in 0.10.0.
- `igraph_centralization_degree_tmax()` returned the theoretical maximum for `IGRAPH_LOOPS_TWICE` instead of `IGRAPH_LOOPS_ONCE` for directed graphs with `mode=IGRAPH_ALL`. As a result, `igraph_centralization_degree()` returned normalized centralization scores that were too small with these parameters. This bug was introduced in igraph 1.0.0 when the function gained support for `IGRAPH_LOOPS_ONCE`.
- `igraph_get_adjacency()` and `igraph_get_adjacency_sparse()` now count each self-loop only once on the diagonal of upper and lower triangular matrices, even with `IGRAPH_LOOPS_TWICE`. The full adjacency matrix, with self-loops counted twice, is then the triangular matrix plus its transpose. This is how `igraph_adjacency()` and related functions have read triangular matrices since igraph 1.0.0. Previously, converting an undirected graph to a triangular matrix and back with `IGRAPH_LOOPS_TWICE` doubled its self-loops.
- `igraph_adjacency()`, `igraph_weighted_adjacency()`, `igraph_sparse_adjacency()` and `igraph_sparse_weighted_adjacency()` in `IGRAPH_ADJ_PLUS` mode now use `A + A^T` on the diagonal as well when `IGRAPH_LOOPS_TWICE` is given. The diagonal of the sum, `2 A(i,i)`, is twice the self-loop count, so a diagonal entry `A(i,i)` gives `A(i,i)` self-loops. Previously, `A(i,i)` itself was halved, i.e. the number of self-loops or the self-loop weight was half of what it should have been, and the unweighted functions rejected odd entries. Creating an undirected graph from the unweighted adjacency matrix of a directed one in this mode now gives the same result as `igraph_to_undirected()` with `IGRAPH_TO_UNDIRECTED_EACH`. This mode now always reads the diagonal this way, so results with `IGRAPH_LOOPS_ONCE` are unchanged and equal those with `IGRAPH_LOOPS_TWICE`.
- `igraph_community_leiden()` and `igraph_community_leiden_simple()` lost the vertex moves made on the last aggregation level of an iteration. The result could then contain disconnected clusters, and with a negative `n_iterations` the functions could run forever (#2934). Thanks to Lucas Lopes Felipe @lucaslopes for fixing this (PR #2935)!
- `igraph_community_leiden()` and `igraph_community_leiden_simple()` incorrectly kept track of edge weights during refinement. Thanks to Lucas Lopes Felipe @lucaslopes for fixing this (PR #2939)!
- The distribution of results of `igraph_community_leiden()`, `igraph_community_leiden_simple()` and `igraph_community_multilevel()` over repeated runs depended not only on the network structure, but also on the vertex ordering in the network's representation. For example, when two 5-cliques shared a vertex, that vertex was grouped with the clique having lower vertex IDs in about 73% of runs, instead of 50%. This biased statistics computed from repeated runs, such as consensus matrices.
- `igraph_community_walktrap()` returned incorrect `modularity` scores and could return a suboptimal `membership` for graphs with self-loops. The `merges` output was correct. The returned modularity scores now agree with `igraph_modularity()`, and `membership` is the level of the dendrogram with the highest modularity.
- `igraph_community_fastgreedy()` never considered the partition obtained after the final merge when choosing the `membership` to return. When that partition had the highest modularity, `membership` was taken from the partition before the final merge, which may have lower modularity. This affected connected graphs for which a single community has the highest modularity. The `merges` and `modularity` outputs were correct.
- `igraph_community_edge_betweenness()` and `igraph_community_eb_get_merges()` returned the all-singletons partition as `membership`, instead of the one with the highest modularity, when `modularity = NULL` was passed.
- `igraph_community_optimal_modularity()` returned too large a modularity value for directed graphs with self-loops. The returned membership was correct.
- `igraph_community_voronoi()` returned 0 in `modularity` instead of the actual modularity score when a non-negative radius `r` was given and `membership` was `NULL`.
- `igraph_community_voronoi()` left `modularity` uninitialized on graphs with no edges. It now returns NaN in this case, consistent with `igraph_modularity()`.
- `igraph_community_spinglass()` now reports the value of the objective function it optimizes. Previously, the reported value could be incorrect for weighted graphs, the simple update rule, or non-default resolution parameters.
- `igraph_community_spinglass()` and `igraph_community_spinglass_single()` silently ignored all but one edge of each group of parallel edges, and in directed graphs, one edge of each pair of reciprocal edges, which affected the result. Now all these edges are taken into account.
- `igraph_community_spinglass()` with the implementation for negative weights used a wrong null model when the total positive or negative edge weight was below 0.001, so the result depended on the scale of the weights.
- `igraph_community_spinglass()` with `parupdate = true` and `IGRAPH_SPINCOMM_UPDATE_CONFIG` used incorrect community strengths during the annealing, which made its results worse.
- `igraph_community_spinglass()` with the original implementation usually did not raise the starting temperature even when it was too low, which gave poor results with large edge weights. Due to this fix, results for a given random seed may differ from those of earlier versions.
- `igraph_community_spinglass_single()` could remove the given vertex from its own community, and then return a community that did not contain it. The given vertex is now always part of the result.
- `igraph_laplacian_spectral_embedding()` returned incorrect results for undirected graphs with self-loops: self-loops were counted twice in the degrees, but only once on the diagonal of the adjacency matrix, so the decomposed matrix was not the Laplacian. `igraph_adjacency_spectral_embedding()` and `igraph_eigen_adjacency()` also counted undirected self-loops only once on the diagonal of the adjacency matrix. All three functions now count them twice, consistently with `igraph_get_adjacency()` using `IGRAPH_LOOPS_TWICE`, `igraph_get_laplacian()` and `igraph_eigenvector_centrality()`. This bug was introduced in igraph 0.9.0.
- `igraph_eigen_adjacency()` and `igraph_eigen_matrix_symmetric()` with `IGRAPH_EIGEN_ARPACK` could silently return incorrect eigenvalues, or fail with an ARPACK error, depending on the random seed. This was most common when requesting only the largest-magnitude eigenvalue (`IGRAPH_EIGEN_LM` with `howmany=1`). The cause was that these functions overrode the number of Lanczos vectors (`ncv`) in the ARPACK options with a value that was too small. They now let `igraph_arpack_rssolve()` choose `ncv` automatically (#589).
- `igraph_eigen_matrix_symmetric()` now uses `abstol=DBL_MIN` when calling `igraph_lapack_dsyevr()`, to achieve high relative accuracy. Previously it used `1e-14`, which is not suitable for matrices with eigenvalues close to zero. This fixes a convergence issue in `igraph_layout_mds()` when using BLIS as the BLAS implementation.
- `igraph_eigen_matrix_symmetric()` returned incorrect eigenvalues and eigenvectors with `IGRAPH_EIGEN_SM` (smallest magnitude) when using LAPACK. Results were always incorrect for positive or negative definite matrices, and could be incorrect for others.
- `igraph_arpack_rssolve()` and `igraph_arpack_rnsolve()` handle 2-by-2 problems without calling ARPACK. This special case had several bugs, which affected functions that use ARPACK on graphs with two vertices, such as `igraph_hub_and_authority_scores()`, `igraph_eigenvector_centrality()` and `igraph_adjacency_spectral_embedding()`: for diagonal matrices whose second diagonal entry is the larger one, the eigenvectors were swapped; `igraph_arpack_rssolve()` treated `LM` and `SM` as `LA` and `SA`; `igraph_arpack_rnsolve()` with `SI` returned the same complex eigenvalue twice instead of a conjugate pair; `igraph_arpack_rssolve()` could fail with a spurious "2x2 matrix is not symmetric" error when the two diagonal entries were nearly equal. Matrices with non-finite entries are now rejected with an error.
- `igraph_pagerank()`, `igraph_personalized_pagerank()` and `igraph_personalized_pagerank_vs()` ignored the `vids` vertex selector when using `IGRAPH_PAGERANK_ALGO_ARPACK` on graphs with no edges or with all-zero weights, returning scores for all vertices and accepting invalid vertex IDs.
- `igraph_betweenness()`, `igraph_edge_betweenness()`, and their `_cutoff()` and `_subset()` variants returned incorrect scores when some edge weights were infinite, unless a finite cutoff was used. Edges with infinite weight are now ignored, as in the distance functions.
- `igraph_betweenness()` and `igraph_betweenness_cutoff()` with `normalized=true` divided scores by the number of all vertex pairs instead of the number of pairs not containing the vertex itself, making them too small by a factor of `(n-2)/n`. This bug was present since the `normalized` parameter was added in igraph 1.0.0.
- In igraph 1.0.0 and 1.0.1, `igraph_distances_johnson()` could return incorrect distances in `IGRAPH_IN` mode with negative weights when source and target selections differed, and could access outside the result buffer for rectangular results. Earlier releases are unaffected because Johnson’s algorithm did not support `IGRAPH_IN`.
- `igraph_distances_floyd_warshall()` ignored source and target vertex selectors on singleton graphs, returning incorrect result matrix dimensions for empty selections or repeated source vertices. This bug was introduced in 0.10.4.
- `igraph_cohesive_blocks()` missed some blocks, and returned others that were not maximal, i.e. that were part of a larger set of vertices with the same or higher cohesion. For example, it did not find the largest set with cohesion 4 in Zachary's karate club network, only two smaller parts of it. The function is now also much faster. Blocks may be returned in a different order than before, but each block still appears after its parent.
- `igraph_vertex_connectivity()` and `igraph_cohesion()` returned `-1` for the null graph with `checks=false`, and a result that depended on `checks` for a directed singleton graph with one self-loop.
- `igraph_mincut()` crashed or returned an incorrect partition and cut on undirected graphs that have a minimum cut of zero capacity, which happens with zero edge capacities, when `partition`, `partition2` or `cut` was requested.
- `igraph_pseudo_diameter()` on directed graphs with `directed=true` often returned `from` and `to` in the wrong order, so that the distance from `from` to `to` was not the reported pseudo-diameter. The value of the pseudo-diameter was not affected. This bug was present since the function was added in 0.10.0.
- `igraph_simple_cycles()` and `igraph_simple_cycles_callback()` could miss cycles in directed graphs when edge directions are taken into account (`IGRAPH_OUT` or `IGRAPH_IN`), depending on vertex order (#2911, PR #2947). This bug was introduced in igraph 0.10.17. Thanks to Tim Bernhard @GenieTim for helping with debugging this issue and testing ideas!
- `igraph_read_graph_pajek()` determined the directedness of the graph incorrectly, simply basing it on whether a section of edges or of arcs appeared last in the file, even if that section was empty. Directed networks were often read as undirected, and undirected ones were sometimes read as directed.
- `igraph_read_graph_pajek()` silently gave a single directedness to files that mix directed edges (arcs) and undirected edges, which igraph cannot represent. Such files are now read as directed, with a warning.
- `igraph_read_graph_graphml()` filled the `id` edge attribute with vertex IDs instead of the edge IDs from the file. This bug was introduced in 1.0.0. Thanks to @zxawry for the fix (PR #2894)!
- `igraph_read_graph_dl()` kept trailing whitespace in vertex names given in a `labels:` section, so such names did not match the same names elsewhere.
- `igraph_read_graph_dl()` failed on some files whose data uses more vertices than declared, instead of reading them with a warning. In node lists, such vertices were silently dropped if they had no neighbours.
- `igraph_read_graph_ncol()` silently dropped vertices given in `predefnames` that did not appear in the file, if they came after the last vertex that did appear. These are now added as isolated vertices. When vertex names were requested, the function failed with an unhelpful error instead.
- `igraph_write_graph_leda()` wrote empty values for boolean edge attributes. Writing boolean vertex attributes produced a malformed file, or failed with an error. These bugs were present since support for boolean attributes was added in 0.10.1.
- `igraph_write_graph_leda()` often wrote incorrect reversal edge numbers for graphs with mutual edges or multi-edges. It now always writes 0, meaning that no reversal edge is set.
- `igraph_lune_beta_skeleton()` returned extra edges for `beta > 2`, and both `igraph_lune_beta_skeleton()` and `igraph_circle_beta_skeleton()` returned extra edges for `beta < 0.5`. Points inside the empty region were missed because the search radius was computed incorrectly. This bug was present since these functions were added in 1.0.0.
- `igraph_bipartite_iea_game()` sampled multigraphs uniformly instead of using independent edge assignment (IEA), so the generated graphs did not follow the documented distribution. `igraph_bipartite_game_gnm()` with `IGRAPH_MULTI_SW` and `IGRAPH_EDGE_LABELED` was not affected.
- `igraph_erdos_renyi_game_gnm()` and `igraph_bipartite_game_gnm()` returned incorrect graphs when sampling edge-labeled graphs without multi-edges, i.e. with `IGRAPH_EDGE_LABELED` but without `IGRAPH_MULTI_SW`. The results almost always contained multi-edges and self-loops, even though these were not allowed, and the results of `igraph_bipartite_game_gnm()` were usually not bipartite. This bug was present since the `edge_labeled` parameter was added in 1.0.0. Sampling with `IGRAPH_EDGE_UNLABELED`, which is the classic G(n,m) model, was not affected.
- `igraph_growing_random_game()` with `citation=false` never chose the first vertex as the target of an edge. In directed graphs, its in-degree was always zero; in undirected graphs, its degree was too low.
- `igraph_layout_fruchterman_reingold()` ignored much of the repulsion between vertices when using the grid-based variant, which is the default for graphs with more than 1000 vertices. As a result, many vertices could be placed almost on top of each other. Layouts created with the grid-based variant differ from those of earlier versions, and take longer to compute.
- `igraph_layout_lgl()` did not place the neighbours of the root vertex around it, but left them in random positions (since 0.10.0). Most edges attracted their endpoints twice as strongly as they should have, and vertices were also pulled towards neighbours that had not been placed yet (since 0.10.3). Additionally, the repulsion between some pairs of nearby vertices was ignored. Layouts differ from those of earlier versions.
- `igraph_layout_kamada_kawai()` could fail to converge, giving a poor layout with a high energy, mostly for graphs with many connected components. When the Hessian of the energy with respect to the position of the vertex being moved was not positive definite, the Newton-Raphson step moved that vertex towards a saddle point or a maximum, possibly very far away. The iteration could then cycle forever with a single vertex, leaving the rest of the layout unconverged (#2292). Such steps are now replaced by a step that never increases the energy. The same safeguard was added to `igraph_layout_kamada_kawai_3d()`. Layouts of most graphs differ slightly from those of earlier versions.
- `igraph_layout_fruchterman_reingold_3d()` computed the repulsion between vertices incorrectly for disconnected graphs, which distorted the layout. Layouts of disconnected graphs differ from those of earlier versions. Connected graphs were not affected.
- `igraph_layout_drl_3d()` applied the repulsion between vertices at incorrect locations, which often produced tangled, ball-like layouts that did not show the structure of the graph. Layouts differ from those of earlier versions.
- `igraph_layout_drl()` and `igraph_layout_drl_3d()` could place some vertices almost on top of each other, because repulsion was calculated from outdated vertex positions in the last stage of the algorithm. Layouts differ from those of earlier versions, most noticeably for small graphs.
- `igraph_layout_drl_3d()` gave uninitialized, arbitrary coordinates to vertices without neighbours, such as isolated vertices. These values also entered DrL's density grid, so they could affect the positions of the other vertices.
- `igraph_layout_reingold_tilford()` and `igraph_layout_reingold_tilford_circular()` placed all vertices on the same level when using `mode=IGRAPH_IN` with several roots, whether these were given or selected automatically, so the tree structure was not visible.
- `igraph_layout_reingold_tilford()` and `igraph_layout_reingold_tilford_circular()` modified the `roots` vector passed by the caller when several roots were given with non-zero `rootlevel` values. Calling them again with the same vector gave a different layout.
- When no roots were given, `igraph_layout_reingold_tilford()` and `igraph_layout_reingold_tilford_circular()` chose them by highest degree in graphs with fewer than 500 vertices and by lowest eccentricity in larger graphs, the opposite of the documented behaviour. Small graphs were often drawn deeper than necessary, and computing the layout of large graphs was slow. Layouts may differ from those of earlier versions. This bug was introduced in igraph 0.10.0.
- `igraph_layout_sugiyama()` could return incorrect edge control points in `routing`, and could read out of bounds and crash, in two cases: when the graph had more than one weakly connected component and an edge spanned more than one layer; and when edge 0 pointed upwards and spanned more than one layer (#3129). Vertex coordinates were not affected. This bug was present since `routing` was added in 1.0.0.
- `igraph_maximum_bipartite_matching()` returned an incorrect, too large `matching_weight` for weighted graphs when a matched pair of vertices was connected by several edges of the same weight. The matching itself was correct. Note that when `eps` is positive, edges whose weights differ by at most `eps` count as having the same weight.
- `igraph_independence_number()` returned incorrect, too large results for some graphs with self-loops. The same issue was fixed in `igraph_largest_independent_vertex_sets()` and `igraph_maximal_independent_vertex_sets()` in 0.10.16, but this function was missed.
- `igraph_hrg_fit()` returned an invalid, all-zero HRG model when `steps` was positive and none of the MCMC moves improved the likelihood of the initial dendrogram, e.g. for complete graphs. Using such a model in other HRG functions could crash igraph. The initial dendrogram is now returned in this case.
- The C attribute handler combined string attributes incorrectly with `IGRAPH_ATTRIBUTE_COMBINE_CONCAT`, `IGRAPH_ATTRIBUTE_COMBINE_RANDOM` and `IGRAPH_ATTRIBUTE_COMBINE_FUNCTION`, e.g. in `igraph_contract_vertices()` and `igraph_simplify()`. `CONCAT` and `RANDOM` used the values of the wrong vertices or edges. With `FUNCTION`, the combination function received empty strings, and the results for some merged vertices or edges were overwritten with the original values of others. igraph also wrote past the end of the result when more vertices or edges were merged into one than there were vertices or edges after merging. Thanks to Riha Ilyas @riha-dev for fixing this (PR #3002)!
- `igraph_count_multiple_1()` counted each undirected self-loop twice, returning twice the multiplicity of self-loops. `igraph_count_multiple()` was not affected.
- `igraph_site_percolation()` counted each self-loop twice in `edge_count`.
- `igraph_sparsemat_max()`, `igraph_sparsemat_min()` and `igraph_sparsemat_minmax()` never looked at the last stored entry of the matrix, and returned a wrong result when it held the extremum. As a consequence, `igraph_sparse_adjacency()` did not reject a negative entry when it was the last stored one, and silently ignored it.
- `igraph_sparsemat_is_symmetric()` reported some symmetric matrices as non-symmetric, e.g. ones with an explicitly stored zero whose transposed entry was not stored, or with `0.0` paired with `-0.0`. As a consequence, `igraph_sparse_adjacency()` and `igraph_sparse_weighted_adjacency()` rejected such matrices in `IGRAPH_ADJ_UNDIRECTED` mode. NaN values are now considered equal to each other.
- `igraph_blas_dnrm2()` returned an error code in place of the norm for vectors longer than the largest BLAS integer, because it reported an error although it cannot return an error code. It now supports such vectors (#3030).
- `igraph_sparse_adjacency()` and `igraph_sparse_weighted_adjacency()` silently left out edges whose matrix entry was stored only in the lower triangle, in the `IGRAPH_ADJ_MAX` mode, and in the `IGRAPH_ADJ_PLUS` and `IGRAPH_ADJ_MIN` (for negative entries) modes of the weighted version. This bug was present since these functions were added in 0.10.0. The weighted `IGRAPH_ADJ_MAX` and `IGRAPH_ADJ_MIN` modes now also pass NaN entries through to the weights, like `igraph_weighted_adjacency()`.
- `igraph_star()` and `igraph_wheel()` incorrectly returned the null graph when requesting a vertex count of `n=1`. Now they return the singleton graph.

#### Crashes and memory errors

- `igraph_vit_create()` and `igraph_eit_create()` did not reject negative vertex or edge IDs in single-vertex and single-edge selectors (`igraph_vss_1()`, `igraph_ess_1()`). Any function taking such a selector could access memory out of bounds, e.g. `igraph_degree()` or `igraph_delete_edges()`. The same affected the `to` argument of `igraph_get_shortest_path()`, `igraph_get_shortest_path_dijkstra()`, `igraph_get_shortest_path_bellman_ford()` and `igraph_get_widest_path()`. These now return `IGRAPH_EINVVID` or `IGRAPH_EINVEID`.
- `igraph_degree_1()`, `igraph_get_widest_paths()` and `igraph_bfs_simple()` did not validate their vertex ID argument, reading out of bounds for invalid IDs. `igraph_get_widest_path()` and `igraph_layout_lgl()` were affected as well.
- `igraph_count_multiple_1()` did not validate its edge ID argument, reading out of bounds for invalid IDs.
- `igraph_bond_percolation()` used edge IDs before validating them, and could access memory out of bounds even for valid edge IDs when fewer than `ecount` edges were given in `edge_order`.
- `igraph_get_adjacency()`, `igraph_get_adjacency_sparse()`, `igraph_get_stochastic_sparse()` and `igraph_local_scan_1_ecount()` (the latter on directed graphs) did not validate the length of the `weights` vector, reading out of bounds when it was too short.
- `igraph_is_matching()` and `igraph_is_maximal_matching()` did not validate the length of the `types` vector, reading out of bounds when it was too short.
- `igraph_community_label_propagation()` accepted initial labels equal to the vertex count, which could lead to out-of-bounds memory access.
- `igraph_arpack_rssolve()` and `igraph_arpack_rnsolve()` computed the sizes of their work arrays using `int` arithmetic, which overflowed for large problems, e.g. with the automatic `ncv` for matrices with more than about 107 million rows. This caused a spurious out-of-memory error, or, from about 215 million rows, a crash due to an undersized buffer. All functions that use ARPACK were affected, such as `igraph_eigenvector_centrality()`, `igraph_hub_and_authority_scores()` and `igraph_community_leading_eigenvector()`. ARPACK uses `int` for indexing, so such problems are now rejected with an `IGRAPH_EOVERFLOW` error. `igraph_arpack_storage_init()` performs the same check.
- `igraph_eigen_matrix()` crashed when the matrix was given as a function (`fun`) instead of a dense or sparse matrix.
- With igraph's internal (vendored) BLAS or LAPACK, the BLAS and LAPACK wrappers crashed for matrices with more than about 2^31 elements, such as 46341 x 46341, even though each dimension fits into an `int`. With the internal BLAS, `igraph_blas_ddot()`, `igraph_blas_dgemv()`, `igraph_blas_dgemv_array()` and `igraph_blas_dgemm()` also crashed for a length or dimension of exactly `INT_MAX`. Such input is now rejected with an `IGRAPH_EOVERFLOW` error. This also affects functions that use these wrappers, such as `igraph_layout_mds()` on graphs with 46341 or more vertices. External BLAS and LAPACK libraries are not affected, and matrices of this size remain allowed with them. Independently of the BLAS and LAPACK used, `igraph_lapack_dgeevx()` overflowed the workspace size computation when `rcondv` was requested for matrices of size 46338 x 46338 or larger, and now returns an `IGRAPH_EOVERFLOW` error for these.
- `igraph_blas_dgemm()` with nonzero `beta` checked the number of columns of `c` against the number of columns of the first factor instead of the second. It rejected valid input, and accepted a `c` with too few columns, writing past its end. It also passed an invalid leading dimension of 0 to BLAS when one of the matrices had no rows, which triggered a fatal error with the internal BLAS.
- Resolved undefined behaviour when passing signed `char` to `<ctype.h>` functions in file format parsers. The issue could potentially cause out-of-bounds access when igraph was compiled with MSVC. Thanks to Riha Ilyas @riha-dev for fixing this (PR #2944)!
- `igraph_hrg_dendrogram()` accessed memory out of bounds on every call, which could crash. This bug was introduced in 1.0.0.
- `igraph_adjacency_spectral_embedding()` and `igraph_laplacian_spectral_embedding()` triggered an assertion failure for directed graphs when the optional `Y` output was `NULL`.
- `igraph_personalized_pagerank()` with a reset vector, and `igraph_personalized_pagerank_vs()`, triggered an assertion failure on the null graph. They now return an empty result, like `igraph_pagerank()`.
- `igraph_hub_and_authority_scores()` would crash when an undirected graph was used and the optional `value` parameter was set to `NULL`. Note that hub and authority scores are meaningful in directed graphs only. In undirected graphs both are the same as eigenvector centralities.
- `igraph_mincut()` crashed on the undirected singleton graph when `partition`, `partition2` or `cut` was requested.
- `igraph_mincut()` crashed on connected undirected graphs when `value` was `NULL`. `value` is now documented as optional.
- `igraph_layout_drl()` and `igraph_layout_drl_3d()` could access memory out of bounds and crash when a vertex was close to the edge of the area covered by the layout, for example when starting from user-supplied coordinates near 2000 or -2000 in 2D, or near 125 or -125 in 3D.
- `igraph_layout_align()` triggered an assertion failure when the input layout contained NaN or infinite coordinates. Such input is now rejected with an error. The bug was present since the function was added in 0.10.17.
- `igraph_hsbm_game()` and `igraph_hsbm_list_game()` triggered an assertion failure instead of reporting an error when given an empty preference matrix with a non-empty `rho`.
- `igraph_lcf()` and `igraph_lcf_small()` triggered an assertion failure when given a negative vertex count, and crashed when given zero vertices together with a non-empty list of shifts. They now return an error.
- `igraph_asymmetric_preference_game()` could crash when it was interrupted, or when it failed after allocating memory, if `node_type_out_vec` or `node_type_in_vec` was `NULL`. It also leaked memory on such error paths. This bug was introduced in 0.10.1.
- `igraph_subisomorphic_lad()`, `igraph_community_spinglass()` and `igraph_community_spinglass_single()` ignored some out-of-memory errors in internal functions, and continued with incomplete or already freed data, which could crash.
- `igraph_community_spinglass()` triggered an assertion failure for graphs with 0 or 1 vertices when the modularity was requested but `membership = NULL` was passed.
- `igraph_community_spinglass()` with the original implementation could run forever on very small graphs when `spins = 2`, for example on a single edge.
- `igraph_community_spinglass()` and `igraph_community_spinglass_single()` now reject invalid inputs that previously caused an assertion failure, an endless loop, or an error only after a long computation: non-finite or all-zero edge weights, a non-finite `gamma` or `gamma_minus`, a negative `gamma_minus`, `coolfact = 0` with positive temperatures, and an infinite `starttemp`.
- `igraph_community_walktrap()` now rejects infinite edge weights. Previously, these usually led to each vertex being returned as its own community, and occasionally caused a crash.
- Functions that use lazy adjacency or incidence lists could crash instead of returning an error when they ran out of memory while querying the neighbours or incident edges of a vertex. This affected many functions, such as `igraph_bfs()`, `igraph_dfs()`, `igraph_distances_dijkstra()` and `igraph_closeness()` with weights. `igraph_ecc()` with an edge selector other than all edges and `igraph_is_biconnected()` also crashed in this situation.
- `igraph_all_st_cuts()` could crash when it was interrupted, instead of stopping cleanly. `igraph_all_st_cuts()`, `igraph_all_st_mincuts()`, `igraph_dominator_tree()`, `igraph_minimum_size_separators()` and `igraph_cohesive_blocks()` could also crash when they ran out of memory.
- `igraph_graph_power()`, `igraph_lastcit_game()`, `igraph_cited_type_game()`, `igraph_layout_drl()` and `igraph_layout_drl_3d()` could crash instead of reporting an error when running out of memory.
- Several functions could crash with a double free when encountering out-of-memory conditions: `igraph_barabasi_game()` with `IGRAPH_BARABASI_BAG`, `igraph_community_leiden()`, `igraph_community_multilevel()`, `igraph_degree_sequence_game()` with `IGRAPH_DEGSEQ_CONFIGURATION`, `igraph_preference_game()` when `node_type_vec` is `NULL`, `igraph_read_graph_gml()`, `igraph_sparsemat_index()` and `igraph_subisomorphic_lad()`. On the same condition, `igraph_community_leiden()`, `igraph_preference_game()` when `node_type_vec` is given and `igraph_transitive_closure()` leaked memory. `igraph_graphlets()` and `igraph_graphlets_candidate_basis()` leaked memory when running out of memory or when interrupted, and could also crash when running out of memory.
- `igraph_subisomorphic_lad()` now validates the length of its `domains` argument and the vertex IDs in it. Previously, invalid `domains` could cause a crash.
- `igraph_graphlets()` and `igraph_graphlets_candidate_basis()` triggered an assertion failure for graphs without edges. Now they return each vertex as a separate clique.
- `igraph_graphlets_project()` now returns an error when `cliques` contains invalid vertex IDs. Previously, this could cause a crash or silently produce meaningless results.
- `igraph_vs_copy()` and `igraph_es_copy()` could crash when they ran out of memory while copying a selector that holds its own vector. This bug was introduced in 0.10.1.
- `igraph_dqueue_get()` failed with a fatal "Out-of-bounds access" error for valid indices once the elements of the queue wrapped around the end of its storage, i.e. after elements were removed from the front and new ones were added. Before igraph 0.10, it returned 0 for such indices.
- `igraph_transitivity_local_undirected()` read out of bounds when computing results for 100 or more specific vertices, if some vertices were at distance two from this set. If such a vertex was also part of a triangle, it could also write out of bounds, which could corrupt the heap and crash igraph. The bug would not be triggered when selecting all vertices using `igraph_vs(s)_all()`.

#### Input validation

- Several functions accepted NaN for real-valued parameters because their range checks did not catch NaN. Depending on the function, this made igraph hang, trigger an assertion failure or silently return meaningless results. NaN is now rejected with an error by `igraph_rewire_edges()`, `igraph_rewire_directed_edges()` and `igraph_watts_strogatz_game()` (`prob`; previously a hang), `igraph_simple_interconnected_islands_game()` (`islands_pin`; previously an assertion failure), `igraph_layout_lgl()` (all real-valued parameters; previously an assertion failure or undefined behaviour), `igraph_community_spinglass()` and `igraph_community_spinglass_single()` (`gamma`, `coolfact`), `igraph_layout_fruchterman_reingold()`, `igraph_layout_fruchterman_reingold_3d()`, `igraph_layout_drl()` and `igraph_layout_drl_3d()` (edge weights), `igraph_layout_gem()` (temperatures), `igraph_pagerank()` and related functions (`damping`), `igraph_spanner()` (`stretch`), `igraph_forest_fire_game()` (`fw_prob`, `bw_factor`), `igraph_correlated_game()` and `igraph_correlated_pair_game()` (`corr`), `igraph_grg_game()` (`radius`) and `igraph_community_voronoi()` (`r`).
- A NaN `cutoff` was interpreted inconsistently: as no cutoff by `igraph_closeness_cutoff()`, `igraph_harmonic_centrality_cutoff()`, `igraph_distances_cutoff()`, `igraph_distances_dijkstra_cutoff()` and `igraph_nearest_neighbor_graph()`, but as an empty search by the unweighted variants of `igraph_betweenness_cutoff()` and `igraph_edge_betweenness_cutoff()`, which then returned all zeros. These functions now reject a NaN `cutoff` with an error.
- `igraph_betweenness_subset()` and `igraph_edge_betweenness_subset()` now reject duplicate vertices in `sources` or `targets` with an error. Previously, duplicate sources were counted multiple times, while duplicate targets were counted only once.
- `igraph_community_edge_betweenness()` now rejects infinite edge weights and lengths. Previously, these gave meaningless communities.
- Distance and shortest path functions that support negative weights now reject weights of negative infinity. Previously, `igraph_get_shortest_path()`, `igraph_get_shortest_paths()` and their `_bellman_ford()` variants could hang, `igraph_distances_bellman_ford()` did not always detect negative cycles, and `igraph_distances_johnson()` returned NaN distances. `igraph_distances()` was also affected. Widest path functions still accept such weights.
- `igraph_maximum_bipartite_matching()` now rejects NaN and positive infinite weights, as well as a NaN `eps` when weights are given. Previously, it ran forever with infinite weights or a NaN `eps`, and accepted NaN weights without warning.
- `igraph_graphlets()`, `igraph_graphlets_candidate_basis()` and `igraph_graphlets_project()` now reject NaN, infinite and negative weights. Previously, NaN and negative weights gave meaningless results, and infinite weights triggered an assertion failure.
- `igraph_convex_hull_2d()` now rejects NaN and infinite coordinates. Previously, it returned an incorrect convex hull.
- `igraph_pagerank()`, `igraph_personalized_pagerank()` and `igraph_personalized_pagerank_vs()` did not reject negative or NaN weights when using `IGRAPH_PAGERANK_ALGO_PRPACK` on undirected graphs, or on directed graphs with `directed=false`. Negative-weight edges were silently ignored, and NaN weights led to NaN results. The ARPACK method, and PRPACK with directed graphs and `directed=true`, were not affected.
- `igraph_pagerank()`, `igraph_personalized_pagerank()` and `igraph_personalized_pagerank_vs()` did not reject infinite weights, regardless of the algorithm or the graph's directedness. `IGRAPH_PAGERANK_ALGO_PRPACK` returned NaN results, while `IGRAPH_PAGERANK_ALGO_ARPACK` triggered a fatal error.
- `igraph_sbm_game()`, `igraph_hsbm_game()` and `igraph_hsbm_list_game()` now reject NaN probabilities, and `igraph_sbm_game()` also rejects infinite expected edge multiplicities in multigraph mode. Such values previously gave graphs with silently missing edges.
- `igraph_hsbm_list_game()` did not reject `mlist`, `rholist` and `Clist` arguments of different lengths unless both `mlist` and `Clist` differed in length from `rholist`. Extra blocks in `mlist` were silently left without intra-block edges.
- `igraph_erdos_renyi_game_gnp()` and `igraph_bipartite_game_gnp()` now reject a NaN `p`, and an infinite `p` in multigraph mode, with a clear error message. Previously, with `edge_labeled=true`, such values caused undefined behaviour.
- `igraph_static_fitness_game()` accepted negative out-fitness scores for directed graphs as long as all in-fitness scores were non-negative, silently producing incorrect graphs. This bug was introduced in igraph 0.10.13. NaN or infinite fitness scores are now also rejected; previously they caused an assertion failure or an infinite loop.
- `igraph_static_fitness_game()` and `igraph_static_power_law_game()` returned the null graph instead of an error when a positive number of edges was requested for zero vertices. `igraph_static_fitness_game()` also did not reject edge counts larger than `IGRAPH_ECOUNT_MAX`, leading to an integer overflow when multi-edges were allowed.
- `igraph_chung_lu_game()` rejected out- and in-weights whose sums differed only due to floating point rounding, e.g. `0.1, 0.2, 0.3` and `0.3, 0.2, 0.1`, with an error reporting that the sums were different. The sums are now compared with a tolerance. This bug was present since the function was added in 0.10.13.
- `igraph_preference_game()` with `fixed_sizes=true` accepted non-integer group sizes in `type_dist` as long as they added up to the vertex count, and truncated them. Some vertices then had no type, received an arbitrary value in `node_type_vec` and no edges. This could happen with sizes computed as proportions of the vertex count, e.g. `0.29 * 100`, which is `28.999999999999996`. Non-integer group sizes are now rejected with an error.
- `igraph_read_graph_graphdb()` silently added extra vertices when a file contained vertex IDs larger than its declared vertex count. Such files are now rejected with an error. Thanks to Kaixuan Li @MarkLee131 for the fix (PR #2908)!
- `igraph_read_graph_dl()` silently accepted full-matrix DL files in which a row had too few or too many entries, rows were missing, or row labels did not match the column labels, and returned a graph with misplaced or missing edges. Such files are now rejected with an error.
- `igraph_read_graph_dl()` silently ignored the rest of the file after certain invalid characters, such as a null byte. Such files are now rejected with an error.
- `igraph_read_graph_pajek()` did not warn about an invalid edge in a two-mode (bipartite) Pajek file when the edge connected the first vertex of the second mode to another vertex of the second mode.
- `igraph_triangular_lattice()` and `igraph_hexagonal_lattice()` returned the null graph instead of an error when the `dims` vector had a length other than 1, 2 or 3 but contained a zero.
- `igraph_triangular_lattice()` and `igraph_hexagonal_lattice()` did not detect integer overflow in their calculations for some hexagon-shaped lattices of huge size. These now give an `IGRAPH_EOVERFLOW` error.
- `igraph_square_lattice()` now rejects a negative `nei`. Previously, negative values were treated as 1.
- `igraph_community_spinglass_single()` failed to reject an invalid vertex ID equal to the vertex count.
- `igraph_bipartite_projection()`, `igraph_community_spinglass_single()`, `igraph_dfs()`, `igraph_fundamental_cycles()`, `igraph_layout_star()`, `igraph_pseudo_diameter()`, `igraph_random_walk()`, `igraph_st_vertex_connectivity()`, `igraph_star()` and `igraph_wheel()` now return `IGRAPH_EINVVID` instead of `IGRAPH_EINVAL` when validating invalid scalar vertex IDs. Conversely, `igraph_star()` and `igraph_wheel()` now return `IGRAPH_EINVAL` instead of `IGRAPH_EINVVID` for an invalid vertex count.
- `igraph_adjlist_init()` and `igraph_lazy_adjlist_init()` now validate their `loops` argument.
- `igraph_mincut()` did not report errors for directed graphs when `partition`, `partition2` or `cut` was requested. For example, a capacity vector of the wrong length was not rejected, and the function returned without computing a result.
- The maximum flow and minimum cut functions, as well as `igraph_gomory_hu_tree()`, now reject negative and NaN capacities instead of returning incorrect results. For undirected graphs, `igraph_maxflow()` and the functions based on it also did not check the length of the capacity vector, and read out of bounds when it was too short.
- `igraph_vector_binsearch_slice()` and its variants for other vector types, `igraph_cattribute_has_attr()` and `igraph_attribute_record_size()` tried to report errors, but they cannot return an error code, so the error code was returned as their result. With a non-aborting error handler, an invalid slice made `igraph_vector_binsearch_slice()` return `true` without setting `pos`. Invalid slice bounds and invalid attribute types are now fatal errors. An empty slice (`start` equal to `end`) is now valid: the function returns `false` and sets `pos` to `start` (#3030).
- `igraph_sparsemat_max()`, `igraph_sparsemat_min()`, `igraph_sparsemat_count_nonzero()` and `igraph_sparsemat_count_nonzerotol()` returned an error code as their result when they failed to sum duplicate entries, which happens with a matrix that is not in column-compressed format or when out of memory. This is now a fatal error. The documentation already required column-compressed input (#3030).
- `igraph_layout_drl()` and `igraph_layout_drl_3d()` now report an error when the matrix of starting coordinates has the wrong size, instead of using uninitialized or misplaced values, and when starting coordinates are outside of the range supported by the algorithm, or are NaN. Coordinates must be between -2000 and 2000 in 2D, and between -100 and 100 in 3D.
- `igraph_layout_reingold_tilford()` and `igraph_layout_reingold_tilford_circular()` did not reject all invalid vertex IDs in `roots` when several roots were given, and could return a meaningless layout. Negative `rootlevel` values could cause an out-of-bounds write and a crash. Both are now rejected with an error.

#### Build system and portability

- igraph's build system no longer selects BLAS and LAPACK libraries that use 64-bit integers (ILP64), such as `openblas64`, `flexiblas64` or the ILP64 interface of Intel MKL, when `BLA_VENDOR` is used with CMake 3.22 or later. igraph does not support these libraries, and linking to them caused crashes or incorrect results. Setting `BLA_SIZEOF_INTEGER` to a value other than 4 is now an error. The documentation now states that BLAS, LAPACK and ARPACK must use 32-bit integers.
- When CMake found libxml2 through some of libxml2's own CMake package files instead of CMake's `FindLibXml2` module, which can happen with `CMAKE_FIND_PACKAGE_PREFER_CONFIG=ON`, igraph was built without GraphML support even though the configuration summary reported it as enabled.
- With the default `IGRAPH_GRAPHML_SUPPORT=AUTO`, GraphML support was turned off when CMake could only use libxml2's own CMake package, as with vcpkg, and that package came from a CMake build of libxml2 2.9.11 to 2.12.9 or 2.13.0 to 2.13.5. These packages accept only a request for their exact version, so igraph no longer passes a minimum libxml2 version to `find_package()`. The default lookup through CMake's `FindLibXml2` module was not affected.
- Fixed compatibility with some Linux distros that include a patched version of libxml2 2.9.x that changed the `xmlEntity` struct layout. Notably, RHEL 8 and derivatives, as well as Ubuntu 22.04 and 24.04 LTS are affected when recent security patches are applied. See issues #2698 and #2931.
- igraph no longer defines the `_POSIX_C_SOURCE` feature test macro when building. It hid system interfaces that C and C++ standard library headers rely on, which broke the build on FreeBSD, OpenBSD, and on Solaris with GCC when warnings are treated as errors. Packagers no longer need to patch this out. On MinGW, `__USE_MINGW_ANSI_STDIO` is now defined explicitly, as `_POSIX_C_SOURCE` used to enable it implicitly.
- When igraph was built with an external plfit library, it was compiled against the headers of the vendored plfit copy, but linked to the external library. igraph now uses the headers of the plfit library that it links to.
- The include directories of external dependencies (libxml2, GLPK, GMP, plfit) are now passed to the compiler as system include directories. As a result, compilers no longer report most warnings from these headers.
- igraph's public headers included the C standard headers `<inttypes.h>`, `<math.h>`, `<stdbool.h>`, `<stddef.h>`, `<stdint.h>` and `<stdio.h>` inside the `IGRAPH_BEGIN_C_DECLS` / `IGRAPH_END_C_DECLS` section, which expands to an `extern "C"` block when compiled as C++. The C++ standard does not allow this, although common standard libraries tolerate it. These headers are now included before `IGRAPH_BEGIN_C_DECLS`.
- Building igraph's tests with the Makefiles generator and CMake 4.5 or later produced a warning for each test, because igraph's test names contain `:`. igraph now turns off CMake's test preparation targets, which cause these warnings.

#### Other fixes

- The crossing minimisation step of `igraph_layout_sugiyama()` moved vertices without neighbours in the adjacent layer to an arbitrary position within their layer, instead of keeping them in place. This could result in more edge crossings than necessary. Layouts of many graphs differ from those of earlier versions.
- `igraph_layout_sugiyama()` now keeps edges short when it assigns vertices to layers automatically. Previously, vertices of directed graphs were often placed further from their neighbours than necessary, so that edges spanned more layers than needed. For example, in a graph with edges `0 -> 1 -> 2 -> 3` and `4 -> 3`, vertex 4 was placed three layers away from vertex 3 instead of directly next to it. Only graphs with at most 1000 vertices are affected, and only when igraph is built with GLPK support. Layouts of many graphs differ from those of earlier versions.
- `igraph_layout_reingold_tilford()` and `igraph_layout_reingold_tilford_circular()` could take exponential time and memory on graphs with many shortest paths between the same vertices, such as square grids. For example, a 20 by 20 grid could take over 20 seconds.
- `igraph_community_leading_eigenvector()`, `igraph_hub_and_authority_scores()`, `igraph_eigenvector_centrality()` and other functions using `igraph_arpack_rssolve()` could fail with an ARPACK error, such as "No shifts could be applied" or "No eigenvalues to sufficient accuracy", on small graphs whose largest eigenvalue is repeated. This happened depending on the random seed, for example for the leading eigenvector method on two disjoint copies of a complete graph, or for hub scores of a perfect matching on 6 vertices. When `ncv` is not set, `igraph_arpack_rssolve()` now uses `ncv = min(n, max(2 nev + 1, 20))`, like SciPy and Arpack.jl.
- The warning that `igraph_eigenvector_centrality()` issues for directed acyclic graphs now correctly states that source vertices, not sink vertices, have a centrality of 1 when using `mode=IGRAPH_IN`. The returned centralities were already correct.
- `igraph_read_graph_dl()` now reads many DL files that it previously rejected with a parse error, including several widely used social network datasets.
- `igraph_read_graph_dl()` now accepts numbers as embedded vertex labels in edge lists and node lists. Previously, such files were rejected with a parse error.
- `igraph_read_graph_gml()`, `igraph_read_graph_pajek()` and `igraph_read_graph_dl()` now accept numbers with no digits before or after the decimal point, such as `.5`, `2.` or `1.E-07`. Previously, such files were usually rejected with a parse error. This affected GML files written by NetworkX, which uses the last form for some very small or large values. Some Pajek files with such numbers were not rejected, but read incorrectly: vertex coordinates could end up in other attributes without a warning, and a matrix row starting with such a number caused the rest of the file to be ignored, with a misleading warning about an empty line.
- `igraph_read_graph_graphml()` now ignores attributes whose type is not defined by the GraphML standard, and issues a warning that names the attribute. Previously, files with such attributes were rejected. There are many such files in the popular [Netzschleuder](https://networks.skewed.de) network repository.
- `igraph_read_graph_graphml()` issues a warning again when it ignores an attribute that has no type. Since igraph 1.0.0, such attributes were ignored silently.
- `igraph_read_graph_graphml()` can now read any graph from a GraphML file that contains several, as selected by its `index` parameter. Previously, only the first graph could be read, and any `index` greater than zero resulted in an error.
- `igraph_read_graph_graphml()` took time quadratic in the number of vertices or edges that have attribute values, because it grew each attribute record, and the list of edge IDs, by one element at a time. With glibc's allocator this was barely noticeable, but with allocators that copy memory on every reallocation, such as AddressSanitizer's, reading large files was very slow.
- `igraph_read_graph_graphml()` took time quadratic in the number of `<key>` elements, because each new attribute name was checked for duplicates by scanning all previously seen names for the same target, and the C attribute handler likewise scanned the attribute list for every attribute added in bulk. Attribute names are now indexed in a trie in both places, like GraphML attribute IDs already were.
- `igraph_write_graph_dot()` wrote some string attribute values, as well as numeric `-Inf` values, without the quotes required by the DOT format. Graphviz rejected such files with a syntax error. Affected strings included IP addresses and other strings with more than one dot (e.g. `192.168.0.1`), and strings that start with `-` but are not numbers (e.g. `-` or `-abc`).
- `igraph_write_graph_dot()` now warns only once per attribute, instead of once per vertex or edge, when it converts boolean attributes to numbers or ignores attributes of unsupported types. The warnings now name the attribute.
- `igraph_write_graph_gml()` did not encode `"` and `&` characters in the `creator` string, which could produce GML files that igraph and other programs cannot read.
- The warning of `igraph_write_graph_gml()` about non-integer `id` values now prints the value with full precision. Previously, values close to an integer, such as `1.0000000000000002`, were shown rounded, e.g. as `1`.
- `igraph_famous()` and `igraph_write_graph_dot()` compared strings case-insensitively in a way that depended on the current locale. In a Turkish locale, where uppercase `I` does not match lowercase `i`, `igraph_famous()` rejected graph names written with a capital `I`, such as `"Icosahedron"`, and `igraph_write_graph_dot()` wrote keywords such as `DIGRAPH` without quotes, producing files that Graphviz could not read. These comparisons are now independent of the locale.
- `igraph_lapack_dsyevr()` incorrectly reported an internal failure in the `dsyevr` LAPACK routine as an invalid argument error. The issued error message now separates invalid argument errors from internal errors.
- `igraph_correlated_pair_game()` leaked the first graph when generating the second one failed, e.g. for an invalid `corr`.
- `igraph_eccentricity()` leaked memory when called with weights and with a vertex selector created by `igraph_vs_adj()` or `igraph_vs_nonadj()`.
- `igraph_empty()` and `igraph_empty_attrs()` leaked the attribute storage of the graph when they failed while an attribute handler was installed, e.g. when the requested number of vertices was too large. Thanks to Haoran Ding @haoran-ding for reporting the issue and the fix (#3133)!
- Several functions leaked the result graph when they failed after creating it, typically when running out of memory: `igraph_complementer()`, `igraph_degree_sequence_game()` with `IGRAPH_DEGSEQ_FAST_HEUR_SIMPLE`, `igraph_difference()`, `igraph_dominator_tree()`, `igraph_full_multipartite()`, `igraph_gomory_hu_tree()`, `igraph_graph_power()`, `igraph_join()`, `igraph_lcf()`, `igraph_nearest_neighbor_graph()`, `igraph_square_lattice()` and `igraph_static_fitness_game()`. `igraph_cohesive_blocks()` could leak a small amount of memory on the same condition. Functions that copy attributes could also leak memory when copying an attribute failed.
- Several functions leaked memory when encountering out-of-memory conditions: `igraph_citing_cited_type_game()`, `igraph_community_multilevel()`, `igraph_erdos_renyi_game_gnm()`, `igraph_erdos_renyi_game_gnp()`, `igraph_is_graphical()` for directed simple graphs, `igraph_simplify_and_colorize()`, `igraph_subgraph_from_edges()` with `delete_vertices=true` and `igraph_tree_from_parent_vector()`. `igraph_community_fastgreedy()` also leaked memory when interrupted.
- `igraph_sparsemat_dropzeros()` reported a failure when no nonzero entries remained, and did not report an error for matrices in triplet format.
- `igraph_vector_bool_permute()` and `igraph_vector_complex_permute()` were declared in the public headers, but were missing from the library, so programs using them failed to link. The bug was present since the functions were added in 0.10.0.

### Other

- Documentation improvements.
- Proofread the documentation and error/warning message texts, correcting spelling, grammar, and formatting, using AI assistance.
- nanoflann was updated to a development version following 2.1.1 (commit 0756985).
- nanoflann is now configured not to link against the threads library, which eliminates linking issues on some platforms. igraph does not use nanoflann's multiprocessing features, so the threads library was not needed for this purpose.
- Performance improvement for `igraph_count_reachable()`. Thanks to Jonathan Berg @jberg5 for contributing this in #2926!
- Performance improvement for `igraph_simple_cycles()` and `igraph_simple_cycles_callback()` on large graphs where the search starts from many vertices, such as sparse graphs or graphs with many small cycles. The bookkeeping done for each start vertex no longer scales with the size of the whole graph (PR #2947).
- `igraph_has_multiple()` is now faster on graphs without multi-edges, typically by 5 to 15 times on sparse undirected graphs and 2 to 4 times on sparse directed graphs. This reduces the overhead of `igraph_isomorphic()`, `igraph_community_fastgreedy()`, `igraph_trussness()`, `igraph_transitivity_barrat()` and `igraph_diversity()`, which call it.
- `igraph_count_multiple()`, `igraph_is_multiple()` and `igraph_count_multiple_1()` are much faster on graphs with high-degree vertices. Checking all edges with `igraph_ess_all(IGRAPH_EDGEORDER_ID)` now takes linear time. Previously, it could take time quadratic in the number of edges, e.g. for star graphs. On graphs without high-degree vertices, it is typically more than 10 times faster.
- `igraph_has_mutual()` is now 10 times faster or more on graphs without mutual edges, and no longer needs temporary memory. On graphs that do have mutual edges, the running time still depends on how early one is found.
- `igraph_is_mutual()` is now much faster in most cases. Checking all edges with `igraph_ess_all(IGRAPH_EDGEORDER_ID)` takes linear time and is typically 3 to 20 times faster. With other edge selectors, the running time no longer depends on the number of vertices, so checking a few edges of a large graph is nearly instantaneous. However, checking many edges of a dense graph this way can be about 2 times slower than before.
- `igraph_is_simple()` now stops at the first self-loop or multi-edge it finds. On sparse graphs that are simple, it is typically 4 to 10 times faster. The exception is directed graphs when edge directions are considered, where it is at most about 2 times faster, and up to 1.5 times slower on complete graphs. Many functions call it to verify their input.
- `igraph_distances_floyd_warshall()` with the `IGRAPH_FLOYD_WARSHALL_ORIGINAL` method and `igraph_widest_path_widths_floyd_warshall()` are about two to three times as fast. With some compilers, such as GCC, the largest speedup is achieved only at the highest optimization level (`-O3`).
- Weighted betweenness calculations are now faster on large graphs when using a small cutoff, or when the graph has many small components.
- Weighted closeness and harmonic centrality calculations are now faster on large graphs when using a small cutoff, or when the graph has many small components.
- `igraph_vertex_connectivity()` and `igraph_cohesion()` are much faster. The speedup is largest for sparse graphs, often a hundredfold or more with only a few hundred vertices, and small for very dense ones. `igraph_minimum_size_separators()` also benefits from this.
- `igraph_maximal_cliques()` and related functions, as well as `igraph_clique_number()` and `igraph_largest_cliques()`, are much faster on large sparse graphs, e.g. about 20 times on a random graph with 200,000 vertices and a mean degree of 10. Previously, they incurred an overhead that was quadratic in the number of vertices, regardless of the number of edges or cliques.
- `igraph_matrix_is_symmetric()` is now about 1.7 to 3 times faster on large matrices (a thousand rows or more), depending on the CPU and compiler, and up to 6 times faster when the size is a power of two. This was achieved through cache blocking. Performance on small matrices is unchanged. This also speeds up `igraph_adjacency()` with `IGRAPH_ADJ_UNDIRECTED`.
- `igraph_adjacency()` with `IGRAPH_ADJ_UNDIRECTED` is now about 1.3 times faster on large matrices (a few thousand rows), on top of the speedup from the improved `igraph_matrix_is_symmetric()`. This was achieved by reading only the lower triangle of the matrix, which is contiguous in memory, once the matrix is known to be symmetric.
- `igraph_sparse_adjacency()` and `igraph_sparse_weighted_adjacency()` now run in linear time in the `IGRAPH_ADJ_MAX`, `IGRAPH_ADJ_MIN`, `IGRAPH_ADJ_PLUS` and `IGRAPH_ADJ_UNDIRECTED` modes. Previously, they could take time quadratic in the number of vertices, e.g. for star graphs.
- `igraph_power_law_fit()` is now faster on small discrete data sets, typically by 1.5 to 5 times with around a thousand data points. The vendored plfit library no longer uses `long double`, whose precision differs between platforms.
- `igraph_community_multilevel()` is now faster, typically by 2 to 4 times on sparse graphs, and more on dense ones.
- `igraph_layout_kamada_kawai()` and `igraph_layout_kamada_kawai_3d()` are now up to 2 times faster on large graphs (a few thousand vertices), and use a third of the memory. This was achieved by accessing the distance matrix in the order it is stored in memory and by not storing two auxiliary matrices. Vectorization makes them about 25-30% faster still, but with some compilers, such as GCC, only at the highest optimization level (`-O3`). For non-integer edge weights, the specific layout produced may differ from that of earlier versions.
- `igraph_layout_sugiyama()` is much faster on graphs with many weakly connected components. Previously, it could take time quadratic in the number of vertices, e.g. for graphs with many isolated vertices, especially when these were placed in different layers.
- `igraph_layout_drl()` and `igraph_layout_drl_3d()` need much less memory when igraph is built with libstdc++, as is usual on Linux: about 35 MB instead of 640 MB for small graphs. They are also several times faster on small graphs (#1176).
- Building the edge index of a graph is faster and needs less temporary memory. This speeds up `igraph_create()` and `igraph_add_edges()` typically by 1.2 to 2.5 times, and `igraph_delete_edges()` and `igraph_delete_vertices()` typically by 1.5 to 3 times. Graph generators and functions that build new graphs, such as `igraph_induced_subgraph()`, benefit as well. The resulting graphs are unchanged.
- Creating an edge iterator in `IGRAPH_EDGEORDER_FROM` or `IGRAPH_EDGEORDER_TO` order, i.e. from `igraph_es_all()` or `igraph_ess_all()`, is now much faster and does not need additional memory. This makes `igraph_simplify()` about 5 to 15% faster on large graphs. Note for C programmers: as before, iterators must not be used after the graph has been modified or destroyed, but doing so with these edge orders may now cause a crash.
- `igraph_minimum_spanning_tree()` with weights is now faster on large sparse graphs when using Kruskal's algorithm, which is the default, e.g. by 3 to 4 times on graphs with a million vertices and a few million edges.
- `igraph_girth()` is now much faster on large graphs that have short cycles but no triangles, such as bipartite graphs, square and hexagonal lattices, and hypercubes. Thanks to Jonathan Berg @jberg5 for contributing this in #3003!
- `igraph_girth()` now takes linear time on all graphs without cycles, as documented. Previously, it could take time quadratic in the number of vertices when such a graph was not connected.
- `igraph_girth()` is now much faster on many graphs that have only long cycles, such as subdivisions of small graphs, or that have vertices of very high degree but no triangles. When there are several shortest cycles, it may return a different one than before.
- The build system now uses the behaviour of CMake policies up to CMake 4.5.
- Shared-library builds with GCC on ELF platforms (e.g. Linux) now use `-fno-semantic-interposition`. This lets GCC inline igraph's exported functions and call them directly within the library, instead of through the PLT. With link-time optimization (`-DIGRAPH_ENABLE_LTO=ON`), typical speedups in benchmarks were around 10%, ranging from none to about 2x. They are largest for functions that make many calls to small igraph functions. Note that with `-fno-semantic-interposition`, calls to igraph functions from within the library may bypass `LD_PRELOAD` wrappers.
- With MSVC, bitset operations that search for set bits, such as `igraph_bitset_countl_zero()` and `igraph_bitset_countr_zero()`, now use the `_BitScanForward` and `_BitScanReverse` intrinsics. Due to misnamed configuration macros, slow fallback implementations were used instead since bitsets were added in 0.10.12. `igraph_bitset_popcount()` now uses a faster, branch-free fallback implementation with MSVC. MSVC's `__popcnt` intrinsics are used only when the target is known to support them: x86 and x64 with AVX (`/arch:AVX` or higher), as they require a CPU with the POPCNT instruction, and ARM64/ARM64EC with Visual Studio 2022 17.11 or later. clang-cl now uses the same compiler builtins as GCC and Clang.
- In prior versions of igraph that used CMake as the build system, warning options were not passed to GCC correctly. This is now corrected, and several strict warnings are now in use with GCC. If you encounter build failures with GCC due to these warning options, please open an issue and report this along with your GCC version. You can set `-DIGRAPH_WARNINGS_AS_ERRORS=OFF` on the `cmake` command line to avoid treating warnings as errors and allow the build to succeed.

## [1.0.1]

### Fixed

- Eliminated references to `exit()` from the igraph shared library. These were accidentally introduced into igraph 1.0.0 through Qhull and Infomap.
- Eliminated references to `std::cout` from the igraph shared library, as required by CRAN.
- Fixed a bug in `igraph_hub_and_authority_scores()` that printed a warning about zero entries in the result even when the number of zeros was below the threshold used in the corresponding checks.
- Fixed compilation and tests when Infomap support is disabled.
- Fixed rare compilation issues on some Apple systems with some non-standard compilers due to incompatibilities between defining the `_POSIX_C_SOURCE` feature test macro and standard C++ headers. Now `_DARWIN_C_SOURCE` is defined when compiling igraph on Apple systems.
- Fixed inconsistent libf2c prototypes for `s_copy()` and `s_cat()`. This restores compatibility with emscripten.

### Other

- Documentation improvements.
- nanoflann was updated to version 1.9.0

## [1.0.0]

Nearly twenty years after the first igraph release, igraph 1.0 has finally arrived. This release focuses on providing a stable and more consistent interface that users and downstream maintainers can rely on with confidence, as well as adding new features that required API-breaking changes. There is now an official versioning policy, see [`VERSIONING.md`](VERSIONING.md).

### Highlights

- A more consistent and more predictable API.
- Explicit versioning policy.
- Several random graph generators, including the Erdős-Rényi generators, can now produce graphs with multi-edges.
- Several functions that can generate a large number of results (cliques, cycles, etc.) now have a feature to limit the number of returned results, or to return a single result only.
- Functionality for generating several kinds of spatial networks.

### Breaking changes

This section lists API-breaking changes in this version, and provides guidance on adapting code written for igraph 0.10.x.

#### General changes

- igraph now requires a C++ compiler that supports the C++14 standard.
- `igraph_setup()` is now recommended to be called before using the library. This function may gain essential functions in the future. See the "Added" section below for details.
- `igraph_integer_t` was renamed to `igraph_int_t`, but `igraph_integer_t` is kept as an alias and it will remain available for at least the next major version. Library headers and source code use `igraph_int_t` from now on.
- `igraph_rng_set_default()` now returns a pointer to the previous default RNG. Furthermore, this function now only stores a pointer to the `igraph_rng_t` struct passed to it, instead of copying the struct. Thus the `igraph_rng_t` object must continue to exist for as long as it is used as the default RNG.
- Interruption handlers do not take a `void *` argument anymore; this is relevant to maintainers of higher-level interfaces only.
- Interruption handlers now return an `igraph_bool_t` instead of an `igraph_error_t`; the returned value must be true if the calculation has to be interrupted and false otherwise.
- `igraph_status()`, `igraph_statusf()` and their macro versions (`IGRAPH_STATUS()` and `IGRAPH_STATUSF()`) do not convert error codes to `IGRAPH_INTERRUPTED` any more. Any error code returned from the status handler function is forwarded intact to the caller. If you want to trigger the interruption of the current calculation from the status handler without reporting an error, report `IGRAPH_INTERRUPTED` explicitly. It is the responsibility of higher-level interfaces to handle this error code appropriately.
- The `RNG_BEGIN()` and `RNG_END()` macros were removed. You are now responsible for seeding the RNG before using any igraph function that may use random numbers by calling `igraph_rng_seed(igraph_rng_default(), ...)`, or by simply ensuring that `igraph_setup()` was called before the first use of the library.
- Projects that depend on igraph must only include the `<igraph.h>` header. While an igraph installation includes several sub-headers, these are for organizational purposes only, and their contents may change without notice. Only `#include <igraph.h>` is supported.

#### Error codes

- The `IGRAPH_EINVEVECTOR` error code was removed; `igraph_create()` and `igraph_add_edges()` that used to return this error code for invalid edge vectors will now return `IGRAPH_EINVAL` instead.
- The `IGRAPH_NONSQUARE` error code was removed; functions that used this error code now return `IGRAPH_EINVAL` instead when encountering a non-square matrix.
- The `IGRAPH_EGLP` error code and all other GLP-specific error codes (starting with `IGRAPH_GLP_`) were removed; functions that used this error code now return `IGRAPH_FAILURE` instead, providing more details in the message associated to the error code.
- The `IGRAPH_ELAPACK` error code was removed; functions that used this error code now return `IGRAPH_FAILURE` instead, providing more details in the message associated to the error code.
- The `IGRAPH_CPUTIME` error code was removed in favour of the interruption mechanism built into igraph.
- The unused `IGRAPH_EDIVZERO` and `IGRAPH_EATTRIBUTES` error codes were removed with no replacement.
- The deprecated error code `IGRAPH_ENEGLOOP` was removed. Use `IGRAPH_ENEGCYCLE` instead. The underlying numerical value is the same as it was for `IGRAPH_ENEGLOOP`.
- ARPACK-specific error codes (starting with `IGRAPH_ARPACK_...`) were replaced with a single `IGRAPH_EARPACK` error code. Details about the underlying ARPACK failure are provided in the error message.
- A new error code called `IGRAPH_EINVEID` was added for cases when an invalid edge ID was encountered in an edge ID vector.

#### Core data structures

- `igraph_strvector_push_back_len()` now takes a length parameter of `size_t` instead of `igraph_int_t`.
- `igraph_strvector_print()` no longer takes a file parameter. Use `igraph_strvector_fprint()` to print to a file.
- `igraph_vector_reverse()` no longer returns an error code.
- `igraph_vector_shuffle()` no longer returns an error code.
- `igraph_vector_swap()` and `igraph_matrix_swap()` no longer return an error code.
- `igraph_vector_list_swap()` and `igraph_graph_list_swap()` no longer return an error code.
- `igraph_vector_swap_elements()` no longer returns an error code.
- `igraph_vector_list_swap_elements()` and `igraph_graph_list_swap_elements()` no longer return an error code.
- `igraph_matrix_copy_to()` gained an `igraph_matrix_storage_t storage` parameter that specifies whether the data should be written in column-major or row-major format.
- `igraph_vector_view()`, `igraph_matrix_view()`, `igraph_matrix_view_from_vector()`, and `igraph_vector_ptr_view()` now return their result as a return value instead of an output parameter. This allows assigning the value to a `const` variable without triggering warnings with modern compilers.

#### Attribute handling

- `igraph_attribute_handler_t` members that formerly took an untyped `igraph_vector_ptr_t` argument are now taking a typed `igraph_attribute_record_list_t` argument instead.
- The deprecated `IGRAPH_ATTRIBUTE_DEFAULT` value of the `igraph_attribute_type_t` enum was removed.
- The `gettype` member of `igraph_attribute_table_t` was renamed to `get_type` for consistency with the naming scheme of other struct members.
- Attribute table members that retrieve graph, vertex or edge attributes must not clear the incoming result vector any more; results must be appended to the end of the provided result vector instead.
- The `value` member of `igraph_attribute_record_t` is now a union that can be used to formally treat the associated pointer as an `igraph_vector_t *`, `igraph_strvector_t *` or `igraph_vector_bool_t *`.

#### Core graph manipulation

- `igraph_delete_vertices_map()` (formerly called `igraph_delete_vertices_idx()`) and `igraph_induced_subgraph_map()` now use `-1` to represent unmapped vertices in the returned forward mapping vector and they do not offset vertex indices by 1 any more. Note that the inverse map always behaved this way, this change makes the two mappings consistent.
- `igraph_edges()` gained a new `igraph_bool_t bycol` argument that determines the order in which the edges are returned. `bycol = false` reproduces the existing behaviour, while `bycol = true` returns the edges suitable for a matrix stored in column-wise order.
- `igraph_neighbors()` and `igraph_vs_adj()` gained two extra arguments, `igraph_loops_t loops` and `igraph_bool_t multiple` to specify what to do with loop and multiple edges. This makes their interfaces consistent with `igraph_adjlist_init()`. Use `loops = IGRAPH_LOOPS_TWICE` and `multiple = true` to reproduce the previous behavior.
- `igraph_incident()` and `igraph_es_incident()` gained an extra `igraph_loops_t loops` argument to specify what to do with loop edges. This makes their interfaces consistent with `igraph_inclist_init()`. Use `loops = IGRAPH_LOOPS_TWICE` to reproduce the previous behavior.
- The `igraph_multiple_t` enum type was removed from the public API as it was essentially a Boolean. The symbolic constants `IGRAPH_MULTIPLE` (same as `true`) and `IGRAPH_NO_MULTIPLE` (same as `false`) were kept to improve readability of code written directly in C.

#### Basic graph properties

- `igraph_density()` now takes an optional `weights` parameter.
- `igraph_is_simple()` gained an extra `igraph_bool_t` argument that decides whether edge directions should be considered. Directed graphs with a mutual edge pair are treated as non-simple if this argument is set to `IGRAPH_UNDIRECTED` (which treats the graph as if it was undirected).
- The type of the `loops` argument of `igraph_adjlist_init_complementer()`, `igraph_centralization_degree()`, `igraph_centralization_degree_tmax()`, `igraph_degree()`, `igraph_maxdegree()`, `igraph_sort_vertex_ids_by_degree()` and `igraph_strength()` was changed to `igraph_loops_t` from `igraph_bool_t`, allowing finer-grained control about how loop edges are treated. Pass `IGRAPH_LOOPS_TWICE` and `IGRAPH_NO_LOOPS` to reproduce the previous behaviour of `true` and `false`.
- `igraph_get_biadjacency()` now takes a `weights` parameter, and can optionally create weighted biadjacency matrices.
- `igraph_adjacency()` now treats `IGRAPH_LOOPS_TWICE` as `IGRAPH_LOOPS_ONCE` when the mode is `IGRAPH_ADJ_DIRECTED`, `IGRAPH_ADJ_UPPER` or `IGRAPH_ADJ_LOWER`. For directed graphs, this is for the sake of consistency with the rest of the library where `IGRAPH_LOOPS_TWICE` is considered for undirected graphs only. For the "upper" and "lower" modes, double-counting the diagonal makes no sense because the double-counting artifact appears when you add the _transpose_ of an upper (or lower) diagonal matrix on top of the matrix itself. See Github issue #2501 for more context.

#### Graph generators

- `igraph_barabasi_game()`, `igraph_barabasi_aging_game()`, `igraph_recent_degree_game()` and `igraph_recent_degree_aging_game()` no longer interpret an empty `outseq` vector as a missing out-degree sequence. Pass `NULL` if you don't wish to specify an out-degree sequence.
- `igraph_degree_sequence_game()` no longer interprets an empty in-degree vector as a request for generating undirected graphs. To generate undirected graphs, pass `NULL` for in-degrees.
- `igraph_erdos_renyi_game_gnm()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `igraph_bool_t loops`, and can now uniformly sample not only simple graphs but also multigraphs. It also gained an `edge_labeled` Boolean parameter which controls whether to sample from the set of ordered edge lists (equivalent to `igraph_iea_game()` for multigraphs).
- `igraph_erdos_renyi_game_gnp()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `igraph_bool_t loops`, and can now sample multigraphs from a maximum entropy model with a prescribed _expected_ edge multiplicity. It also gained an `edge_labeled` Boolean parameter which controls whether to sample from the set of ordered edge lists.
- `igraph_bipartite_game_gnm()` gained an `igraph_edge_type_sw_t allowed_edge_types` parameter, and can now uniformly sample not only simple graphs but also multigraphs. It also gained an `edge_labeled` Boolean parameter which controls whether to sample from the set of ordered edge lists (equivalent to `igraph_bipartite_iea_game()` for multigraphs).
- `igraph_bipartite_game_gnp()` gained an `igraph_edge_type_sw_t allowed_edge_types` parameter, and can now sample multigraphs from a maximum entropy model with a prescribed _expected_ edge multiplicity. It also gained an `edge_labeled` Boolean parameter which controls whether to sample from the set of ordered edge lists.
- `igraph_lcf()` was renamed to `igraph_lcf_small()` and `igraph_lcf_vector()` was renamed to `igraph_lcf()`. Now `igraph_lcf()` takes shifts as a vector input, while `igraph_lcf_small()` accepts a shorthand notation where shifts are given as a variable number of function arguments.
- `igraph_sbm_game()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `igraph_bool_t loops` and now supports generating graphs with multi-edges. The parameter determining the total number of vertices (`n`) was removed as it was redundant.
- `igraph_rewire_edges()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `loops` and `multiple`.
- `igraph_rewire()` now takes an `igraph_edge_type_sw_t allowed_edge_types` parameter to specify whether to create self-loops. The `igraph_rewiring_t` enum type was removed. Instead of the old `IGRAPH_REWIRING_SIMPLE`, use `IGRAPH_SIMPLE_SW`. Instead of the old `IGRAPH_REWIRING_SIMPLE_LOOPS`, use `IGRAPH_LOOPS_SW`.
- `igraph_rewire()` now takes an optional `igraph_rewiring_stats_t *` output argument. You can pass the appropriate struct there to find out the number of successful swaps during the rewiring operation.
- `igraph_watts_strogatz_game()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `loops` and `multiple`.
- `igraph_static_fitness_game()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `loops` and `multiple`.
- `igraph_static_power_law_game()` uses an `igraph_edge_type_sw_t allowed_edge_types` parameter instead of `loops` and `multiple`.
- `igraph_correlated_game()` now takes the graph being constructed as the _first_ argument to remain consistent with other graph constructors. Earlier versions used to take the original graph as the first argument.
- The semantics of the `permutation` argument of `igraph_correlated_game()` and `igraph_correlated_pair_game()` has changed: the i-th element of the vector now contains the index of the _original_ vertex that will be mapped to the i-th vertex in the new graph. This is consistent with how `igraph_permute_vertices()` operates (which has also changed in igraph 1.0).

#### Paths and cycles

- `igraph_distances()`, `igraph_distances_cutoff()`, `igraph_get_shortest_path()`, `igraph_get_shortest_paths()` and `igraph_get_all_shortest_paths()` gained a `weights` argument. The functions now automatically select the appropriate implementation (unweighted, Dijkstra, Bellman-Ford or Johnson) algorithm based on whether weights are present and whether there are negative weights or not. You can still call the individual methods by their more specific names.
- `igraph_distances_johnson()` now takes an `igraph_neimode_t mode` parameter to determine in which direction paths should be followed.
- The weighted variants of `igraph_diameter()`, `igraph_pseudo_diameter()`, `igraph_radius()`, `igraph_graph_center()`, `igraph_eccentricity()` and `igraph_average_path_length()` were merged into the undirected ones by adding a new argument named `weights` in the second position.
- The `weights` parameter of `igraph_average_path_length()`, `igraph_global_efficiency()`, `igraph_local_efficiency()` and `igraph_average_local_efficiency()` was moved to the second position, after the `graph` itself, for consistency with other functions.
- `igraph_get_all_simple_paths()` returns its results in an integer vector list (`igraph_vector_int_list_t`) instead of a single integer vector.
- `igraph_get_all_simple_paths()` now has an additional parameter that allows restricting paths by minimum length as well, and its `mode` parameter was moved to before the path length limit parameters.
- `igraph_get_all_simple_paths()` gained a `max_results` parameter to limit the number of returned results. Pass `1` to return a single result, or `IGRAPH_UNLIMITED` to return all results.
- `igraph_simple_cycles()` gained a `max_results` parameter to limit the number of returned results. Pass `1` to return a single result, or `IGRAPH_UNLIMITED` to return all results.

#### Community detection

- `igraph_community_edge_betweenness()` now takes both a `weights` and a `lengths` parameter. Edge weights (interpreted as connection strengths) are used to divide betweenness scores before selecting them for removal as well as for the modularity computation. Edge lengths are used for defining shortest path lengths during the betweenness computation. This fixes issues #2229 and #1040.
- `igraph_community_infomap()` now supports regularization and gained the `is_regularized` and `regularization_strength` parameters.
- `igraph_community_label_propagation()` gained the `igraph_lpa_variant_t lpa_variant` parameter to allow specification of label propagation algorithm (LPA) variants. A new fast label propagation variant was added. Set `lpa_variant=DOMINANCE` to select the algorithm used up to igraph 0.10.
- `igraph_community_leiden()` now takes two `vertex_out_weights` and `vertex_in_weights` parameters in order to support directed graphs, instead of the previous single `node_weights` parameter. To obtain the old behavior for undirected graphs, pass the vertex weights as `vertex_out_weights` and set `vertex_in_weights` to `NULL`.
- The `history` parameter of `igraph_community_leading_eigenvector()` is now a pointer to an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_community_optimal_modularity()` now takes a `resolution` parameter and its `weight` parameter was moved to the second place.
- `igraph_community_spinglass_single()` now uses `igraph_real_t` for its `inner_links` and `outer_links` output parameters, as these return not simply edge counts, but the sum of the weights of some edges.

#### Isomorphism functions and permutations

- `igraph_count_automorphisms()` has been renamed to `igraph_count_automorphisms_bliss()` because it has a BLISS-specific interface. A new `igraph_count_automorphisms()` function was added with a simplified interface that does not depend on BLISS.
- `igraph_automorphism_group()` has been renamed to `igraph_automorphism_group_bliss()` because it has a BLISS-specific interface. A new `igraph_automorphism_group()` function was added with a simplified interface that does not depend on BLISS.
- `igraph_canonical_permutation()` has been renamed to `igraph_canonical_permutation_bliss()` because it has a BLISS-specific interface. A new `igraph_canonical_permutation()` function was added with a simplified interface that does not depend on BLISS.
- `igraph_subisomorphic_lad()` does not have a CPU time limit parameter any more. If you wish to stop the calculation from another thread or a higher level interface, use igraph's interruption mechanism.
- The semantics of the `igraph_permute_vertices()` permutation argument has changed: the i-th element of the vector now contains the index of the _original_ vertex that will be mapped to the i-th vertex in the new graph. This is now consistent with how other igraph functions treat permutations and vertex index vectors; for instance, you can now pass the result of `igraph_topological_sorting()` directly to `igraph_permute_vertices()` to obtain a new graph where the vertices are sorted topologically.
- As a consequence of the change in the semantics of the `igraph_permute_vertices()` permutation argument, the semantics of the permutations returned from `igraph_canonical_permutation()` and `igraph_canonical_permutation_bliss()` have also been inverted to maintain the invariant that the output of these functions can be fed into `igraph_permute_vertices()` directly.
- `igraph_isoclass_subgraph()` now takes a parameter of type `igraph_vs_t vids` instead of `igraph_vector_int_t vids`. Apply `igraph_vss_vector()` to the vector of vertex IDs to convert it to an `igraph_vs_t`.

#### Centralities

- All betweenness functions got a `normalized` parameter to support normalizing the result by the number of vertex pairs in the graph. At the same time, their parameter ordering was standardized. The following functions are affected: `igraph_betweenness()`, `igraph_betweenness_cutoff()`, `igraph_edge_betweenness()`, `igraph_edge_betweenness_cutoff()`, `igraph_betweenness_subset()`, `igraph_edge_betweenness_subset()`.
- `igraph_edge_betweenness()` and `igraph_edge_betweenness_cutoff()` now have an `eids` parameter to return only a subset of results. This makes their interface consistent with other betweenness functions.
- `igraph_eigenvector_centrality()`, `igraph_centralization_eigenvector_centrality()` and `igraph_centralization_eigenvector_centrality_tmax()` now use a `mode` parameter with possible values `IGRAPH_OUT`, `IGRAPH_IN` or `IGRAPH_ALL` to control how edge directions are considered. Previously they used a boolean `directed` parameter.
- `igraph_eigenvector_centrality()`, `igraph_centralization_eigenvector_centrality()` and `igraph_centralization_eigenvector_centrality_tmax()` no longer have a `scale` parameter. The result is now always scaled so that the largest centrality value is 1.
- `igraph_hub_and_authority_scores()` no longer has a `scale` parameter. The result is now always scaled so that the largest hub and authority scores are each 1.
- `igraph_pagerank()`, `igraph_personalized_pagerank()` and `igraph_personalized_pagerank_vs()` had their parameter ordering standardized.

#### Cliques and independent sets

- `igraph_cliques()`, `igraph_weighed_cliques()`, `igraph_maximal_cliques()`, `igraph_maximal_cliques_file()`, `igraph_maximal_cliques_subset()`, `igraph_independent_sets()` and `igraph_maximal_independent_sets()` received a `max_results` parameter to limit the number of returned results. Pass `1` to return a single result, or `IGRAPH_UNLIMITED` to return all results.
- `igraph_maximal_independent_sets()` received `min_size` and `max_size` parameters that control the range of independent set sizes that are returned.
- `igraph_weighted_cliques()` had its parameter ordering standardized: the `igraph_bool_t maximal` parameter now comes before the `min_weight` / `max_weight` parameters.
- `igraph_maximal_cliques_callback()` had its parameter ordering standardized: the `igraph_clique_handler_t *cliquehandler_fn, void *arg` parameter pair now comes at the end, making this function consistent with `igraph_cliques_callback()`.

#### Layouts

- `igraph_layout_sugiyama()` does not return an "extended graph" anymore. The bends in the edges of the layout are encoded in a list of matrices instead; each item in the list belongs to an edge of the original graph and contains the control points of the edge in a row-wise fashion. The matrix will have no rows if no control points are needed on the edge.

#### Other network analysis

- `igraph_similarity_jaccard()` and `igraph_similarity_dice()` now take two sets of vertices (`to` and `from` parameters) to create vertex pairs of, instead of one. Pass the same vertex set to both parameters to recover the previous behaviour.
- `igraph_minimum_spanning_tree()` takes a new `method` parameter that controls the algorithm used for finding the spanning tree. Kruskal's algorithm was added.
- `igraph_motifs_randesu_no()` and `igraph_motifs_randesu_estimate()` now take an `igraph_real_t` as their `result` argument to prevent overflows when igraph is compiled with 32-bit integers.
- The `igraph_motifs_handler_t` callback type now takes a `const igraph_vector_int_t *vids` parameter. Previously this was not formally `const`, even though it was not allowed to modify `vids`. This affects uses of `igraph_motifs_randesu_callback()`.
- The experimental functions `igraph_fundamental_cycles()` and `igraph_minimum_cycle_basis()` now use the type `igraph_real_t` for their `bfs_cutoff` parameter, and had their `weights` parameter moved to the 2nd position.

#### Foreign formats

- `igraph_read_graph_ncol()` and `igraph_read_graph_lgl()` now use a default edge weight of 1 instead of 0 for files that do not contain edge weights for at least some of the edges.

### Added

- `igraph_setup()` performs all initialization tasks that are recommended before using the igraph library. Right now this function only initializes igraph's internal random number generator with a practically random seed, but it may also perform other tasks in the future. It is recommended to call this function before using any other function from the library (although most of the functions will work fine now even if this function is not called).
- `igraph_iea_game()` samples random multigraphs through independent edge assignment.
- `igraph_bipartite_iea_game()` samples random bipartite multigraph through independent edge assignment.
- `igraph_weighted_biadjacency()` creates a weighted graph from a bipartite adjacency matrix.
- `igraph_vector_ptr_capacity()` returns the allocated capacity of a pointer vector.
- `igraph_vector_ptr_resize_min()` deallocates unused capacity of a pointer vector.
- `igraph_strvector_fprint()` prints a string vector to a file.
- `igraph_rng_sample_dirichlet()`, `igraph_rng_sample_sphere_volume()` and `igraph_rng_sample_sphere_surface()` sample vectors from a Dirichlet distribution or from the volume or surface of a sphere while allowing the user to specify the random number generator to use.
- `igraph_nearest_neighbor_graph()` computes a neighborhood graph of spatial points based on a neighbor count, cutoff distance, and chosen metric (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2788!
- `igraph_delaunay_graph()` computes a Delaunay graph of a spatial point set (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2806!
- `igraph_gabriel_graph()` computes the Gabriel graph of a spatial point set (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2827!
- `igraph_relative_neighborhood_graph()` computes the relative neighborhood graph of a spatial point set (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2827!
- `igraph_lune_beta_skeleton()` and `igraph_circle_beta_skeleton()` compute the lune and circle based β-skeletons of a spatial point set (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2827!
- `igraph_beta_weighted_gabriel_graph()` computes a Gabriel graph of a spatial point set, along with a threshold β value for each edge, at which the edge ceases to be part of the lune-based β-skeleton (experimental function). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2827!
- `igraph_spatial_edge_lengths()` computes edge lengths based on spatial vertex coordinates (experimental function).
- `igraph_community_leiden_simple()` is a simplified interface to `igraph_community_leiden()` that allows selecting the objective function to maximize directly.
- `igraph_vector_difference_and_intersection_sorted()` calculates the intersection and the differences of two vectors simultaneously.
- `IGRAPH_UNLIMITED`, defined to `-1`, is a convenience constant for use with various "size limit" parameters, such as number of cliques returned, maximum path length, number of results returned, etc. It indicates that no limit should be used.

### Changed

- The Pajek format reader and writer now map vertex labels to the `name` vertex attribute in igraph. The `id` attribute is no longer used.
- `igraph_minimum_size_separators()` no longer returns any separating vertex sets for complete graphs. Prior to igraph 1.0, it would return all `n - 1` size vertex subsets where `n` is the vertex count.
- `igraph_community_edge_betweenness()` now treats edges with large weights as strong connections.
- `igraph_biadjacency()` now truncates non-integer matrix entries to their integer part instead of rounding them up. This brings consistency with related functions such as `igraph_adjacency()`.
- The order of edges in the graph returned by `igraph_(weighted_)adjacency()` and `igraph_biadjacency()` has changed. Note that these functions do not guarantee any specific edge order.
- `igraph_eigenvector_centrality()` now warns about eigenvector centralities equal to zero, as these indicate a disconnected graph, for which eigenvector centrality is not meaningful.
- `igraph_hub_and_authority_scores()` now warns when a large fraction of centrality scores are zero, as this indicates a non-unique solution, and thus the returned result may not be meaningful.
- `igraph_hub_and_authority_scores()` now warns when providing an undirected graph as input, and falls back to the equivalent eigenvector centrality computation.
- `igraph_get_stochastic_sparse()` no longer throws an error when some row or column sums are zero. This brings its behaviour in line with `igraph_get_stochastic()`.
- `igraph_vector_append()`, `igraph_strvector_append()` and `igraph_vector_ptr_append()` now use a different allocation strategy: if the `to` vector has insufficient capacity, they double its capacity. Previously they reserved precisely as much capacity as needed for appending the `from` vector.
- The implementation of the Infomap algorithm behind `igraph_community_infomap()` has been updated with a more recent version (2.8.0). Isolated vertices are now supported.
- `igraph_vector_difference_sorted()` now handles multisets properly (and documents how the multiplicities are handled).

### Finalized experimental functions

- The following functions are not experimental any more: `igraph_count_loops()`, `igraph_count_reachable()`, `igraph_degree_correlation_vector`, `igraph_distances_cutoff()`, `igraph_distances_floyd_warshall()`, `igraph_distances_dijkstra_cutoff()`, `igraph_ecc()`, `igraph_enter_safelocale()`, `igraph_exit_safelocale()`, `igraph_feedback_vertex_set()`, `igraph_find_cycle()`, `igraph_get_shortest_path_astar()`, `igraph_graph_power()`, `igraph_hexagonal_lattice()`, `igraph_hypercube()`, `igraph_is_bipartite_coloring()`, `igraph_is_clique()`, `igraph_is_complete()`, `igraph_is_edge_coloring()`, `igraph_is_vertex_coloring()`, `igraph_is_independent_vertex_set()`, `igraph_join()`, `igraph_joint_degree_distribution()`, `igraph_joint_degree_matrix()`, `igraph_joint_type_distribution()`, `igraph_layout_align()`, `igraph_layout_merge_dla()`, `igraph_mean_degree()`, `igraph_radius()`, `igraph_realize_bipartite_degree_sequence()`, `igraph_reachability()`, `igraph_transitive_closure()`, `igraph_tree_from_parent_vector()`, `igraph_triangular_lattice()`, `igraph_vector_intersection_size_sorted()`, `igraph_voronoi()`.

### Fixed

- `igraph_community_spinglass_single()` now uses `igraph_real_t` for its `inner_links` and `outer_links` output parameters, as these return not simply edge counts, but the sum of the weights of some edges. Thus these results are no longer incorrectly rounded.
- `igraph_correlated_game()` and `igraph_correlated_pair_game()` validate their `permutation` argument.

### Removed

- Removed `igraph_Calloc()`, `igraph_Realloc()` and `igraph_Free()`. Use `IGRAPH_CALLOC()`, `IGRAPH_REALLOC()` and `IGRAPH_FREE()` instead.
- The deprecated `igraph_adjacent_triangles()` was removed. Use `igraph_count_adjacent_triangles()` instead.
- The deprecated `igraph_are_connected()` was removed. Use `igraph_are_adjacent()` instead.
- The deprecated `igraph_automorphisms()` was removed. Use `igraph_count_automorphisms()` or `igraph_count_automorphisms_bliss()` instead.
- The deprecated `igraph_convex_hull()` was removed. Use `igraph_convex_hull_2d()` instead.
- The deprecated `igraph_decompose_destroy()` was removed.
- The deprecated `igraph_hub_score()` and `igraph_authority_score()` were removed.
- The deprecated `igraph_vs_seq()`, `igraph_vss_seq()`, `igraph_es_seq()`, `igraph_ess_range()`, and `igraph_vector_init_seq()` were removed. Use the `range` alternatives instead of the old `seq` ones.
- The deprecated `igraph_erdos_renyi_game()` and `igraph_bipartite_game()` were removed. Use the corresponding functions with `_gnm()` and `_gnp()` in the name instead.
- The deprecated `igraph_tree()` was removed. Use `igraph_kary_tree()` instead.
- The deprecated `igraph_lattice()` was removed. Use `igraph_square_lattice()` instead.
- The deprecated `igraph_minimum_spanning_tree_prim()` was removed. Use `igraph_minimum_spanning_tree()` in conjunction with `igraph_subgraph_from_edges()` instead.
- The deprecated `igraph_minimum_spanning_tree_unweighted()` was removed. Use `igraph_minimum_spanning_tree()` in conjunction with `igraph_subgraph_from_edges()` instead.
- The deprecated `igraph_get_sparsemat()` was removed. Use `igraph_get_adjacency_sparse()` instead.
- The deprecated `igraph_get_stochastic_sparsemat()` was removed. Use `igraph_get_stochastic_sparse()` instead.
- The deprecated `igraph_laplacian()` was removed. Use `igraph_get_laplacian()` or `igraph_get_laplacian_sparse()` instead.
- The deprecated `igraph_subgraph_edges()` was removed. Use `igraph_subgraph_from_edges()` instead.
- The deprecated `igraph_read_graph_dimacs()` and `igraph_write_graph_dimacs()` were removed. These names may be re-used in the future. Use `igraph_read_graph_dimacs_flow()` and `igraph_write_graph_dimacs_flow()` instead.
- The deprecated `igraph_isomorphic_function_vf2()` was removed. Use `igraph_get_isomorphisms_vf2_callback()` instead.
- The deprecated `igraph_subisomorphic_function_vf2()` was removed. Use `igraph_get_subisomorphisms_vf2_callback()` instead.
- The deprecated `igraph_isomorphic_34()` was removed. Its functionality is accessible through `igraph_isomorphic()`.
- The deprecated `igraph_transitive_closure_dag()` was removed. Use `igraph_transitive_closure()` instead, which works for all graphs, not just DAGs.
- The deprecated `igraph_sparsemat_copy()` was removed. Use `igraph_sparsemat_init_copy()` instead.
- The deprecated `igraph_sparsemat_eye()` was removed. Use `igraph_sparsemat_init_eye()` instead.
- The deprecated `igraph_sparsemat_diag()` was removed. Use `igraph_sparsemat_init_diag()` instead.
- The deprecated `igraph_sparsemat()` and `igraph_weighted_sparsemat()` functions were removed; use `igraph_get_adjacency_sparse()` instead.
- The deprecated `igraph_random_edge_walk()` was removed. Its functionality is incorporated in `igraph_random_walk()`.
- The deprecated `igraph_vector_qsort_ind()` was removed. Use `igraph_vector_sort_ind()` instead.
- The deprecated `igraph_vector_binsearch2()` was removed. Use `igraph_vector_contains_sorted()` instead.
- The deprecated `igraph_vector_copy()` and `igraph_matrix_copy()` were removed. Use `igraph_vector_init_copy()` and `igraph_matrix_init_copy()` instead.
- The deprecated `igraph_vector_e()`, `igraph_vector_e_ptr()`, `igraph_matrix_e()` and `igraph_matrix_e_ptr()` were removed. Use the alternatives ending in `_get()` and `_get_ptr()` instead.
- The deprecated `igraph_vector_move_interval2()` was removed.
- The deprecated `igraph_rng_get_dirichlet()` function was removed.
- The deprecated `igraph_zeroin()` was removed.
- The deprecated `igraph_deterministic_optimal_imitation()`, `igraph_moran_process()`, `igraph_roulette_wheel_imitation()` and `igraph_stochastic_imitation()` functions were removed.
- `igraph_sample_dirichlet()`, `igraph_sample_sphere_surface()` and `igraph_sample_sphere_volume()` were removed in favour of `igraph_rng_sample_dirichlet()`, `igraph_rng_sample_sphere_surface()` and `igraph_rng_sample_sphere_volume()`, which allow the user to specify the random number generator to use.
- The unused enum type `igraph_fileformat_type_t` was removed.
- The macros `IGRAPH_POSINFINITY` and `IGRAPH_NEGINFINITY` were removed. Use `IGRAPH_INFINITY` and `-IGRAPH_INFINITY` instead.
- Removed `igraph_sparsemat_view()` as its design was broken and required the user to reach into the internals of `igraph_sparmsemat_t` to destroy it properly.

### Deprecated

- `igraph_delete_vertices_idx()` is now deprecated in favour of `igraph_delete_vertices_map()`, which is functionally equivalent but has a name that is consistent with `igraph_induced_subgraph_map()`.

### Other

- The documentation was reorganized.
- Various documentation improvements.
- Improved performance when creating graphs from dense adjacency matrices (`igraph_adjacency()` and `igraph_weighted_adjacency()`).

## [0.10.17] - 2025-09-19

### Added

- `igraph_layout_align()` attempts to align a graph layout with the coordinate axes in a visually pleasing manner (experimental function).
- `igraph_product()` supports the lexicographic, strong and modular graph products. Thanks to Gulshan Kumar @gulshan-123 for contributing this functionality in #2772 and #2793!
- `igraph_rooted_product()` computes the rooted graph product (experimental function). Thanks to Gulshan Kumar @gulshan-123 for contributing this functionality in #2793!
- `igraph_mycielskian()` (experimental function) and `igraph_mycielski_graph()` compute a Mycielski transformation of a graph, and a Mycielski graph, respectively. Thanks to Gulshan Kumar @gulshan-123 for contributing this functionality in #2741!
- `igraph_path_graph()` is a convenience wrapper for `igraph_ring()` with `circular=false`.
- `igraph_cycle_graph()` is a convenience wrapper for `igraph_ring()` with `circular=true`.
- `igraph_site_percolation()`, `igraph_bond_percolation()` and `igraph_edgelist_percolation()` compute the evolution of the size of the giant component of a graph when vertices (site percolation) or edges (bond percolation) are added one by one in a given order (experimental functions). Thanks to Arnór Friðriksson @Zepeacedust for implementing this in #2778!
- `igraph_invert_permutation()` inverts a permutation stored in an integer vector.
- `igraph_is_vertex_coloring()` and `igraph_is_edge_coloring()` check if a vertex or edge coloring is valid, i.e. whether adjacent vertices/edges always have distinct colors (experimental functions). Thanks to Sarah Rashidi @its-serah for contributing this in #2807!
- `igraph_is_bipartite_coloring()` checks if a bipartite type assignment is valid, i.e. whether adjacent vertices always have different types (experimental function). Thanks to Sarah Rashidi @its-serah for contributing this in #2807!
- `igraph_rich_club_sequence()` calculates how the density of a graph changes as vertices are removed (experimental function). Thanks to Zara Zong @minifinity for contributing this in #2740!

### Changed

- `igraph_bipartite_game_gnp()` can now generate graphs with more than a hundred million vertices. Thanks to Dev Lohani @devlohani99 for implementing this in #2767!
- `igraph_reindex_membership()` now supports arbitrary cluster indices. Previously, it would error when indices are not within `0 .. n-1` where `n` is the membership vector length.
- `igraph_modularity()` now supports arbitrary cluster indices. However, ensuring that cluster indices are within the range `0 .. n-1`, where `n` is the vertex count, allows for better performance.

### Fixed

- Fix failure in SIR simulation due to roundoff errors creating slightly negative rates.
- Fix infinite coordinates for certain path graphs with `igraph_layout_kamada_kawai_3d()`.
- `igraph_community_leiden()` did not iterate until the partition ceased to change when `n_iterations < 0`. Thanks to Lucas Lopes Felipe @lucaslopes for fixing this in #2799!
- The widest path functions `igraph_widest_path_widths_floyd_warshall()`, `igraph_widest_path_widths_dijkstra()`, `igraph_get_widest_paths()`, and `igraph_get_widest_path()` incorrectly ignored edges with positive infinite width. Now they ignore edges with negative infinite width.
- `igraph_cliques_callback()` would sometimes fail to respect a request to stop (i.e. returning `IGRAPH_STOP`) from the callback. This is now corrected.
- `igraph_hypercube()` now validates the hypercube dimension and prevents negative values.
- `igraph_sparsemat_view()` checks for out-of-memory conditions.
- Fix assertion error when stopping search early in `igraph_simple_cycles_callback()` by returning `IGRAPH_STOP` from the callback.

### Deprecated

- `igraph_sparsemat()` and `igraph_weighted_sparsemat()` are now deprecated; their functionality is duplicated by `igraph_get_adjacency_sparse()`. They will be removed in version 1.0.
- `igraph_convex_hull()` is deprecated in favour of `igraph_convex_hull_2d()` and scheduled for removal in 1.0.

### Other

- Documentation improvements, including a new glossary.
- Simple cycle search (`igraph_simple_cycles()` and `igraph_simple_cycles_callback()`) is sped up by skipping cycle search from some redundant start vertices. Thanks to Tim Bernhard @GenieTim for contributing this improvement in #2714!
- `igraph_realize_degree_sequence()` is significantly sped up for simple undirected graphs, and now has near-linear complexity for this case. Thanks to Zara Zong @ minifinity for implementing this in #2786!

## [0.10.16] - 2025-06-10

### Added

- `igraph_count_triangles()` counts undirected triangles in a graph.
- `igraph_count_adjacent_triangles()` (rename of `igraph_adjacent_triangles()`).
- `igraph_rng_get_bool()` and `RNG_BOOL()` produce a single random boolean.
- `igraph_product()` computes various kinds of graph products of two graphs. Thanks to Gulshan Kumar @gulshan-123 for contributing this functionality in #2748!

### Changed

- `igraph_neighborhood_size()`, `igraph_neighborhood()` and `igraph_neighborhood_graphs()` now accept a negative `order` value and interpret it as infinite order. Previously, a negative `order` value was disallowed.
- `igraph_famous()` now accepts `Groetzsch` as an alias of `Grotzsch`.
- `igraph_vertex_path_from_edge_path()` can now determine the start vertex automatically.

### Fixed

- `igraph_largest_independent_vertex_sets()` and `igraph_maximal_independent_vertex_sets()` would sometimes return incorrect results for graphs with self-loops. This is now corrected.
- `igraph_vertex_path_from_edge_path()` now validates the start vertex.
- Fixed a memory leak in the GraphML parser for cases when the `id` attribute was specified multiple times within the same XML tag.

### Deprecated

- The undocumented function `igraph_vector_sumsq()` is deprecated. Use `igraph_blas_dnrm2()` to compute the Euclidean norm of real vectors.
- `igraph_adjacent_triangles()` is deprecated and scheduled for removal in 1.0.
- `igraph_deterministic_optimal_imitation()`, `igraph_moran_process()`, `igraph_roulette_wheel_imitation()` and `igraph_stochastic_imitation()` are now deprecated and scheduled for removal in 1.0.
- `igraph_rng_get_dirichlet()` is deprecated and scheduled for removal in 1.0. Its interface is inconsistent with the other `igraph_rng_get_...()` functions and we have a replacement for it in `igraph_sample_dirichlet()`. igraph 1.0 will gain an `igraph_rng_sample_dirichlet()` function that lets the caller pass in an `igraph_rng_t` instance as well.

### Other

- Workaround for bug in CMake 3.31.0, see <https://gitlab.kitware.com/cmake/cmake/-/issues/26449>
- Updated the vendored `plfit` library to version 1.0.0. This works around a bug in some MSVC / Windows SDK versions that define a `NAN` macro that is not a compile-time constant.
- Updated vendored BLAS to 3.12.0 and vendored ARPACK to ARPACK-NG 3.7.0.
- Re-translated vendored BLAS/LAPACK/ARPACK sources with f2c version 20240504.
- The performance of `igraph_transitivity_undirected()` is improved by a factor of about 2.5.
- The performance of `igraph_degree_sequence_game()` is improved when using `IGRAPH_DEGSEQ_CONFIGURATION_SIMPLE`.
- Documentation improvements and fixes.

## [0.10.15]

### Added

- `igraph_bitset_update()` copies the contents of one bitset into another (experimental function).
- `igraph_vector_sort_ind()` (rename of `igraph_vector_qsort_ind()`).
- `igraph_vector_contains_sorted()` (rename of `igraph_vector_binsearch2()`).
- `igraph_vector_reverse_section()` reverses a contiguous section of a vector.
- `igraph_vector_rotate_left()` applies a cyclic permutation to a vector.
- `igraph_strvector_swap_elements()` swaps two strings in an `igraph_strvector_t`.
- `igraph_find_cycle()` finds a single cycle in a graph, if it exists (experimental function).
- `igraph_feedback_vertex_set()` finds a minimum feedback vertex set in a directed or undirected graph (experimental function).
- `igraph_simple_cycles()` and `igraph_simple_cycles_callback()` find all simple cycles in a graph, optionally with an upper bound on the cycle length (experimental functions). Many thanks to Tim Bernhard @GenieTim for contributing this functionality in #2181.

### Changed

- `igraph_feedback_arc_set()` uses a much faster method for solving the exact minimum feedback arc set problem. The new method (`IGRAPH_FAS_EXACT_IP_CG`) is used by default (i.e. with `IGRAPH_FAS_EXACT_IP`), but the previous method is also kept available (`IGRAPH_FAS_EXACT_IP_TI`).
- `igraph_motifs_randesu()`, `igraph_motifs_randesu_callback()`, `igraph_motifs_randesu_estimate()` and `igraph_motifs_randesu_no()` now accept `NULL` for their `cut_prob` parameter, signifying that a complete search should be performed.
- `igraph_centralization_eigenvector_centrality_tmax()` and `igraph_centralization_eigenvector_centrality()` cannot produce meaningful results without normalizing vertex-level eigenvector centrality in a well-defined way. This was not the case when using `scale=false`. These functions now ignore the value of the `scale` parameter and always scale vertex-level centrality scores to have a maximum of 1. If you require a different type of normalization for the vertex-level eigenvector centrality scores, perform this normalization manually, and call `igraph_centralization()` to compute the centralization.
- When `igraph_eigenvector_centrality()` receives a directed acyclic graph as input, it now produces an eigenvector which has 1s in sink vertices and 0s everywhere else. Previously, it would return an all-zero vector. Note that eigenvector centrality is not uniquely defined for graphs that are not (strongly) connected, and both of these results can be considered valid. This change is to ensure consistency with the definition of the theoretical maximum of eigenvector centralization, which assumes the in-star to be the most centralized directed network.

### Fixed

- `igraph_layout_drl()` and `igraph_layout_drl_3d()` would crash with an assertion failure when interrupted. This is now fixed.
- Removed broken interruption support from `igraph_community_spinglass_single()`.
- In rare cases `igraph_community_multilevel()` could enter an infinite loop. This is now corrected.
- Fixed null-dereference in `igraph_community_voronoi()` when requesting `modularity` but not `membership`.
- Fixed null-dereference in `igraph_community_optimal_modularity()` when requesting `modularity` but not `membership` and passing a null graph or singleton graph.
- `igraph_layout_umap()` and `igraph_layout_umap_3d()` would crash when passing `distances=NULL` and `distances_are_weights=true`. This is now fixed.
- `igraph_layout_umap()` and `igraph_layout_umap_3d()` would crash on interruption. This is now fixed.
- `igraph_read_graph_pajek()` now warns about duplicate vertex IDs in input files.
- The documented `igraph_strvector_resize_min()` was missing from headers.
- `igraph_feedback_arc_set()` now validates the edge weights.
- `igraph_layout_lgl()` was not working correctly since igraph 0.10.0 due to a poor choice of initial coordinates. This is now fixed.
- `igraph_centralization_degree_tmax()`, `igraph_centralization_betweenness_tmax()`, `igraph_centralization_closeness_tmax()`, and `igraph_centralization_eigenvector_centrality_tmax()` now validate their `nodes` parameter.
- `igraph_centralization_degree_tmax()`, `igraph_centralization_betweenness_tmax()`, `igraph_centralization_closeness_tmax()`, and `igraph_centralization_eigenvector_centrality_tmax()` now return NaN for zero-vertex graphs. Previously they would return invalid values.
- `igraph_centralization_eigenvector_centrality_tmax()` now returns 0 for the undirected singleton graph. Previously it would return an invalid value.
- `igraph_motifs_randesu_estimate()` now validates the sample size.
- `igraph_bipartite_projection_size()` now validates the bipartite `types` vector.

### Deprecated

- `igraph_minimum_spanning_tree_prim()` and `igraph_minimum_spanning_tree_unweighted()` are deprecated. Use `igraph_minimum_spanning_tree()` in conjunction with `igraph_subgraph_from_edges()` instead.
- `igraph_array3_t` and all associated functions are deprecated and scheduled for removal in igraph 1.0.
- `igraph_vector_qsort_ind()` is deprecated in favour of `igraph_vector_sort_ind()`.
- `igraph_vector_binsearch2()` is deprecated in favour of `igraph_vector_contains_sorted()`.
- The error code `IGRAPH_ENEGLOOP` is deprecated in favour of the newly introduced `IGRAPH_ENEGCYCLE`. The underlying integer code did not change.

### Other

- Fixed multiple memory leaks in benchmark programs.
- Documentation improvements.

## [0.10.13]

### Added

- `igraph_bitset_fill()` sets all elements of a bitset to the same value (experimental function).
- `igraph_bitset_null()` clears all elements of a bitset (experimental function).
- `igraph_bitset_is_all_zero()`, `igraph_bitset_is_all_one()`, `igraph_bitset_is_any_zero()`, `igraph_bitset_is_any_one()` check if any/all elements of a bitset are zeros/ones (experimental functions).
- `igraph_chung_lu_game()` implements the classic Chung-Lu model, as well as a number of its variants (experimental function).
- `igraph_mean_degree()` computes the average of vertex degrees (experimental function).
- `igraph_count_loops()` counts self-loops in the graph (experimental function).
- `igraph_is_clique()` checks if all pairs within a set of vertices are connected (experimental function).
- `igraph_is_independent_vertex_set()` checks if no pairs within a set of vertices are connected (experimental function).
- `igraph_hypercube()` creates a hypercube graph (experimental function).
- `igraph_vector_intersection_size_sorted()` counts elements common to two sorted vectors (experimental function).
- `igraph_stack_capacity()` returns the allocated capacity of a stack.
- `igraph_vector_is_all_finite()` checks if all elements in a vector are finite (i.e. neither NaN nor Inf).

### Fixed

- Fixed a bug that incorrectly cached that a graph has no multiple edges when `igraph_init_adjlist()` was called with `IGRAPH_NO_LOOPS` and `IGRAPH_NO_MULTIPLE` and all the multi-edges were loop edges.
- `igraph_is_forest()` would fail to set the result variable when testing for a directed forest, and it was already cached that the graph was not an undirected forest.
- `igraph_hub_and_authority_scores()` no longer clips negative results to zeros when negative weights are present.
- Fixed an assertion failure in `igraph_realize_bipartite_degree_sequence()` with some non-graphical degree sequences when requesting simple bipartite graphs.
- `igraph_static_fitness_game()` checks the input more carefully, and avoids an infinite loop in rare edge cases, such as when (almost) all fitness scores are zero.
- `igraph_arpack_rnsolve()` used the incorrect error message text for some errors. This is now corrected.
- Corrected the detection of some MSVC-specific bitset intrinsics during configuration.
- Corrected a bug in the fallback implementation of `igraph_bitset_countl_zero()` when `IGRAPH_INTEGER_SIZE` was set to 32. This fallback implementation was _not_ used with GCC, Clang, or MSVC.

### Changed

- `igraph_is_graphical()` and `igraph_is_bigraphical()` are now linear-time in all cases, and generally several times faster than before (thanks to @gendelpiekel, contributed in #2605).
- `igraph_erdos_renyi_game_gnp()` can now generate graphs with more than a hundred million vertices.
- `igraph_hub_and_authority_scores()` now warns when negative edge weights are present.
- `igraph_layout_lgl()` now uses a BFS tree rooted in the vertex specified as `proot` to guide the layout. Previously it used an unspecified (arbitrary) spanning tree.
- Updated the internal heuristics used by igraph's ARPACK interface, `igraph_arpack_rssolve()` and `igraph_arpack_rnsolve()`, to improve the robustness of calculations.
- Updated the initial vector construction in `igraph_hub_and_authority_scores()`, `igraph_eigenvector_centrality()` and `igraph_(personalized_)pagerank()` with `IGRAPH_PAGERANK_ALGO_ARPACK`. This improves the robustness and convergence of calculations.

### Other

- Documentation improvements.
- Reduced the memory usage of several functions by using bitsets instead of boolean vectors.
- `igraph_vector_intersect_sorted()` has better performance when the input vector sizes are similar.

## [0.10.12] - 2024-05-06

### Added

- `igraph_transitive_closure()` computes the transitive closure of a graph (experimental function).
- `igraph_reachability()` determines which vertices are reachable from each other in a graph (experimental function).
- `igraph_count_reachable()` counts how many vertices are reachable from each vertex (experimental function).
- Added a bitset data structure, `igraph_bitset_t`, and a set of corresponding functions (experimental functionality).

### Fixed

- `igraph_community_label_propagation()` is now interruptible.
- `igraph_is_bipartite()` would on rare occasions return invalid results when the cache was employed.
- `igraph_weighted_adjacency()` correctly passes through NaN values with `IGRAPH_ADJ_MAX`, and correctly recognizes symmetric adjacency matrices containing NaN values with `IGRAPH_ADJ_UNDIRECTED`.
- `igraph_read_graph_gml()` can now read GML files that use ids larger than what is representable on 32 bits, provided that igraph was configured with a 64-bit `igraph_integer_t` size.
- Fixed a performance issue in `igraph_read_graph_graphml()` with files containing a very large number of entities, such as `&gt;`.
- `igraph_read_graph_pajek()` has improved vertex ID validation that better matches that of Pajek's own behavior.

### Changed

- `igraph_eigenvector_centrality()` no longer issues a warning when the input is directed and weighted. When using this function, keep in mind that eigenvector centrality is well-defined only for (strongly) connected graphs, and edges with zero weights are effectively treated as absent.

### Deprecated

- `igraph_transitive_closure_dag()` is deprecated in favour of `igraph_transitive_closure()`

### Other

- Documentation improvements.
- `igraph_strength()` and `igraph_degree(loops=false)` are now faster when calculating values for all vertices (contributed by @gendelpiekel in #2602)

## [0.10.11] - 2024-04-02

### Added

- `igraph_is_complete()` checks whether there is a connection between all pairs of vertices (experimental function, contributed by Aymeric Agon-Rambosson @aagon in #2510).
- `igraph_join()` creates the _join_ of two graphs (experimental function, contributed by Quinn Buratynski @GanzuraTheConsumer in #2508).

### Fixed

- Fixed a corruption of the "finally" stack in `igraph_write_graph_gml()` for certain invalid GML files.
- Fixed a memory leak in `igraph_write_graph_lgl()` when vertex names were present but edge weights were not.
- Fixed the handling of duplicate edge IDs in `igraph_subgraph_from_edges()`.
- Fixed conversion of sparse matrices to dense with `igraph_sparsemat_as_matrix()` when the sparse matrix object did not make use of its full allocated capacity.
- `igraph_write_graph_ncol()` and `igraph_write_graph_lgl()` now refuse to write vertex names which would result in an invalid file that cannot be read back in.
- `igraph_write_graph_gml()` now ignores graph attributes called `edge` or `node` with a warning. Writing these would create an invalid GML file that igraph couldn't read back.
- `igraph_disjoint_union()` and `igraph_disjoint_union_many()` now check for overflow.
- `igraph_read_graph_graphml()` now correctly compares attribute values with certain expected values, meaning that prefixes of valid values of `attr.type` are not accepted anymore.
- Empty IDs are not allowed any more in `<key>` tags of GraphML files as this is a violation of the GraphML specification.
- `igraph_is_separator()` and `igraph_is_minimal_separator()` now work correctly with disconnected graphs.
- `igraph_linegraph()` now considers self-loops to be self-adjacent in undirected graphs, bringing consistency with how directed graphs were already handled in previous versions.
- `igraph_all_st_mincuts()` now correctly returns all minimum cuts. This also fixes a problem with `igraph_minimum_size_separators()`.
- Corrected minor error in `igraph_community_label_propagation()` when adding labels to isolated nodes with some fixed labels present.
- `igraph_community_spinglass()` no longer crashes when passing an edgeless graph and an empty weight vector.
- `igraph_rewire()` no longer crashes on graphs with more than three vertices but fewer than two edges.

### Changed

- `igraph_rewire()` no longer throws an error on graphs with fewer than four vertices. These graphs are now returned unchanged, just like other graphs which are the unique realization of their degree sequence.

### Other

- Performance: `igraph_is_simple()` now makes more granular use of the cache.
- Performance: `igraph_degree()` now makes use of the cache when checking for self-loops.
- The performance of `igraph_is_minimal_separator()` was improved.
- `igraph_is_graphical()` now performs graphicality checks for degree sequences of simple directed graphs in linear time, an improvement from the previously used quadratic algorithm (contributed by Arnar Bjarni Arnarson @Tagl in #2537).
- Documentation improvements.

## [0.10.10] - 2024-02-13

### Fixed

- When `igraph_is_forest()` determined that a graph is not a directed forest, and the `roots` output parameter was set to `NULL`, it would incorrectly cache that the graph is also not an undirected forest.
- `igraph_spanner()` now correctly ignores edge directions, and no longer crashes on directed graphs.

### Deprecated

- `igraph_are_connected()` is renamed to `igraph_are_adjacent()`; the old name is kept available until at least igraph 1.0.

### Other

- Documentation improvements.

## [0.10.9] - 2024-02-02

### Added

- `igraph_is_biconnected()` checks if a graph is biconnected.
- `igraph_realize_bipartite_degree_sequence()` constructs a bipartite graph that has the given bidegree sequence, optionally ensuring that it is connected (PR #2425 by Lára Margrét Hólmfríðardóttir @larah19).

### Fixed

- More robust error handling in HRG code.
- Fixed infinite loop in `igraph_hrg_sample_many()`.
- `igraph_community_fastgreedy()` no longer crashes when providing a modularity vector only, but not a merges matrix or membership vector.
- The graph property cache was not initialized correctly on systems where the size of `bool` was not 1 byte (#2477).
- Compatibility with libxml2 version 2.12 (#2442).

### Deprecated

- The macro `STR()` is deprecated; use the function `igraph_strvector_get()` instead.

### Other

- Performance: Reduced memory usage and improved initialization performance for `igraph_strvector_t`.
- Performance: Improved cache use by `igraph_is_bipartite()`.
- The documentation is now also generated in Texinfo format.
- Documentation improvements.

## [0.10.8] - 2023-11-17

### Added

- `igraph_joint_degree_matrix()` computes the joint degree matrix, i.e. counts connections between vertices of different degrees (PR #2407 by Lára Margrét Hólmfríðardóttir @larah19).
- `igraph_joint_degree_distribution()` computes the joint distribution of degrees at either end of edges.
- `igraph_joint_type_distribution()` computes the joint distribution of vertex categories at either end of edges, i.e. the mixing matrix.
- `igraph_degree_correlation_vector()` computes the degree correlation function and its various directed generalizations.

### Changed

- The behaviour of the Pajek format reader and writer is now more closely aligned with the Pajek software and the reader is more tolerant of input it cannot interpret. Only those vertex and edge parameters are treated as valid which Pajek itself understands, therefore support for `size` is now dropped, and support for the `font` edge parameter is added. See <http://mrvar.fdv.uni-lj.si/pajek/DrawEPS.htm> for more information. Invalid/unrecognized parameters are now converted to igraph attributes by the reader, but just as before, they are not output by the writer.
- The Pajek format writer now encodes newline and quotation mark characters in a Pajek-compatible manner (`\n` and `&#34;`, respectively).
- `igraph_avg_nearest_neighbor_degree()` now supports non-simple graphs.

### Fixed

- Resolved "ignoring duplicate libraries" warning when building tests with Xcode 15 on macOS.
- Fixed the handling of duplicate vertex IDs in `igraph_induced_subgraph()`.
- `igraph_vector_which_min()` and `igraph_vector_which_max()` no longer allow zero-length input, which makes them consistent with other similar functions, and was the originally intended behaviour. Passing zero-length input is invalid use and currently triggers an assertion failure.
- `igraph_erdos_renyi_game_gnm()` and `igraph_erdos_renyi_game_gnp()` are now interruptible.
- `igraph_de_bruijn()` and `igraph_kautz()` are now interruptible.
- `igraph_full()`, `igraph_full_citation()`, `igraph_full_multipartite()` and `igraph_turan()` are now interruptible.
- `igraph_avg_nearest_neighbor_degree()` did not compute `knnk` correctly in the weighted case.
- Fixed variadic arguments of invalid types, which could cause incorrect behaviour with `igraph_matrix_print()`, as well as test suite failures, on some platforms. 32-bit x86 was affected when setting `IGRAPH_INTEGER_SIZE` to 64.
- `igraph_subisomorphic_lad()` now returns a single null map when the pattern is the null graph.
- `igraph_community_spinglass()` now checks its parameters more carefully.
- `igraph_similarity_dice_pairs()` and `igraph_similarity_jaccard_pairs()` now validate vertex IDs.
- `igraph_maxflow()` now returns an error code if the source and target vertices are the same. It used to get stuck in an infinite loop in earlier versions when the `flow` argument was non-NULL.

### Other

- Updated vendored mini-gmp to 6.3.0.
- `igraph_connected_components()` makes better use of the cache, improving overall performance.
- Documentation improvements.

## [0.10.7] - 2023-09-04

### Added

- `igraph_radius_dijkstra()` computes the graph radius with weighted edges (experimental function).
- `igraph_graph_center_dijkstra()` computes the graph center, i.e. the set of minimum eccentricity vertices, with weighted edges (experimental function).

### Fixed

- `igraph_full_bipartite()` now checks for overflow.
- `igraph_bipartite_game_gnm()` and `igraph_bipartite_game_gnp()` are now more robust to overflow.
- Bipartite graph creation functions now check input arguments.
- `igraph_write_graph_dot()` now quotes real numbers written in exponential notation as necessary.
- Independent vertex set finding functions could trigger the fatal error "Finally stack too large" when called on large graphs.

### Deprecated

- `igraph_bipartite_game()` is now deprecated; use `igraph_bipartite_game_gnm()` and `igraph_bipartite_game_gnp()` instead.

### Other

- Documentation improvements.

## [0.10.6] - 2023-07-13

### Fixed

- Compatibility with libxml2 2.11.
- Fixed some convergence failures in `igraph_community_voronoi()`.
- `IGRAPH_CALLOC()` and `IGRAPH_REALLOC()` now check for overflow.
- CMake packages created with the `install` target of the CMake build system are now relocatable, i.e. the generated `igraph-targets.cmake` file does not contain absolute paths any more.

## [0.10.5] - 2023-06-29

### Added

- `igraph_graph_power()` computes the kth power of a graph (experimental function).
- `igraph_community_voronoi()` for detecting communities using Voronoi partitioning (experimental function).

### Changed

- `igraph_community_walktrap()` no longer requires `modularity` and `merges` to be non-NULL when `membership` is non-NULL.
- `igraph_isomorphic()` now supports multigraphs.
- Shortest path related functions now consistently ignore edges with positive infinite weights.

### Fixed

- `igraph_hub_and_authority_scores()`, `igraph_hub_score()` and `igraph_authority_score()` considered self-loops only once on the diagonal of the adjacency matrix of undirected graphs, thus the result was not identical to that obtained by `igraph_eigenvector_centrality()` on loopy undirected graphs. This is now corrected.
- `igraph_community_infomap()` now checks edge and vertex weights for validity.
- `igraph_minimum_spanning_tree()` and `igraph_minimum_spanning_tree_prim()` now check that edge weights are not NaN.
- Fixed an initialization error in the string attribute combiner of the C attribute handler.
- Fixed an issue with the weighted clique number calculation when all the weights were the same.
- HRG functions now require a graph with at least 3 vertices; previous versions crashed with smaller graphs.
- `igraph_arpack_rssolve()` and `igraph_arpack_rnsolve()`, i.e. the ARPACK interface in igraph, are now interruptible. As a result, several other functions that rely on ARPACK (eigenvector centrality, hub and authority scores, etc.) also became interruptible.
- `igraph_get_shortest_paths_dijkstra()`, `igraph_get_all_shortest_paths_dijkstra()` and `igraph_get_shortest_paths_bellman_ford()` now validate the `from` vertex.
- Fixed bugs in `igraph_local_scan_1_ecount()` for weighted undirected graphs which would miscount loops and multi-edges.

### Deprecated

- `igraph_automorphisms()` is now deprecated; its new name is `igraph_count_automorphisms()`. The old name is kept available until at least igraph 0.11.
- `igraph_hub_score()` and `igraph_authority_score()` are now deprecated. Use `igraph_hub_and_authority_scores()` instead.
- `igraph_get_incidence()` is now deprecated; its new name is `igraph_get_biadjacency()` to reflect that the returned matrix is an _adjacency_ matrix between pairs of vertices and not an _incidence_ matrix between vertices and edges. The new name is kept available until at least igraph 0.11. We plan to re-use the name in later versions to provide a proper incidence matrix where the rows are vertices and the columns are edges.
- `igraph_hrg_dendrogram()` is deprecated because it requires an attribute handler and it goes against the convention of returning attributes in vectors where possible. Use `igraph_from_hrg_dendrogram()` instead, which constructs the dendrogram as an igraph graph _and_ returns the associated probabilities in a vector.

### Other

- Improved performance for `igraph_vertex_connectivity()`.
- `igraph_simplify()` makes use of the cache, and avoids simplification when the graph is already known to be simple.
- Documentation improvements.

## [0.10.4] - 2023-01-26

### Added

- `igraph_get_shortest_path_astar()` finds a shortest path with the A\* algorithm.
- `igraph_vertex_coloring_greedy()` now supports the DSatur heuristics through `IGRAPH_COLORING_GREEDY_DSATUR` (#2284, thanks to @professorcode1).

### Changed

- The `test` build target now only _runs_ the unit tests, but it does not _build_ them. In order to both build and run tests, use the `check` target, which continues to behave as before (PR #2291).
- The experimental function `igraph_distances_floyd_warshall()` now has `from` and `to` parameters for choosing source and target vertices.
- The experimental function `igraph_distances_floyd_warshall()` now has an additional `method` parameter to select a specific algorithm. A faster "Tree" variant of the Floyd-Warshall algorithm is now available (#2267, thanks to @rfulekjames).

### Fixed

- The Bellman-Ford shortest path finder is now interruptible.
- The Floyd-Warshall shortest path finder is now interruptible.
- Running CTest no longer builds the tests automatically, as this interfered with VSCode, which would invoke the `ctest` executable after configuring a project in order to determine test executables. Use the `build_tests` target to build the tests first, or use the `check` target to both _build_ and _run_ all unit tests (PR #2291).

### Other

- Improved the performance and memory usage of `igraph_widest_path_widths_floyd_warshall()`.
- Documentation improvements.

## [0.10.3] - 2022-12-30

### Added

- `igraph_matrix_init_array()` to initialize an igraph matrix by copying an existing C array in column-major or row-major order.
- `igraph_layout_umap_compute_weights()` computes weights for the UMAP layout algorithm from distances. This used to be part of `igraph_layout_umap()`, but it is now in a separate function to allow the user to experiment with different weighting schemes.
- `igraph_triangular_lattice()` to generate triangular lattices of various kinds (#2235, thanks to @rfulekjames).
- `igraph_hexagonal_lattice()` to generate hexagonal lattices of various kinds (#2262, thanks to @rfulekjames).
- `igraph_tree_from_parent_vector()` to create a tree or a forest from a parent vector (i.e. a vector that encodes the parent vertex of each vertex).
- `igraph_induced_subgraph_edges()` produces the IDs of edges contained within a subgraph induced by the given vertices.

### Changed

- The signature of the experimental `igraph_layout_umap()` function changed; the last argument is now a Boolean that specifies whether distances should already be treated as weights, and the sampling probability argument was removed.

### Fixed

- `igraph_transitivity_barrat()`, `igraph_community_fluid_communities()`, `igraph_sir()`, `igraph_trussness()` and graphlet functions did not correctly detect when a directed input graph had effective multi-edges due to ignoring edge directions. Such graphs are now rejected by these functions.
- Fixed a bug in `igraph_2dgrid_move()` that sometimes crashed the Large Graph Layout function when a grid cell became empty.
- `igraph_pagerank()` and `igraph_personalized_pagerank()` would fail to converge when the ARPACK implementation was used and a vertex had more than one outgoing edge but all these edges had zero weights.
- `igraph_pagerank()` and `igraph_personalized_pagerank()` no longer allow negative weights. Previously, edges with negative weights were silently ignored when using the PRPACK implementation. The ARPACK implementation would issue a warning saying that they are ignored, but in fact it computed an incorrect result.
- `igraph_all_st_cuts()` and `igraph_all_st_mincuts()` no longer trigger the "Finally stack too large" fatal error when called on certain large graphs. This was a regression in igraph 0.10.
- `igraph_community_label_propagation()` no longer rounds weights to integers. This was a regression in igraph 0.10.
- `igraph_read_graph_graphdb()` does more thorough checks on the input file.
- `igraph_calloc()` did not zero-initialize the allocated memory. This is now corrected. Note that the macro `IGRAPH_CALLOC()` was _not_ affected.
- Fixed new warnings issued by the Xcode 14.1 toolchain.

### Deprecated

- `igraph_subgraph_edges()` is now deprecated to avoid confusion with `igraph_induced_subgraph_edges()`; its new name is `igraph_subgraph_from_edges()`. The old name is kept available until at least igraph 0.11.

### Other

- Significantly improved performance for `igraph_matrix_transpose()`.
- Documentation improvements.

## [0.10.2] - 2022-10-14

### Added

- `igraph_distances_cutoff()` and `igraph_distances_dijkstra_cutoff()` calculate shortest paths with an upper limit on the path length (experimental functions).
- `igraph_distances_floyd_warshall()` for computing all-pairs shortest path lengths in dense graphs (experimental function).
- `igraph_ecc()` computes the edge clustering coefficient of some edges (experimental function).
- `igraph_voronoi()` computes a Voronoi partitioning of vertices (experimental function).
- `igraph_count_multiple_1()` determines the multiplicity of a single edge in the graph.
- `igraph_dqueue_get()` accesses an element in a queue by index.
- `igraph_degree_1()` efficiently retrieves the degree of a single vertex.
- `igraph_lazy_adjlist_has()` and `igraph_lazy_inclist_has()` to check if adjacent vertices / incident edges have already been computed and stored for a given vertex in a lazy adjlist / inclist.

### Changed

- `igraph_edge()` now verifies that the input edge ID is valid.
- `igraph_community_leading_eigenvector()`, `igraph_adjacency_spectral_embedding()`, `igraph_laplacian_spectral_embedding()`, `igraph_arpack_rssolve()` and `igraph_arpack_rnsolve()` now generate a random starting vector using igraph's own RNG if needed instead of relying on LAPACK or ARPACK to do so. This makes sure that the results obtained from these functions remain the same if igraph's RNG is seeded with the same value.
- `igraph_community_leading_eigenvector()` does not stop the splitting process any more when there are multiple equally likely splits (indicated by the multiplicity of the leading eigenvector being larger than 1). The algorithm picks an arbitrary split instead and proceeds normally.

### Fixed

- Fixed a bug in `igraph_get_k_shortest_paths()` that sometimes yielded incorrect results on undirected graphs when the `mode` argument was set to `IGRAPH_OUT` or `IGRAPH_IN`.
- `igraph_trussness()` is now interruptible.
- `igraph_spanner()` is now interruptible.
- `igraph_layout_umap()` and `igraph_layout_umap3d()` are now interruptible.
- In some rare cases, roundoff errors would cause `igraph_distance_johnson()` to fail on graphs with negative weights.
- `igraph_eulerian_cycle()` and `igraph_eulerian_path()` now return a more specific error code (`IGRAPH_ENOSOL`) when the graph contains no Eulerian cycle or path.
- `igraph_heap_init_array()` did not copy the array data correctly for non-real specializations.
- `igraph_layout_umap_3d()` now actually uses three dimensions.
- `igraph_layout_umap()` and `igraph_layout_umap_3d()` are now interruptible.
- `igraph_vit_create()` and `igraph_eit_create()` no longer fail when trying to create an iterator for the null graph or edgeless graph from an empty range-based vertex or edge selector.
- `igraph_write_graph_leda()` did not correctly print attribute names in some warning messages.
- Addressed new warnings introduced by Clang 15.
- In the generated pkg-config file, libxml2 is now placed in the `Requires.private` section instead of the `Libs.private` one.

### Removed

- Removed unused and undocumented `igraph_bfgs()` function.
- Removed the undocumented function `igraph_complex_mod()`. Use `igraph_complex_abs()` instead, as it has identical functionality.

### Deprecated

- The `IGRAPH_EDRL` error code was deprecated; the DrL algorithm now returns `IGRAPH_FAILURE` when it used to return `IGRAPH_EDRL` (not likely to happen in practice).
- The undocumented function `igraph_dqueue_e()` is now deprecated and replaced by `igraph_dqueue_get()`.
- `igraph_finite()`, `igraph_is_nan()`, `igraph_is_inf()`, `igraph_is_posinf()` and `igraph_is_neginf()` are now deprecated. They were relics from a time when no standard alternatives existed. Use the C99 standard `isfinite()`, `isnan()` and `isinf()` instead.

### Other

- Documentation improvements.

## [0.10.1] - 2022-09-08

### Fixed

- Corrected a regression (compared to igraph 0.9) in weighted clique search functions.
- `igraph_girth()` no longer fails when the graph has no cycles and the `girth` parameter is set to `NULL`.
- `igraph_write_graph_gml()` did not respect entity encoding options when writing the `Creator` line.
- Fixed potential memory leak on out-of-memory condition in `igraph_asymmetric_preference_game()`, `igraph_vs_copy()` and `igraph_es_copy()`.
- Fixed an assertion failure in `igraph_barabasi_game()` and `igraph_barabasi_aging_game()` when passing in negative degree exponents.
- Fixed a compilation failure with some old Clang versions.

### Changed

- `igraph_write_graph_leda()` can now write boolean attributes.

### Other

- Support for ARM64 on Windows.
- Documentation improvements.

## [0.10.0] - 2022-09-05

### Release notes

This release focuses on infrastructural improvements, stability, and making the igraph interface more consistent, more predictable and easier to use. It contains many API-breaking changes and function renamings, in preparation for a future 1.0 release, at which point the API will become stable. Changes in this direction are likely to continue through a 0.11 release. It is recommended that you migrate your code from 0.9 to 0.10 soon, to make the eventual transition to 1.0 easier.

Some of the highlights are:

- A consistent use of `igraph_integer_t` for all indices and most integer quantities, both in the API and internally. This type is 64-bit by default on all 64-bit systems, bringing support for very large graphs with more than 2 billion vertices. Previously, vertex and edge indices were often represented as `igraph_real_t`. The move to an `igraph_integer_t` also implies a change from `igraph_vector_t` to `igraph_vector_int_t` in many functions.
- The random number generation framework has been overhauled. Sampling from the full range of `igraph_integer_t` is now possible. Similarly, the sampling of random reals has been improved to utilize almost the full range of the mantissa of an `igraph_real_t`.
- There is a new fully memory-managed container type for lists of vectors (`igraph_vector_list_t`), replacing most previous uses of the non-managed `igraph_vector_ptr_t`. Functions that previously used `igraph_vector_ptr_t` to return results and relied on the user to manage memory appropriately are now using `igraph_vector_list_t`, `igraph_graph_list_t` or similar and manage memory on their own.
- Some simple graph properties, such as whether a graph contains self-loops or multi-edges, or whether it is connected, are now cached in the graph data structure. Querying these properties for a second time will take constant computational time. The `igraph_invalidate_cache()` function is provided for debugging purposes. It will invalidate all cache entries.
- File format readers are much more robust and more tolerant of invalid input.
- igraph is much more resilient to overflow errors.
- Many improvements to robustness and reliability, made possible by internal refactorings.

### Breaking changes

- igraph now requires CMake 3.18 or later.
- In order to facilitate the usage of graphs with more than 2 billion vertices and edges, we have made the size of the `igraph_integer_t` data type to be 32 bits on 32-bit platforms and 64 bits on 64-bit platforms by default. You also have the option to compile a 32-bit igraph variant on a 64-bit platform by changing the `IGRAPH_INTEGER_SIZE` build variable in CMake to 32.
- `igraph_bool_t` is now a C99 `bool` and not an `int`. Similarly, `igraph_vector_bool_t` now consumes `sizeof(bool)` bytes per entry only, not `sizeof(int)`. The standard constants `true` and `false` may be used for Boolean values for readability.
- The random number generator interface, `igraph_rng_type_t`, has been overhauled. Check the declaration of the type for details.
- The default random number generator has been changed from Mersenne Twister to PCG32.
- Functions related to spectral coarse graining (i.e. all functions starting with `igraph_scg_...`) were separated into a project of its own. If you wish to keep on using these functions, please refer to the repository hosting the spectral coarse graining code at <https://github.com/igraph/igraph-scg> . The spectral coarse graining code was updated to support igraph 0.10.
- Since `igraph_integer_t` aims to be the largest integer size that is feasible on a particular platform, there is no need for generic data types based on `long int` anymore. The `long` variants of generic data types (e.g., `igraph_vector_long_t`) are therefore removed; you should use the corresponding `int` variant instead, whose elements are of type `igraph_integer_t`.
- Generic data types based on `float` were removed as they were not used anywhere in the library.
- Several igraph functions that used to take a `long int` or return a `long int` now take or return an `igraph_integer_t` instead to make the APIs more consistent. Similarly, igraph functions that used `igraph_vector_t` for arguments that take or return _integral_ vectors (e.g., vertex or edge indices) now take `igraph_vector_int_t` instead. Graph-related functions where the API was changed due to this reason are listed below, one by one.
- Similarly, igraph functions that used to accept the `long` variant of a generic igraph data type (e.g., `igraph_vector_long_t`) now take the `int` variant of the same data type.
- The type `igraph_stack_ptr_t` and its associated functions were removed. Use `igraph_vector_ptr_t` and associated functions instead.
- Error handlers should no longer perform a `longjmp()`. Doing so will introduce memory leaks, as resource cleanup is now done in multiple stages, through multiple calls to the error handler. Thus, the error handler should either abort execution immediately (as the default handler does), or report the error, call `IGRAPH_FINALLY_FREE()`, and return normally.
- Most callback functions now return an error code. In previous versions they returned a boolean value indicating whether to terminate the search. A request to stop the search is now indicated with the special return code `IGRAPH_STOP`.
- `igraph_add_edges()` now uses an `igraph_vector_int_t` for its `edges` parameter.
- `igraph_adjacency()` no longer accepts a negative number of edges in its adjacency matrix. When negative entries are found, an error is generated.
- `igraph_adjacency()` gained an additional `loops` argument that lets you specify whether the diagonal entries should be ignored or should be interpreted as raw edge counts or _twice_ the number of edges (which is common in linear algebra contexts).
- `igraph_all_minimal_st_separators()` now returns the separators in an `igraph_vector_int_list_t` containing `igraph_vector_int_t` vectors.
- `igraph_all_st_cuts()` and `igraph_all_st_mincuts()` now return the cuts in an `igraph_vector_int_list_t` containing `igraph_vector_int_t` vectors.
- `igraph_arpack_unpack_complex()` now uses `igraph_integer_t` for its `nev` argument instead of `long int`.
- `igraph_articulation_points()` now uses an `igraph_vector_int_t` to return the list of articulation points, not an `igraph_vector_t`.
- `igraph_assortativity_nominal()` now accepts vertex types in an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_asymmetric_preferennce_game()` now uses an `igraph_vector_int_t` to return the types of the nodes in the generated graph.
- `igraph_atlas()` now uses `igraph_integer_t` for its `number` argument.
- `igraph_automorphism_group()` now returns the generators in an `igraph_vector_int_list_t` instead of a pointer vector containing `igraph_vector_t` objects.
- `igraph_barabasi_game()`, `igraph_barabasi_aging_game()`, `igraph_recent_degree_game()` and `igraph_recent_degree_aging_game()` now use an `igraph_vector_int_t` for the out-degree sequence of the nodes being generated instead of an `igraph_vector_t`.
- `igraph_bfs()` now takes an `igraph_vector_int_t` for its `roots`, `restricted`, `order`, `father`, `pred`, `succ` and `dist` arguments instead of an `igraph_vector_t`.
- `igraph_bfs_simple()` now takes `igraph_vector_int_t` for its `vids`, `layers` and `parents` arguments instead of an `igraph_vector_t`.
- `igraph_bfs_simple()` now returns -1 in `parents` for the root node of the traversal, and -2 for unreachable vertices. This is now consistent with other functions that return a parent vector.
- `igraph_biconnected_components()` now uses an `igraph_vector_int_t` to return the list of articulation points, not an `igraph_vector_t`. Also, the container used for the edges and vertices of the components is now an `igraph_vector_int_list_t` instead of a pointer vector containing `igraph_vector_t` objects.
- `igraph_bipartite_projection()` now uses `igraph_vector_int_t` to return `multiplicity1` and `multiplicity2`, not `igraph_vector_t`.
- `igraph_bridges()` now uses an `igraph_vector_int_t` to return the list of bridges, not an `igraph_vector_t`.
- `igraph_callaway_traits_game()` returns the node types in an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_canonical_permutation()` now uses an `igraph_vector_int_t` for its labeling parameter.
- `igraph_cattribute_list()` now uses `igraph_vector_int_t` to return `gtypes`, `vtypes` and `etypes`.
- `igraph_cited_type_game()` now uses an `igraph_vector_int_t` for its types parameter.
- `igraph_citing_cited_type_game()` now uses an `igraph_vector_int_t` for its
  types parameter.
- `igraph_clique_handler_t` now uses an `igraph_vector_int_t` for its `clique` parameter, and must return an `igraph_error_t`. Use `IGRAPH_STOP` as the return code to terminate the search prematurely. The vector that the handler receives is owned by the clique search routine. If you want to hold on to the vector for a longer period of time, you need to make a copy of it in the handler. Cliques passed to the callback are marked as `const` as a reminder to this change.
- The `res` parameter of `igraph_cliques()` is now an `igraph_vector_int_list_t`.
- Callbacks used by `igraph_cliques_callback()` need to be updated to account for the fact that the callback does not own the clique passed to it any more; the callback needs to make a copy if it wants to hold on to the clique for a longer period of time. If the callback does not need to store the clique, it does not need to do anything any more, and it must not destroy or free the clique.
- `igraph_closeness()` and `igraph_closeness_cutoff()` now use an `igraph_vector_int_t` to return `reachable_count`, not an `igraph_vector_t`.
- `igraph_cohesive_blocks()` now uses an `igraph_vector_int_t` to return the mapping from block indices to parent block indices, and the `cohesion`; also, it uses an `igraph_vector_int_list_t` to return the blocks themselves instead of a pointer vector of `igraph_vector_t`.
- The `igraph_community_eb_get_merges()` bridges parameter now starts the indices into the edge removal vector at 0, not 1.
- The `igraph_community_eb_get_merges()` now reports an error when not all edges in the graph are removed, instead of a nonsensical result.
- `igraph_community_edge_betweenness()` now uses an `igraph_vector_int_t` to return the edge IDs in the order of their removal as well as the list of edge IDs whose removal broke a single component into two.
- `igraph_community_fluid_communities()` does not provide the modularity in a separate output argument any more; use `igraph_modularity()` to retrieve the modularity if you need it.
- `igraph_community_infomap()` now uses `igraph_integer_t` for its `nb_trials` argument.
- `igraph_community_label_propagation()` now uses an `igraph_vector_int_t` for its `initial` parameter. It also takes a `mode` argument that specifies how labels should be propagated along edges (forward, backward or ignoring edge directions).
- `igraph_community_label_propagation()` does not provide the modularity in a separate output argument any more; use `igraph_modularity()` to retrieve the modularity if you need it.
- `igraph_community_leiden()` has an additional parameter to indicate the number of iterations to perform (PR #2177).
- `igraph_community_walktrap()`, `igraph_community_edge_betweenness()`, `igraph_community_eb_get_merges()`, `igraph_community_fastgreedy()`, `igraph_community_to_membership()`, `igraph_le_community_to_membership()`, `igraph_community_leading_eigenvector()` now use an `igraph_vector_int_t` for their `merges` parameter.
- `igraph_community_walktrap()` now uses `igraph_integer_t` for its `steps` argument.
- `igraph_coreness()` now uses an `igraph_vector_int_t` to return the coreness
  values.
- `igraph_create()` now uses an `igraph_vector_int_t` for its `edges` parameter.
- `igraph_create_bipartite()` now uses an `igraph_vector_int_t` for its `edges` parameter.
- `igraph_compose()` now returns the edge maps in an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_count_multiple()` now returns the multiplicities in an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_decompose()` now uses an `igraph_integer_t` for its `maxcompno` and `minelements` arguments instead of a `long int`.
- `igraph_degree()` now uses an `igraph_vector_int_t` to return the degrees. If you need the degrees in a vector containing floating-point numbers instead (e.g., because you want to pass them on to some other function that takes an `igraph_vector_t`), use `igraph_strength()` instead with a null weight vector.
- `igraph_degree_sequence_game()` now takes degree sequences represented as `igraph_vector_int_t` instead of `igraph_vector_t`.
- `igraph_degseq_t`, used by `igraph_degree_sequence_game()`, uses new names for its constants. The old names are deprecated, but retained for compatibility. See `igraph_constants.h` to see which new name corresponds to which old one.
- `igraph_delete_vertices_idx()` now uses `igraph_vector_int_t` vectors to return the mapping and the inverse mapping of old vertex IDs to new ones.
- `igraph_deterministic_optimal_imitation()` now expects the list of strategies in an `igraph_vector_int_t` instead of an `igraph_int_t`.
- `igraph_dfs()` now takes an `igraph_vector_int_t` for its `order`, `order_out`, `father` and `dist` arguments instead of an `igraph_vector_t`. Furthermore, these vectors will contain -2 for vertices that have not been visited; in earlier versions, they used to contain NaN instead. Note that -1 is still used in the `father` vector to indicate the root of a DFS tree.
- `igraph_diameter()` and `igraph_diameter_dijkstra()` now use `igraph_vector_int_t` vectors to return the list of vertex and edge IDs in the diameter.
- `igraph_dominator_tree()` now takes an `igraph_vector_int_t` for its `dom` and `leftout` arguments instead of an `igraph_vector_t`.
- `igraph_dyad_census()` now uses `igraph_real_t` instead of `igraph_integer_t` for its output arguments, and it no longer returns -1 when overflow occurs.
- `igraph_edges()` now takes an `igraph_vector_int_t` for its `edges` argument instead of an `igraph_vector_t`.
- `igraph_es_multipairs()` was removed; you can use the newly added `igraph_es_all_between()` instead.
- `igraph_establishment_game()` now takes an `igraph_vector_int_t` for its `node_type_vec` argument instead of an `igraph_vector_t`.
- `igraph_eulerian_path()` and `igraph_eulerian_cycle()` now use `igraph_vector_int_t` to return the list of edge and vertex IDs participating in an Eulerian path or cycle instead of an `igraph_vector_t`.
- `igraph_feedback_arc_set()` now uses an `igraph_vector_int_t` to return the IDs of the edges in the feedback arc set instead of an `igraph_vector_t`.
- `igraph_get_adjacency()` no longer has the `eids` argument, which would produce an adjacency matrix where non-zero values were 1-based (not 0-based) edge IDs. If you need a matrix with edge IDs, create it manually.
- `igraph_get_adjacency_sparse()` now returns the sparse adjacency matrix in an `igraph_sparsemat_t` structure, and it assumes that the input matrix is _initialized_ for the sake of consistency with other igraph functions.
- `igraph_get_adjacency()` and `igraph_get_adjacency_sparse()` now have a `loops` argument that lets the user specify how loop edges should be handled.
- `igraph_get_edgelist()` now uses an `igraph_vector_int_t` for its `res` parameter.
- `igraph_get_eids()` now uses `igraph_vector_int_t` to return lists of edge IDs and to receive lists of vertex IDs.
- The `path` argument of `igraph_get_eids()` was removed. You can replicate the old behaviour by constructing the list of vertex IDs explicitly from the path by duplicating each vertex in the path except the first and last ones. A helper function called `igraph_expand_path_to_pairs()` is provided to ease the transition.
- `igraph_get_eids_multi()` was removed as its design was fundamentally broken; there was no way to retrieve the IDs of all edges between a specific pair of vertices without knowing in advance how many such edges there are in the graph. Use `igraph_get_all_eids_between()` instead.
- `igraph_get_incidence()` now returns the vertex IDs corresponding to the rows and columns of the incidence matrix as `igraph_vector_int_t`.
- `igraph_get_shortest_path()`, `igraph_get_shortest_path_bellman_ford()` and `igraph_get_shortest_path_dijkstra()` now use `igraph_vector_int_t` vectors to return the list of vertex and edge IDs in the shortest path.
- `igraph_get_shortest_paths()`, `igraph_get_shortest_paths_dijkstra()` and `igraph_get_shortest_paths_bellman_ford()` now use an `igraph_vector_int_t` to return the predecessors and inbound edges instead of an `igraph_vector_long_t`.
- The functions `igraph_get_all_shortest_paths()`, `igraph_get_all_shortest_paths_dijkstra()`, `igraph_get_shortest_paths()`, `igraph_get_shortest_paths_bellman_ford()` and `igraph_get_shortest_paths_dijkstra()` now return paths in an `igraph_vector_int_list_t` instead of a pointer vector containing `igraph_vector_t` objects.
- The vector of parents in `igraph_get_shortest_paths()`, `igraph_get_shortest_paths_bellman_ford()` and `igraph_get_shortest_paths_dijkstra()` now uses -1 to represent the starting vertex, and -2 for unreachable vertices.
- The `maps` parameters in `igraph_get_isomorphisms_vf2()` and `igraph_get_subisomorphisms_vf2()` are now of type `igraph_vector_int_list_t`.
- `igraph_get_stochastic()` now has an additional `weights` argument for edge weights.
- `igraph_get_stochastic_sparse()` now returns the sparse adjacency matrix in an `igraph_sparsemat_t` structure, and it assumes that the input matrix is _initialized_ for the sake of consistency with other igraph functions. It also received an additional `weights` argument for edge weights.
- `igraph_girth()` now uses an `igraph_vector_int_t` for its `circle` parameter.
- `igraph_girth()` now uses `igraph_real_t` as the return value so we can return infinity for graphs with no cycles (instead of zero).
- The `cliques` parameters of type `igraph_vector_ptr_t` in `igraph_graphlets()`, `igraph_graphlets_candidate_basis()` and `igraph_graphlets_project()` were changed to an `igraph_vector_int_list_t`.
- `igraph_hrg_init()` and `igraph_hrg_resize()` now take an `igraph_integer_t` as their size arguments instead of an `int`.
- `igraph_hrg_consensus()` now returns the parent vector in an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_hrg_create()` now takes a vector of probabilities corresponding to the internal nodes of the dendrogram. It used to also take probabilities for the leaf nodes and then ignore them.
- `igraph_hrg_predict()` now uses an `igraph_vector_int_t` for its `edges` parameter.
- `igraph_hrg_sample()` now always samples a single graph only. Use `igraph_hrg_sample_many()` if you need more than one sample, and call `igraph_hrg_fit()` beforehand if you do not have an HRG model but only a single input graph.
- `igraph_hrg_size()` now returns an `igraph_integer_t` instead of an `int`.
- `igraph_incidence()` does not accept negative incidence counts any more.
- `igraph_incident()` now uses an `igraph_vector_int_t` for its `eids` parameter.
- The `res` parameter in `igraph_independent_vertex_sets()` is now an `igraph_vector_int_list_t`.
- `igraph_induced_subgraph_map()` now uses `igraph_vector_int_t` vectors to return the mapping and the inverse mapping of old vertex IDs to new ones.
- `igraph_intersection()` now uses an `igraph_vector_int_t` for its `edge_map1` and `edge_map2` parameters.
- The `edgemaps` parameter of `igraph_intersection_many()` is now an `igraph_vector_int_list_t` instead of a pointer vector.
- `igraph_is_chordal()` now uses an `igraph_vector_int_t` for its `alpha`, `alpham1` and `fill_in` parameters.
- `igraph_is_graphical()` and `igraph_is_bigraphical()` now take degree sequences represented as `igraph_vector_int_t` instead of `igraph_vector_t`.
- `igraph_is_matching()`, `igraph_is_maximal_matching()` and `igraph_maximum_bipartite_matching` now use an `igraph_vector_int_t` to return the matching instead of an `igraph_vector_long_t`.
- `igraph_is_mutual()` has an additional parameter which controls whether directed self-loops are considered mutual.
- The `vids` parameter for `igraph_isoclass_subgraph()` is now an `igraph_vector_int_t` instead of `igraph_vector_t`.
- `igraph_isomorphic_vf2()`, `igraph_get_isomorphisms_vf2_callback()` (which used to be called `igraph_isomorphic_function_vf2()`) and `igraph_isohandler_t` now all use `igraph_vector_int_t` for their `map12` and `map21` parameters.
- The `cliques` parameter of type `igraph_vector_ptr_t` in `igraph_largest_cliques()` was changed to an `igraph_vector_int_list_t`.
- The `res` parameters of type `igraph_vector_ptr_t` in `igraph_largest_independent_vertex_sets()` and `igraph_largest_weighted_cliques()` were changed to an `igraph_vector_int_list_t`.
- The dimension vector parameter for `igraph_square_lattice()` (used to be `igraph_lattice()`) is now an `igraph_vector_int_t` instead of `igraph_vector_t`.
- The maxiter parameter of `igraph_layout_bipartite()` is now an `igraph_integer_t` instead of `long int`.
- The fixed parameter of `igraph_layout_drl()` and `igraph_layout_drl_3d()` was removed as it has never been implemented properly.
- The width parameter of `igraph_layout_grid()` is now an `igraph_integer_t` instead of `long int`.
- The width and height parameters of `igraph_layout_grid_3d()` are now `igraph_integer_t` instead of `long int`.
- The dimension parameter of `igraph_layout_mds()` is now an `igraph_integer_t` instead of `long int`.
- The `roots` and `rootlevel` parameters of `igraph_layout_reingold_tilford()` are now `igraph_vector_int_t` instead of `igraph_vector_t`.
- The `roots` and `rootlevel` parameters of `igraph_layout_reingold_tilford_circular()` are now `igraph_vector_int_t` instead of `igraph_vector_t`.
- The order parameter of `igraph_layout_star()` is now an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- The maxiter parameter of `igraph_layout_sugiyama()` is now an `igraph_integer_t` instead of `long int`. Also, the function now uses an `igraph_vector_int_t` for its `extd_to_orig_eids` parameter.
- The shifts parameter of `igraph_lcf_vector()` is now an `igraph_vector_int_t` instead of an `igraph_vector_t`.
- `igraph_matrix_minmax()`, `igraph_matrix_which_minmax()`, `igraph_matrix_which_min()` and `igraph_matrix_which_max()` no longer return an error code. The return type is now `void`. These functions never fail.
- `igraph_maxflow()` now uses an `igraph_vector_int_t` for its `cut`, `partition` and `partition2` parameters.
- The `igraph_maxflow_stats_t` struct now contains `igraph_integer_t` values instead of `int` ones.
- The `res` parameters in `igraph_maximal_cliques()` and `igraph_maximal_cliques_subset()` are now of type `igraph_vector_int_list_t`.
- Callbacks used by `igraph_maximal_cliques_callback()` need to be updated to account for the fact that the callback does not own the clique passed to it any more; the callback needs to make a copy if it wants to hold on to the clique for a longer period of time. If the callback does not need to store the clique, it does not need to do anything any more, and it must not destroy or free the clique.
- The `res` parameter in `igraph_maximal_independent_vertex_sets()` is now an `igraph_vector_int_list_t`.
- `igraph_maximum_cardinality_search()` now uses an `igraph_vector_int_t` for its `alpha` and `alpham1` arguments.
- `igraph_mincut()` now uses an `igraph_vector_int_t` for its `cut`, `partition` and `partition2` parameters.
- `igraph_moran_process()` now expects the list of strategies in an `igraph_vector_int_t` instead of an `igraph_int_t`.
- Motif callbacks of type `igraph_motifs_handler_t` now take an `igraph_vector_int_t` with the vertex IDs instead of an `igraph_vector_t`, and use `igraph_integer_t` for the isoclass parameter.
- Motif functions now use `igraph_integer_t` instead of `int` for their `size` parameter.
- `igraph_neighborhood_size()` now uses an `igraph_vector_int_t` for its `res` parameter.
- The `res` parameter of `igraph_neighborhood()` is now an `igraph_vector_int_list_t`.
- `igraph_neighbors()` now uses an `igraph_vector_int_t` for its `neis` parameter.
- `igraph_permute_vertices()` now takes an `igraph_vector_int_t` as the permutation vector.
- `igraph_power_law_fit()` does not calculate the p-value automatically any more because the previous estimation method did not match the results from the original paper of Clauset, Shalizi and Newman (2009) and the implementation of the method outlined in the paper runs slower than the previous naive estimate. A separate function named `igraph_plfit_result_calculate_p_value()` is now provided for calculating the p-value. The automatic selection of the `x_min` cutoff also uses a different method than earlier versions. As a consequence, results might be slightly different if you used tests where the `x_min` cutoff was selected automatically. The new behaviour is now consistent with the defaults of the underlying `plfit` library.
- `igraph_preference_game()` now uses an `igraph_vector_int_t` to return the types of the nodes in the generated graph.
- `igraph_random_walk()` now uses an `igraph_vector_int_t` for its results. Also, the function now takes both vertices and edges as parameters. It can return IDs of vertices and/or edges on the walk. The function now takes weights as a parameter to support weighted graphs.
- `igraph_random_edge_walk()` now uses an `igraph_vector_int_t` for its `edgewalk` parameter.
- `igraph_read_graph_dimacs_flow()` now uses an `igraph_vector_int_t` for its label parameter.
- `igraph_read_graph_graphml()` now uses `igraph_integer_t` for its `index` argument.
- `igraph_read_graph_pajek()` now creates a Boolean `type` attribute for bipartite graphs. Previously it created a numeric attribute.
- `igraph_realize_degree_sequence()` now uses an `igraph_vector_int_t` for its `outdeg` and `indeg` parameters.
- `igraph_reindex_membership()` now uses an `igraph_vector_int_t` for its `new_to_old` parameter.
- `igraph_rng_seed()` now requires an `igraph_uint_t` as its seed argument. RNG implementations are free to use only the lower bits of the seed if they do not support 64-bit seeds.
- `igraph_rngtype_rand` (i.e. the RNG that is based on BSD `rand()`) was removed due to poor statistical properties that sometimes resulted in weird artifacts like all-even "random" numbers when igraph's usage patterns happened to line up with the shortcomings of the `rand()` generator in a certain way.
- `igraph_roulette_wheel_imitation()` now expects the list of strategies in an `igraph_vector_int_t` instead of an `igraph_int_t`.
- `igraph_similarity_dice_pairs()` now uses an `igraph_vector_int_t` for its `pairs` parameter.
- `igraph_similarity_jaccard_pairs()` now uses an `igraph_vector_int_t` for its `pairs` parameter.
- `igraph_simple_interconnected_islands_game()` does not generate multi-edges between islands any more.
- `igraph_sort_vertex_ids_by_degree()` and `igraph_topological_sorting()` now use an `igraph_vector_int_t` to return the vertex IDs instead of an `igraph_vector_t`.
- `igraph_spanning_tree()`, `igraph_minimum_spanning_tree()` and `igraph_random_spanning_tree()` now all use an `igraph_vector_int_t` to return the vector of edge IDs in the spanning tree instead of an `igraph_vector_t`.
- `igraph_sparsemat_cholsol()`, `igraph_sparsemat_lusol()`, `igraph_sparsemat_symbqr()` and `igraph_sparsemat_symblu()` now take an `igraph_integer_t` as their `order` parameter.
- `igraph_sparsemat_count_nonzero()` and `igraph_sparsemat_count_nonzerotol()` now return an `igraph_integer_t`.
- `igraph_sparsemat_is_symmetric()` now returns an error code and the result itself is provided in an output argument.
- The `values` argument of `igraph_sparsemat_transpose()` was removed; now the function always copies the values over to the transposed matrix.
- `igraph_spmatrix_t` and related functions were removed as they mostly duplicated functionality that was already present in `igraph_sparsemat_t`. Functions that used `igraph_spmatrix_t` in the library now use `igraph_sparsemat_t`.
- `igraph_stochastic_imitation()` now expects the list of strategies in an `igraph_vector_int_t` instead of an `igraph_int_t`.
- `igraph_st_mincut()` now uses an `igraph_vector_int_t` for its `cut`, `partition` and `partition2` parameters.
- `igraph_st_vertex_connectivity()` now ignores edges between source and target for `IGRAPH_VCONN_NEI_IGNORE`
- `igraph_strvector_get()` now returns strings in the return value, not in an output argument.
- `igraph_subcomponent()` now uses an `igraph_integer_t` for the seed vertex instead of an `igraph_real_t`. It also uses an `igraph_vector_int_t` to return the list of vertices in the same component as the seed vertex instead of an `igraph_vector_t`.
- `igraph_subisomorphic_vf2()`, `igraph_get_subisomorphisms_vf2_callback()` (which used to be called `igraph_subisomorphic_function_vf2()`) and `igraph_isomorphic_bliss()` now all use `igraph_vector_int_t` for their `map12` and `map21` parameters.
- The `maps` parameters in `igraph_subisomorphic_lad()`, `igraph_get_isomorphisms_vf2()` and `igraph_get_subisomorphisms_vf2()` are now of type `igraph_vector_int_list_t`.
- `igraph_subisomorphic_lad()` now uses an `igraph_vector_int_t` for its `map` parameter. Also, its `domains` parameter is now an `igraph_vector_int_list_t` instead of a pointer vector containing `igraph_vector_t` objects.
- `igraph_unfold_tree()` now uses an `igraph_vector_int_t` for its `vertex_index` and `roots` parameters.
- `igraph_union()` now uses an `igraph_vector_int_t` for its `edge_map1` and `edge_map2` parameters.
- The `edgemaps` parameter of `igraph_union_many()` is now an `igraph_vector_int_list_t` instead of a pointer vector.
- `igraph_vector_init_copy()` was refactored to take _another_ vector that the newly initialized vector should copy. The old array-based initialization function is now called `igraph_vector_init_array()`.
- `igraph_vector_ptr_init_copy()` was renamed to `igraph_vector_ptr_init_array()` for the sake of consistency.
- `igraph_vs_vector()`, `igraph_vss_vector()` and `igraph_vs_vector_copy()` now all take an `igraph_vector_int_t` as the vector of vertex IDs, not an `igraph_vector_t`. Similarly, `igraph_vs_as_vector()` now returns the vector of matched vertex IDs in an `igraph_vector_int_t`, not an `igraph_vector_t`.
- The `res` parameter of `igraph_weighted_cliques()` is now an `igraph_vector_int_list_t`.
- `igraph_write_graph_dimacs_flow()` now uses `igraph_integer_t` for the source and target vertex index instead of a `long int`.
- `igraph_vector_*()`, `igraph_matrix_*()`, `igraph_stack_*()`, `igraph_array_*()` and several other generic igraph data types now use `igraph_integer_t` for indexing, _not_ `long int`. Please refer to the headers for the exact details; the list of affected functions is too large to include here.
- `igraph_vector_minmax()` and `igraph_vector_which_minmax()` no longer return an error code. The return type is now `void`. These functions never fail.
- `igraph_vector_order()` was removed; use `igraph_vector_int_pair_order()` instead. (The original function worked for vectors containing integers only).
- `igraph_vector_resize_min()` and `igraph_matrix_resize_min()` no longer return an error code (return type is now `void`). The vector or matrix is always left in a consistent state by these functions, with all data intact, even if releasing unused storage is not successful.
- `igraph_vector_qsort_ind()` and its variants now take an `igraph_order_t` enum instead of a boolean to denote whether the order should be ascending or descending.
- `igraph_weighted_adjacency()` now returns the weights in a separate vector instead of storing it in a vertex attribute. The reason is twofold: first, the previous solution worked only with the C attribute handler (not the ones from the higher-level interfaces), and second, it wasn't consistent with other igraph functions that use weights provided as separate arguments.
- The `loops` argument of `igraph_weighted_adjacency()` was converted to an `igraph_loops_t` for the sake of consistency with `igraph_adjacency()` and `igraph_get_adjacency()`.
- `igraph_write_graph_gml()` takes an additional bitfield parameter controlling some aspects of writing the GML file.
- The `add_edges()` function in the attribute handler now takes an `igraph_vector_int_t` for its `edges` parameter instead of an `igraph_vector_t`. The `add_vertices()` function now takes an `igraph_integer_t` for the vertex count instead of a `long int`. The `combine_vertices()` and `combine_edges()` functions now take an `igraph_vector_ptr_t` containing vectors of type `igraph_vector_int_t` in their `merges` parameters. The `get_info()` function now uses `igraph_vector_int_t` to return the types of the graph, vertex and edge attribute types. The `permute_vertices()` and `permute_edges()` functions in the attribute handler tables now take an `igraph_vector_int_t` instead of an `igraph_vector_t` for the index vectors. These are relevant only to maintainers of higher level interfaces to igraph; they should update their attribute handlers accordingly.
- igraph functions that interface with external libraries such as BLAS or LAPACK may now fail if the underlying BLAS or LAPACK implementation cannot handle the size of input vectors or matrices (BLAS and LAPACK are usually limited to vectors whose size fits in an `int`). `igraph_blas_dgemv()` and `igraph_blas_dgemv_array()` thus now return an `igraph_error_t`, which may be set to `IGRAPH_EOVERFLOW` if the input vectors or matrices are too large.
- Functions that used an `igraph_vector_t` to represent cluster size and cluster membership now use an `igraph_vector_int_t` instead. These are:
  - `igraph_connected_components()` (used to be `igraph_clusters()` in 0.9 and before)
  - `igraph_community_eb_get_merges()`
  - `igraph_community_edge_betweenness()`
  - `igraph_community_fastgreedy()`
  - `igraph_community_fluid_communities()`
  - `igraph_community_infomap()`
  - `igraph_community_label_propagation()`
  - `igraph_community_leading_eigenvector()`
  - `igraph_community_leiden()`
  - `igraph_community_multilevel()`
  - `igraph_community_optimal_modularity()`
  - `igraph_community_spinglass()`
  - `igraph_community_spinglass_single()`
  - `igraph_community_to_membership()`
  - `igraph_community_walktrap()`
  - `igraph_compare_communities()`
  - `igraph_le_community_to_membership()`
  - `igraph_modularity()`
  - `igraph_reindex_membership()`
  - `igraph_split_join_distance()`
  - `igraph_community_multilevel()` additionally uses a `igraph_matrix_int_t` instead of `igraph_matrix_t()` for its memberships parameter.
- `IGRAPH_TOTAL` was removed from the `igraph_neimode_t` enum; use the equivalent `IGRAPH_ALL` instead.

### Added

- A new integer type, `igraph_uint_t` has been added. This is the unsigned pair of `igraph_integer_t` and they are always consistent in size.
- A new container type, `igraph_vector_list_t` has been added, replacing most uses of `igraph_vector_ptr_t` in the API where it was used to hold a variable-length list of vectors. The type contains `igraph_vector_t` objects, and it is fully memory managed (i.e. its contents do not need to be allocated and destroyed manually). There is also a variant named `igraph_vector_int_list_t` for vectors of `igraph_vector_int_t` objects.
- A new container type, `igraph_matrix_list_t` has been added, replacing most uses of `igraph_vector_ptr_t` in the API where it was used to hold a variable-length list of matrices. The type contains `igraph_matrix_t` objects, and it is fully memory managed (i.e. its contents do not need to be allocated and destroyed manually).
- A new container type, `igraph_graph_list_t` has been added, replacing most uses of `igraph_vector_ptr_t` in the API where it was used to hold a variable-length list of graphs. The type contains `igraph_t` objects, and it is fully memory managed (i.e. its contents do not need to be allocated and destroyed manually).
- The vector container type, `igraph_vector_t`, has been extended with a new variant whose functions all start with `igraph_vector_fortran_int_...`. This vector container can be used for interfacing with Fortran code as it guarantees that the integers in the vector are compatible with Fortran integers. Note that `igraph_vector_int_t` is not suitable any more, as the elements of `igraph_vector_int_t` are of type `igraph_integer_t`, whose size may differ on 32-bit and 64-bit platforms, depending on how igraph was compiled.
- `igraph_adjlist_init_from_inclist()` to create an adjacency list from an already existing incidence list by resolving edge IDs to their corresponding endpoints. This function is useful for algorithms when both an adjacency and an incidence list are needed and they should be in the same order.
- `igraph_almost_equals()` and `igraph_cmp_epsilon()` to compare floating point numbers with a relative tolerance.
- `igraph_betweenness_subset()` and `igraph_edge_betweenness_subset()` calculate betweenness and edge betweenness scores using shortest paths between a subset of vertices only (#1711, thanks to @guyroznb)
- `igraph_blas_dgemm()` to multiply two matrices.
- `igraph_calloc()` and `igraph_realloc()` are now publicly exposed; these functions provide variants of `calloc()` and `realloc()` that can safely be deallocated within igraph functions.
- `igraph_circulant()` to create circulant graphs (#1856, thanks to @Gomango999).
- `igraph_complex_almost_equals()` to compare complex numbers with a relative tolerance.
- `igraph_eccentricity_dijkstra()` finds the longest weighted path length among all shortest paths between a set of vertices.
- `igraph_enter_safelocale()` and `igraph_exit_safelocale()` for temporarily setting the locale to C. Foreign format readers and writers require a locale which uses a decimal point instead of decimal comma.
- `igraph_es_all_between()` to create an edge selector that selects all edges between a pair of vertices.
- `igraph_full_multipartite()` generates full multipartite graphs (a generalization of bipartite graphs to multiple groups).
- `igraph_fundamental_cycles()` computes a fundamental cycle basis (experimental).
- `igraph_generalized_petersen()` to create generalized Petersen graphs (#1844, thanks to @alexsyou).
- `igraph_get_all_eids_between()` returns the IDs of all edges between a pair of vertices.
- `igraph_get_k_shortest_paths()` finds the k shortest paths between a source and a target vertex.
- `igraph_get_laplacian()` and `igraph_get_laplacian_sparse()` return the Laplacian matrix of the graph as a dense or sparse matrix, with various kinds of normalizations. They replace the now-deprecated `igraph_laplacian()` function. This makes the API consistent with `igraph_get_adjacency()` and `igraph_get_adjacency_sparse()`.
- `igraph_get_widest_path()`, `igraph_get_widest_paths()`, `igraph_widest_path_widths_dijkstra()` and `igraph_widest_path_widths_floyd_warshall()` to find widest paths (#1893, thanks to @Gomango999).
- `igraph_graph_center()` finds the central vertices of the graph. The central vertices are the ones having a minimum eccentricity (PR #2084, thanks to @pradkrish).
- `igraph_graph_count()` returns the number of unlabelled graphs on a given number of vertices. It is meant to find the maximum isoclass value.
- `igraph_has_mutual()` checks if a directed graph has any mutual edges.
- `igraph_heap_clear()` and `igraph_heap_min_clear()` remove all elements from an `igraph_heap_t` or an `igraph_heap_min_t`, respectively.
- `igraph_invalidate_cache()` invalidates all cached graph properties, forcing their recomputation next time they are requested. This function should not be needed in everyday usage, but may be useful in debugging and benchmarking.
- `igraph_is_forest()` to check whether a graph is a forest (#1888, thanks to @rohitt28).
- `igraph_is_acyclic()` to check whether a graph is acyclic (#1945, thanks to @borsgeorgica).
- `igraph_is_perfect()` to check whether a graph is a perfect graph (#1730, thanks to @guyroznb).
- `igraph_hub_and_authority_scores()` calculates the hub and authority scores of a graph as a matching pair.
- `igraph_layout_umap()` and `igraph_layout_umap_3d()` to lay out a graph in 2D or 3D space using the UMAP dimensionality reduction algorithm.
- `igraph_local_scan_subset_ecount()` counts the number of edges in induced subgraphs from a subset of vertices.
- `igraph_matrix_view_from_vector()` allows interpreting the data stored in a vector as a matrix of the specified size.
- `igraph_minimum_cycle_basis()` computes an unweighted minimum cycle basis (experimental).
- `igraph_pseudo_diameter()` and `igraph_pseudo_diameter_dijkstra()` to determine a lower bound for the diameter of a graph (unweighted or weighted).
- `igraph_regular_tree()` creates a regular tree where all internal vertices have the same total degree.
- `igraph_rngtype_pcg32` and `igraph_rngtype_pcg64` implement 32-bit and 64-bit variants of the PCG random number generator.
- `igraph_rng_get_pois()` generates random variates from the Poisson distribution.
- `igraph_roots_for_tree_layout()` computes a set of roots suitable for a nice tree layout.
- `igraph_spanner()` calculates a spanner of a graph with a given stretch factor (#1752, thanks to @guyroznb)
- `igraph_sparse_adjacency()` and `igraph_sparse_weighted_adjacency()` construct graphs from (weighted) sparse matrices.
- `igraph_sparsemat_get()` to retrieve a single element of a sparse matrix.
- `igraph_sparsemat_normalize_rows()` and `igraph_sparsemat_normalize_cols()` to normalize sparse matrices row-wise or column-wise.
- `igraph_stack_capacity()` to query the capacity of a stack.
- `igraph_strvector_capacity()` returns the maximum number of strings that can be stored in a string vector without reallocating the memory block holding the pointers to the individual strings.
- `igraph_strvector_merge()` moves all strings from one string vector to the end of another without re-allocating them.
- `igraph_strvector_push_back_len()` adds a new string to the end of a string vector and allows the user to specify the length of the string being added.
- `igraph_strvector_reserve()` reserves space for a given number of string pointers in a string vector.
- `igraph_symmetric_tree()` to create a tree with the specified number of branches at each level (#1859, thanks to @YuliYudith and @DoruntinaM).
- `igraph_trussness()` calculates the trussness of each edge in the graph (#1034, thanks to @alexperrone)
- `igraph_turan()` generates Turán graphs (#2088, thanks to @pradkrish)
- `igraph_vector_all_almost_e()`, `igraph_vector_complex_all_almost_e()`, `igraph_matrix_all_almost_e()`, `igraph_matrix_complex_all_almost_e()` for elementwise comparisons of floating point vectors and matrices with a relative tolerance.
- `igraph_vector_complex_zapsmall()` and `igraph_matrix_complex_zapsmall()` for replacing small components of complex vector or matrix elements with exact zeros.
- `igraph_vector_lex_cmp_untyped()` and `igraph_vector_colex_cmp_untyped()` for lexicographic and colexicographic comparison of vectors, similarly to `igraph_vector_lex_cmp()` and `igraph_vector_colex_cmp()`. The difference between the two variants is that the untyped versions declare the vectors as `const void*`, making the functions suitable as comparators for `qsort()`.
- `igraph_vector_permute()` functions to permute a vector based on an index vector.
- `igraph_vector_ptr_sort_ind()` to obtain an index vector that would sort a vector of pointers based on some comparison function.
- `igraph_vector_range()` to fill an existing vector with a range of increasing numbers.
- `igraph_vector_remove_fast()` functions to remove an item from a vector by swapping it with the last element and then popping it off. It allows one to remove an item from a vector in constant time if the order of items does not matter.
- `igraph_vertex_path_from_edge_path()` converts a sequence of edge IDs representing a path to an equivalent sequence of vertex IDs that represent the vertices the path travelled through.
- `igraph_vs_range()`, `igraph_vss_range()`, `igraph_es_range()` and `igraph_ess_range()` create vertex and edge sequences from C-style intervals (closed from the left, open from the right).
- `igraph_wheel()` to create a wheel graph (#1938, thanks to @kwofach).

### Removed

- `igraph_adjlist_remove_duplicate()`, `igraph_betweenness_estimate()`, `igraph_closeness_estimate()`, `igraph_edge_betweenness_estimate()`, `igraph_inclist_remove_duplicate()`, `igraph_is_degree_sequence()` and `igraph_is_graphical_degree_sequence()` were deprecated earlier in 0.9.0 and are now removed in this release.
- `igraph_dnorm()`, `igraph_strvector_move_interval()`, `igraph_strvector_permdelete()` and `igraph_strvector_remove_negidx()` were removed. These are not breaking changes as the functions were never documented, they were only exposed from one of the headers.
- `igraph_eigen_laplacian()`, `igraph_es_fromto()` and `igraph_maximum_matching()` were removed. These are not breaking changes either as the functions were never implemented, they returned an error code unconditionally.

### Changed

- `igraph_degree_sequence_game()` now supports an additional method, `IGRAPH_DEGSEQ_EDGE_SWITCHING_SIMPLE`, an edge-switching MCMC sampler.
- `igraph_get_adjacency()` and `igraph_get_adjacency_sparse()` now count loop edges _twice_ in undirected graphs when using `IGRAPH_GET_ADJACENCY_BOTH`. This is to ensure consistency with `IGRAPH_GET_ADJACENCY_UPPER` and `IGRAPH_GET_ADJACENCY_LOWER` such that the sum of the upper and the lower triangle matrix is equal to the full adjacency matrix even in the presence of loop edges.
- `igraph_matrix_print()` and `igraph_matrix_fprint()` functions now align columns when printing.
- `igraph_read_graph_gml()` now supports graph attributes (in addition to vertex and edge attributes).
- `igraph_read_graph_gml()` now uses NaN as the default numerical attribute values instead of 0.
- The Pajek parser in `igraph_read_graph_pajek()` is now less strict and accepts more files.
- `igraph_ring()` no longer simplifies its result when generating a one- or two-vertex graph. The one-cycle has a self-loop and the undirected two-cycle has parallel edges.
- `igraph_vector_view()` now allows `data` to be `NULL` in the special case when `length == 0`.
- `igraph_version()` no longer returns an error code.
- `igraph_write_graph_gml()` uses the `creator` parameter in a different way: the supplied string is now written into the Creator line as-is instead of being appended to a default value.
- `igraph_write_graph_gml()` skips writing NaN values. These two changes ensure consistent round-tripping.
- `igraph_write_graph_gml()` and `igraph_read_graph_gml()` now have limited support for entity encoding.
- `igraph_write_graph_ncol()` now preserves the edge ordering of the graph when writing an NCOL file.
- igraph functions that take an ARPACK options object now also accept `NULL` in place of an options object, and they will fall back to using a default object provided by `igraph_arpack_options_get_default()`.
- Foreign format readers now present more informative error messages.
- The default tolerance of the zapsmall functions is now `eps^(2/3)` instead of `eps^(1/2)` where eps is the machine epsilon of `igraph_real_t`.
- It is now possible to override the uniform integer and the Poisson samplers in the random number generator interface.

### Fixed

- When an error occurs during parsing DL, GML, NCOL, LGL or Pajek files, line numbers are now reported correctly.
- The GraphML parser does not print to stderr any more in case of encoding errors and other error conditions originating from the underlying `libxml2` library.
- The GraphML parser would omit some edges and vertices when reading files with custom attribute types, such as those produced by yEd. This is now corrected.
- The GML parser no longer mixes up Inf and NaN and -Inf now works.
- The GML parser now supports nodes with no id field.
- The GML parser now performs more stringent checks on the input file, such as verifying that `id`, `source`, `target` and `directed` fields are not duplicated.
- The core data structures (vector, etc.) have overflow checks now.
- Deterministic graph generators, as well as most random ones, have overflow checks now.
- Graphs no longer lose all their attributes after calling `igraph_contract_vertices()`.
- `igraph_hrg_init()` does not throw an assertion error anymore for zero vertices.
- `igraph_matrix_complex_create()` and `igraph_matrix_complex_create_polar()` now set their sizes correctly.
- `igraph_random_walk()` took one fewer step than specified.
- `igraph_sparsemat_getelements_sorted()` did not sort the elements for triplet matrices correctly; this is fixed now.
- `igraph_write_graph_gml()` no longer produces corrupt output when some string attribute values contain `"` characters.

### Deprecated

- `igraph_clusters()` has been renamed to `igraph_connected_components()`; the old name is deprecated and will be removed in 0.11.
- `igraph_complex_eq_tol()` is now deprecated in favour of `igraph_complex_almost_equals()`.
- `igraph_get_sparsemat()` is deprecated in favour of `igraph_get_adjacency_sparse()`, and will be removed in 0.11. Note that `igraph_get_adjacency_sparse()` takes an _initialized_ sparse matrix as input, unlike `igraph_get_sparsemat()` which takes an uninitialized one.
- `igraph_get_stochastic_sparsemat()` is deprecated in favour of `igraph_get_stochastic_sparse()`, and will be removed in 0.11. Note that `igraph_get_stochastic_sparse()` takes an _initialized_ sparse matrix as input, unlike `igraph_get_stochastic_sparsemat()`, which takes an uninitialized one.
- `igraph_isomorphic_34()` has been deprecated in favour of `igraph_isomorphic()`. Note that `igraph_isomorphic()` calls an optimized version for directed graphs of size 3 and 4, and undirected graphs with 3-6 vertices, so there is no need for a separate function.
- `igraph_laplacian()` is now deprecated; use `igraph_get_laplacian()` or `igraph_get_laplacian_sparse()` depending on whether you need a dense or a sparse matrix.
- `igraph_lattice()` has been renamed to `igraph_square_lattice()` to indicate that this function generates square lattices only. The old name is deprecated and will either be removed in 0.11 or will be changed to become a generic lattice generator that also supports other types of lattices.
- `igraph_local_scan_neighborhood_ecount()` is now deprecated in favour of `igraph_local_scan_subset_ecount()`.
- `igraph_matrix_all_e_tol()` is now deprecated in favour of `igraph_matrix_all_almost_e()`.
- `igraph_matrix_copy()` is now deprecated; use `igraph_matrix_init_copy()` instead. The new name emphasizes that the function _initializes_ the first argument instead of expecting an already-initialized target matrix. The old name will be removed in 0.11.
- `igraph_matrix_e()` and `igraph_matrix_e_ptr()` have been renamed to `igraph_matrix_get()` and `igraph_matrix_get_ptr()`. The old names are deprecated and will be removed in 0.11.
- `igraph_random_edge_walk()` has been deprecated by `igraph_random_walk()` to support edges and/or vertices for the random walk in a single function. It will be removed in 0.11.
- `igraph_sparsemat_copy()`, `igraph_sparsemat_diag()` and `igraph_sparsemat_eye()` have been renamed to `igraph_sparsemat_init_copy()`, `igraph_sparsemat_init_diag()` and `igraph_sparsemat_init_eye()` to indicate that they _initialize_ a new sparse matrix. The old names are deprecated and will be removed in 0.11.
- `igraph_strvector_add()` has been renamed to `igraph_strvector_push_back()` for the sake of consistency with other vector-like data structures; the old name is deprecated and will be removed in 0.11.
- `igraph_strvector_copy()` has been renamed to `igraph_strvector_init_copy()` for the sake of consistency with other vector-like data structures; the old name is deprecated and will be removed in 0.11.
- `igraph_strvector_get()` now returns a `const char*` and not a `char*` to indicate that you are not supposed to modify the string in the vector directly. If you do want to modify it and you are aware of the implications (i.e. the new string must not be longer than the original one), you can cast away the constness of the return value before modifying it.
- `igraph_strvector_set2()` has been renamed to `igraph_strvector_set_len()`; the old name is deprecated and will be removed in 0.11.
- `igraph_tree()` has been renamed to `igraph_kary_tree()`; the old name is deprecated and will be removed in 0.11.
- `igraph_vector_e()` and `igraph_vector_e_ptr()` have been renamed to `igraph_vector_get()` and `igraph_vector_get_ptr()`. The old names are deprecated and will be removed in 0.11.
- `igraph_vector_e_tol()` is now deprecated in favour of `igraph_vector_all_almost_e()`.
- `igraph_vector_copy()` is now deprecated; use `igraph_vector_init_copy()` instead. The new name emphasizes that the function _initializes_ the first argument instead of expecting an already-initialized target vector. The old name will be removed in 0.11.
- `igraph_vector_init_seq()` is now deprecated in favour of `igraph_vector_init_range()`, which uses C-style intervals (closed from the left and open from the right).
- `igraph_vs_seq()`, `igraph_vss_seq()`, `igraph_es_seq()` and `igraph_ess_seq()` are now deprecated in favour of `igraph_vs_range()`, `igraph_vss_range()`, `igraph_es_range()` and `igraph_ess_range()` because these use C-style intervals (closed from the left, open from the right).
- `igraph_write_graph_dimacs()` has been renamed to `igraph_write_graph_dimacs_flow()`; the old name is deprecated and might be re-used as a generic DIMACS writer in the future. Also, the function now uses `igraph_integer_t` as the source and target vertex IDs instead of a `long int`.
- `igraph_zeroin()` is deprecated and will be removed in 0.11, with no replacement. The function is not graph-related and was never part of the public API.
- The macros `igraph_Calloc`, `igraph_Realloc` and `igraph_Free` have been deprecated in favour of `IGRAPH_CALLOC`, `IGRAPH_REALLOC` and `IGRAPH_FREE` to simplify the API. The deprecated variants will be removed in 0.11.

### Other

- Documentation improvements.
- Support for Intel's LLVM-based compiler.

## [0.9.10] - 2022-09-02

### Added

- `igraph_reverse_edges()` reverses the specified edges in the graph while preserving all attributes.

### Changed

- The `IGRAPH_ARPACK_PROD` error code is no longer used. Instead, the specific error encountered while doing matrix multiplication is reported.
- XML external entities are not resolved any more when parsing GraphML files to prevent XML external entity injection (XXE) attacks. Standard XML entities like `&lt;` or `&quot;` still work.

### Fixed

- Fixed incorrect results from `igraph_local_scan_1_ecount()` when the graph was directed but the mode was `IGRAPH_ALL` and some nodes had loop edges. See issue #2092.
- Fixed incorrect counting of self-loops in `igraph_local_scan_neighborhood_ecount()` when the graph was undirected.
- In some rare edge cases, `igraph_pagerank()` with the ARPACK method and `igraph_hub_score()` / `igraph_authority_score()` could return incorrect results. The problem could be detected by checking that the returned eigenvalue is not negative. See issue #2090.
- `igraph_permute_vertices()` now checks for out-of-range indices and duplicates in the permutation vector.
- `igraph_create()` now checks for non-finite vertex indices in the edges vector.
- `igraph_eigenvector_centrality()` would return incorrect scores when some weights were negative.
- `igraph_es_seq()` and `igraph_ess_seq()` did not include the `to` vertex in the sequence.
- `igraph_eit_create()` and `igraph_vit_create()` now check that all edge/vertex indices are in range when creating iterators from sequence-type selectors.
- `igraph_grg_game()` now validates its arguments.
- `igraph_layout_drl()` and its 3D version now validate their inputs.
- `igraph_layout_kamada_kawai()`, `igraph_layout_fruchterman_reingold()`, `igraph_layout_drl()`, as well as their 3D versions now check for non-positive weights.
- `igraph_asymmetric_preference_game()` interpreted its `type_dist_matrix` argument incorrectly.
- Fixed incorrect result of `igraph_community_spinglass()` for null and singleton graphs.
- `igraph_layout_gem()` does not crash any more for graphs with only a single vertex.
- `igraph_bridges()` no longer uses recursion and thus is no longer prone to stack overflow.
- Include paths of dependent packages would be specified incorrectly in some environments.

### Other

- Documentation improvements.

## [0.9.9] - 2022-06-04

### Changed

- `igraph_community_walktrap()` now uses double precision floating point operations internally instead of single precision.
- In `igraph_community_leiden()`, the `nb_clusters` output parameter is now optional (i.e. it can be `NULL`).
- `igraph_read_graph_graphml()` no longer attempts to temporarily set the C locale, and will therefore not work correctly if the current locale uses a decimal comma.

### Fixed

- `igraph_community_walktrap()` would return an invalid `modularity` vector when the `merges` matrix was not requested.
- `igraph_community_walktrap()` would return a `modularity` vector that was too long for disconnected graphs. This would cause a failure in some weighted graphs when the `membership` vector was requested.
- `igraph_community_walktrap()` now checks the weight vector: only non-negative weights are accepted, and all vertices must have non-zero strength.
- `igraph_community_walktrap()` now returns a modularity score of NaN for graphs with no edges.
- `igraph_community_fast_greedy()` now returns a modularity score of NaN for graphs with no edges.
- `igraph_community_edge_betweenness()` now returns a modularity vector with a single NaN entry for graph with no edges. Previously it returned a zero-length vector.
- `igraph_community_leading_eigenvector()` does not ignore non-ARPACK-related errors from `igraph_arpack_rssolve()` any more.
- `igraph_preference_game()` now works correctly when `fixed_size` is true and
  `type_dist` is not given; earlier versions had a bug where more than half of
  the vertices mistakenly ended up in group 0.
- Fixed a memory leak in `igraph_hrg_fit()` when using `start=1`.
- `igraph_write_graph_dot()` now outputs NaN values unchanged.
- `igraph_write_graph_dot()` no longer produces invalid DOT files when empty string attributes are present.
- `igraph_layout_fruchterman_reingold()` and `igraph_layout_kamada_kawai()`, as well as their 3D versions, did not respect vertex coordinate bounds (`xmin`, `xmax`, etc.) when minimum values were large or maximum values were small. This is now fixed.
- The initial coordinates of the Kamada-Kawai layout (`igraph_layout_kamada_kawai()` and `igraph_layout_kamada_kawai_3d()`) are chosen to be more in line with the original publication, improving the stability of the result. See isse #963. This changes the output of the function for the same graph, compared with previous versions. To obtain the same layout, initialize coordinates with `igraph_layout_circle()` (in 2D) or `igraph_layout_sphere()` (in 3D).
- Improved numerical stability in Kamada-Kawai layout.
- Corrected a problem in the calculation of displacements in `igraph_layout_fruchterman_reingold()` and its 3D version. This fixes using the "grid" variant of the algorithm on disconnected graphs.
- `igraph_sumtree_search()` would consider search intervals open on the left and closed on the right, contrary to the documentation. This is now corrected to closed on the left and open on the right. In some cases this lead to a zero-weight element being returned for a zero search value. See issue #2080.

### Other

- Greatly improved error reporting from foregin format parsers.
- Documentation improvements.

## [0.9.8] - 2022-04-08

### Fixed

- Assertion failure in `igraph_bfs()` when an empty `roots` or `restricted` vector was provided.
- `igraph_diversity()` now returns 0 for degree-1 vertices. Previously it incorrectly returned NaN or +-Inf depending on roundoff errors.
- `igraph_community_walktrap()` does not crash any more when provided with
  `modularity=NULL` and `membership=NULL`.

### Other

- Documentation improvements.

## [0.9.7] - 2022-03-16

### Changed

- `igraph_get_all_shortest_paths_dijsktra()` now uses tolerances when comparing path
  lengths, and is thus robust to numerical roundoff errors.
- `igraph_vector_*_swap` and `igraph_matrix_swap` now take O(1) instead of O(n) and accept all sizes.

### Fixed

- NCOL and LGL format writers no longer accept "name" and "weight" attributes
  of invalid types.
- The LGL writer could not access numerical weight attributes, potentially leading
  to crashes.
- External PLFIT libraries and their headers are now detected at their standard
  installation location.
- `igraph_vector_init()` no longer accepts negative vector sizes.
- `igraph_assortativity_nominal()` crashed on the null graph.
- Label propagation now ensures that all labels are dominant.
- Fixed incorrect partition results for walktrap algorithm (issue #1927)
- Negative values returned by `igraph_rng_get_integer()` and `RNG_INTEGER()` were incorrect,
  one larger than they should have been.
- `igraph_community_walktrap()` now checks its `steps` input argument.
- The first modularity value reported by `igraph_community_walktrap()` was
  incorrect (it was always zero). This is now fixed.
- `igraph_correlated_game()` would return incorrect results, or exhaust the memory,
  for most input graphs that were not generated with `igraph_erdos_renyi_game_gnp()`.
- `igraph_community_label_propagation` incorrectly did not result in all labels being dominant (issue #1963, fixed in PR #1966).

### Other

- The C attribute handler now verifies attribute types when retrieving attributes.
- Documentation improvements.

## [0.9.6] - 2022-01-05

- Isomorphism class functions (`igraph_isoclass()`, `igraph_isoclass_subgraph()`,
  `igraph_isoclass_create`) and motif finder functions (`igraph_motifs_randesu()`,
  `igraph_motifs_randesu_estimate()`, `igraph_motifs_randesu_callback()`) now
  support undirected (sub)graphs of sizes 5 and 6. Previsouly only sizes 3 and 4
  were supported.

### Fixed

- igraph would not build with MinGW when using the vendored GLPK and enabling TLS.
- Removed some uses of `abort()` from vendored libraries, which could unexpectedly
  shut down the host language of igraph's high-level interfaces.
- `igraph_community_label_propagation()` no longer leaves any vertices unlabeled
  when they were not reachable from any labeled ones, i.e. the returned membership
  vector is guaranteed not to contain negative values (#1853).
- The Kamada-Kawai layout is now interruptible.
- The Fruchterman-Reingold layout is now interruptible.
- Fixed a bug in `igraph_cmp_epsilon()` that resulted in incorrect results for
  edge betweenness calculations in certain rare cases with x87 floating point
  math when LTO was also enabled (#1894).
- Weighted clique related functions now fall back to the unweighted variants
  when a null vertex weight vector is given to them.
- `igraph_erdos_renyi_game_(gnm|gnp)` would not produce self-loops for the singleton
  graph.
- Fixed a bug in `igraph_local_efficiency()` that sometimes erroneously
  reported zero as the local efficiency of a vertex in directed graphs.
- `igraph_vector_update()` (and its type-specific variants) did not check for
  memory allocation failure.
- Fixed a potential crash in the GraphML reader that would be triggered by some
  invalid GraphML files.

### Other

- `igraph_is_tree()` has improved performance and memory usage.
- `igraph_is_connected()` has improved performance when checking weak connectedness.
- Improved error handling in `igraph_maximal_cliques()` and related functions.
- The build system now checks that GLPK is of a compatible version (4.57 or later).
- The vendored `plfit` package was updated to 0.9.3.
- You can now build igraph with an external `plfit` instead of the vendored one.
- Documentation improvements.

## [0.9.5] - 2021-11-11

### Fixed

- `igraph_reindex_membership()` does not allow negative membership indices any more.

- `igraph_rewire_directed_edges()` now generates multigraphs when edge directions
  are ignored, to make it consistent with the directed case.

- Fixed a bug in `igraph_gomory_hu_tree()` that returned only the equivalent flow
  tree instead of the cut tree (#1810).

- Fixed a bug in the `IGRAPH_TO_UNDIRECTED_COLLAPSE` mode of
  `igraph_to_undirected()` that provided an incorrect merge vector to the
  attribute handler, leading to problems when edge attributes were merged
  using an attribute combination (#1814).

- Fixed the behaviour of the `IGRAPH_ENABLE_LTO` option when it was set to
  `AUTO`; earlier versions had a bug where `AUTO` simply checked whether LTO
  is supported but then did not use LTO even if it was supported.

- When using igraph from a CMake project, it is now checked that the project has
  the C++ language enabled. This is necessary for linking to igraph with CMake.

### Other

- Improved the root selection method for disconnected graphs in the
  Reingold-Tilford layout (#1836). The new root selection method provides
  niceer results if the graph is not a tree, although it is still recommended
  to use the Sugiyama layout instead, unless the input graph is _almost_ a
  tree, in which case Reingold-Tilfold may still be preferred.

- `igraph_decompose()` is now much faster for large graphs containing many
  isolates or small components (#960).

- `igraph_largest_cliques()` and `igraph_clique_number()` were re-written to
  use `igraph_maximal_cliques_callback()` so they are much faster now (#804).

- The vendored GLPK has been upgraded to GLPK 5.0.

- Documentation improvements.

## [0.9.4] - 2021-05-31

### Changed

- Unweighted transitivity (i.e. clustering coefficient) calculations now ignore multi-edges and edge directions instead of rejecting multigraphs and directed graphs.
- `igraph_transitivity_barrat()` now returns an error code if the input graph has multiple edges (which is not handled correctly by the implementation yet).

### Fixed

- `igraph_local_scan_k_ecount()` now handles loops correctly.
- `igraph_transitivity_avglocal_undirected()` is no longer slower than `igraph_transitivity_local_undirected()`.
- Worked around an invalid warning issued by Clang 9.0 when compiling with OpenMP.

### Other

- Documentation improvements.

## [0.9.3] - 2021-05-05

### Added

- OpenMP is now enabled and used by certain functions (notably PageRank calculation) when the compiler supports it. Set `IGRAPH_OPENMP_SUPPORT=OFF` at configuration time to disable this.

### Fixed

- `igraph_get_incidence()` no longer reads and writes out of bounds when given a non-bipartite graph, but gives a warning and ignores edges within a part.
- `igraph_dyad_census()` no longer reports an overflow on singleton graphs, and handles loops and multigraphs correctly. Undirected graphs are handled consistently and will no longer give a warning.
- `igraph_vector_lex_cmp()` and `igraph_vector_colex_cmp()` dereferenced their arguments only once instead of twice, and therefore did not work with `igraph_vector_ptr_sort()`.
- `igraph_maximal_cliques_subset()` and `igraph_transitivity_barrat()` corrupted the error handling stack ("finally stack") under some circumstances.
- CMake package files did not respect `CMAKE_INSTALL_LIBDIR`. This only affected Linux distributions which install into `lib64` or other locations instead of `lib`.
- The parser sources could not be generated when igraph was in a location that contained spaces in its path.
- igraph no longer links to the math library (`libm`) when this is not necessary.
- `_CRT_SECURE_NO_WARNINGS` is now defined during compilation to enable compatibility with UWP.
- Fixed a compilation issue on MSYS / MinGW when link-time optimization was enabled and the `MSYS Makefiles` CMake generator was used. Some source files in igraph were renamed as a consequence, but these should not affect users of the library.

### Deprecated

- `igraph_rng_min()` is now deprecated; assume a constant zero as its return value if you used this function in your own code.

### Other

- Updated the vendored CXSparse library to version 3.2.0

## [0.9.2] - 2021-04-14

### Added

- CMake package files are now installed with igraph. This allows `find_package(igraph)` to find igraph and detect the appropriate compilation options for projects that link to it.

### Fixed

- igraph can now be used as a CMake subproject in other CMake-based projects.
- The documentaton can now be built from the release tarball.
- Configuration will no longer fail when the release tarball is extracted into a subdirectory of an unrelated git repository.
- The generated pkg-config file was incorrect when `CMAKE_INSTALL_<dir>` variables were absolute paths.
- On Unix-like systems, the library name is now `libigraph.so.0.0.0`, as it used to be for igraph 0.8 and earlier.
- Fixed a return type mismatch in parser sources, and fixed some warnings with recent versions of gcc.
- Fixed a bug in `igraph_get_shortest_paths_dijkstra()` and `igraph_get_shortest_paths_bellman_ford()` that returned incorrect results for unreachable vertices.

### Other

- Improved installation instructions and tutorial.

## [0.9.1] - 2021-03-23

### Added

- `igraph_vector_lex_cmp()` and `igraph_vector_colex_cmp()` for lexicographic
  and colexicographic comparison of vectors. These functions may also be used
  for sorting.

### Changed

- `igraph_community_multilevel()` is now randomized (PR #1696, thanks to Daniel Noom).

### Fixed

- CMake settings that controlled the library installation directory name, such as `CMAKE_INSTALL_LIBDIR`, were not respected.
- Under some conditions, the generated pkg-config file contained an incorrect include directory path.
- The following functions were not exported from the shared library: `igraph_subcomponent()`, `igraph_stack_ptr_free_all()`, `igraph_stack_ptr_destroy_all()`, `igraph_status_handler_stderr()`, `igraph_progress_handler_stderr()`.
- Built-in random number generators (`igraph_rngtype_mt19937`, `igraph_rngtype_rand`, `igraph_rngtype_glibc2`) were not exported from the shared library.
- `igraph_layout_graphopt()` no longer rounds the `spring_length` parameter to an integer.
- `igraph_get_all_shortest_paths_dijkstra()` no longer modifies the `res` vector's item destructor.
- `igraph_get_shortest_path_bellman_ford()` did not work correctly when calculating paths to all vertices.
- `igraph_arpack_rnsolve()` checks its parameters more carefully.
- `igraph_community_to_membership()` does not crash anymore when `csize` is requested but `membership` is not.
- `igraph_citing_cited_type_game()`: fixed memory leaks (PR #1700, thanks to Daniel Noom).
- `igraph_transitivity_undirected()`, `igraph_transitivity_avglocal_undirected()` and `igraph_transitivity_barrat()` no longer trigger an assertion failure when used with the null graph (PRs #1709, #1710).
- `igraph_(personalized_)pagerank()` would return incorrect results for weighted multigraphs with fewer than 128 vertices when using `IGRAPH_PAGERANK_ALGO_PRPACK`.
- `igraph_diversity()` now checks its input more carefully, and throws an error when the input graph has multi-edges or is directed.
- `igraph_shortest_paths_johnson()` would return incorrect results when the `to` argument differed from `from` (thanks to Daniel Noom).
- `igraph_is_graphical()` would fail to set the result variable for certain special degree sequences in the undirected simple graph case.
- Non-maximal clique finding functions would sometimes return incomplete results when finding more than 2147483647 (i.e. 2^31 - 1) cliques.
- GLPK internal errors no longer crash igraph.
- Fixed some potential memory leaks that could happen on error conditions or when certain functions were interrupted.
- When testing a DLL build on Windows, the `PATH` was sometimes not set correctly, causing the tests to fail (PR #1692).
- When compiling from the git repository (as opposed to the release tarball), the build would fail with recent versions of `bison` and `flex`.

### Other

- Documentation improvements.
- Much faster documentation builds.
- Allow using a pre-generated `arith.h` header for f2c when cross-compiling; see the Installation section of the documentation.
- The `IGRAPH_ENABLE_LTO` build option now supports the `AUTO` value, which uses LTO only if the compiler supports it. Warning: CMake may not always be able to detect that LTO is not fully supported. Therefore, the default setting is `OFF`.
- The following functions are now interruptible: `igraph_grg_game()`, `igraph_sbm_game()`, `igraph_barabasi_game()`, `igraph_barabasi_aging_game()`.
- Functions that use GLPK, such as `igraph_feedback_arc_set()` and `igraph_community_optimal_modularity()` are now interruptible.
- Add support for older versions of Clang that do not recognize the `-Wno-varargs` flag.

### Acknowledgments

- Big thanks to Daniel Noom for continuing to expand the test suite and discovering and fixing several bugs in the process!

## [0.9.0] - 2021-02-16

### Added

- Eulerian paths/cycles (PR #1346):
  - `igraph_is_eulerian()` finds out whether an Eulerian path/cycle exists.
  - `igraph_eulerian_path()` returns an Eulerian path.
  - `igraph_eulerian_cycle()` returns an Eulerian cycle.
- Efficiency (PR #1344):
  - `igraph_global_efficiency()` computes the global efficiency of a network.
  - `igraph_local_efficiency()` computes the local efficiency around each vertex.
  - `igraph_average_local_efficiency()` computes the mean local efficiency.
- Degree sequences (PR #1445):
  - `igraph_is_graphical()` checks if a degree sequence has a realization as a simple or multigraph, with or without self-loops.
  - `igraph_is_bigraphical()` checks if two degree sequences have a realization as a bipartite graph.
  - `igraph_realize_degree_sequence()` now supports constructing non-simple graphs as well.
- There is a new fatal error handling mechanism (PR #1548):
  - `igraph_set_fatal_handler()` sets the fatal error handler. It is the only function in this functionality group that is relevant to end users.
  - The macro `IGRAPH_FATAL()` and the functions `igraph_fatal()` and `igraph_fatalf()` raise a fatal error. These are for internal use.
  - `IGRAPH_ASSERT()` is a replacement for the `assert()` macro. It is for internal use.
  - `igraph_fatal_handler_abort()` is the default fatal error handler.
- The new `IGRAPH_WARNINGF`, `IGRAPH_ERRORF` and `IGRAPH_FATALF` macros provide warning/error reporting with `printf`-like syntax. (PR #1627, thanks to Daniel Noom!)
- `igraph_average_path_length_dijkstra()` computes the mean shortest path length in weighted graphs (PR #1344).
- `igraph_get_shortest_paths_bellman_ford()` computes the shortest paths (including the vertex and edge IDs along the paths) using the Bellman-Ford algorithm (PR #1642, thanks to Guy Rozenberg). This makes it possible to calculate the shortest paths on graphs with negative edge weights, which was not possible before with Dijkstra's algorithm.
- `igraph_get_shortest_path_bellman_ford()` is a wrapper for `igraph_get_shortest_paths_bellman_ford()` for the single path case.
- `igraph_is_same_graph()` cheks that two labelled graphs are the same (PR #1604).
- Harmonic centrality (PR #1583):
  - `igraph_harmonic_centrality()` computes the harmonic centrality of vertices.
  - `igraph_harmonic_centrality_cutoff()` computes the range-limited harmonic centrality.
- Range-limited centralities, currently equivalent to the old functions with names ending in `_estimate` (PR #1583):
  - `igraph_closeness_cutoff()`.
  - `igraph_betweenness_cutoff()`.
  - `igraph_edge_betweenness_cutoff()`.
- `igraph_vector_is_any_nan()` checks if any elements of an `igraph_vector_t` is NaN.
- `igraph_inclist_size()` returns the number of vertices in an incidence list.
- `igraph_lazy_adjlist_size()` returns the number of vertices in a lazy adjacency list.
- `igraph_lazy_inclist_size()` returns the number of vertices in a lazy incidence list.
- `igraph_bfs_simple()` now provides a simpler interface to the breadth-first search functionality.

### Changed

- igraph now uses a CMake-based build sysyem.
- GMP support can no longer be disabled. When GMP is not present on the system, igraph will use an embedded copy of Mini-GMP (PR #1549).
- Bliss has been updated to version 0.75. Bliss functions are now interruptible. Thanks to Tommi Junttila for making this possible!
- Adjacency and incidence lists:
  - `igraph_adjlist_init()` and `igraph_lazy_adjlist_init()` now require the caller to specify what to do with loop and multiple edges.
  - `igraph_inclist_init()` and `igraph_lazy_inclist_init()` now require the caller to specify what to do with loop edges.
  - Adjacency and incidence lists now use `igraph_vector_int_t` consistently.
- Community detection:
  - `igraph_community_multilevel()`: added resolution parameter.
  - `igraph_community_fluid_communities()`: graphs with no vertices or with one vertex only are now supported; they return a trivial partition.
- Modularity:
  - `igraph_modularity()` and `igraph_modularity_matrix()`: added resolution parameter.
  - `igraph_modularity()` and `igraph_modularity_matrix()` now support the directed version of modularity.
  - `igraph_modularity()` returns NaN for graphs with no edges to indicate that the modularity is not well-defined for such graphs.
- Centralities:
  - `cutoff=0` is no longer interpreted as infinity (i.e. no cutoff) in `betweenness`, `edge_betweenness` and `closeness`. If no cutoff is desired, use a negative value such as `cutoff=-1`.
  - The `nobigint` argument has been removed from `igraph_betweenness()`, `igraph_betweenness_estimate()` and `igraph_centralization_betweenness()`, as it is not longer needed. The current implementation is more accurate than the old one using big integers.
  - `igraph_closeness()` now considers only reachable vertices during the calculation (i.e. the closeness is calculated per-component in the undirected case) (PR #1630).
  - `igraph_closeness()` gained two additional output parameters, `reachable_count` and `all_reachable`, returning the number of reached vertices from each vertex, as well as whether all vertices were reachable. This allows for computing various generalizations of closeness for disconnected graphs (PR #1630).
  - `igraph_pagerank()`, `igraph_personalized_pagerank()` and `igraph_personalized_pagerank_vs()` no longer support the `IGRAPH_PAGERANK_ALGO_POWER` method. Their `options` argument now has type `igraph_arpack_options_t *` instead of `void *`.
- Shortest paths (PR #1344):
  - `igraph_average_path_length()` now returns the number of disconnected vertex pairs in the new `unconn_pairs` output argument.
  - `igraph_diameter()` now return the result as an `igraph_real_t` instead of an `igraph_integer_t`.
  - `igraph_average_path_length()` and `igraph_diameter()` now return `IGRAPH_INFINITY` when `unconn=FALSE` and the graph is not connected. Previously they returned the number of vertices.
- Trait-based random graph generators:
  - `igraph_callaway_traits_game()` and `igraph_establishment_game()` now have an optional output argument to retrieve the generated vertex types.
  - `igraph_callaway_traits_game()` and `igraph_establishment_game()` now allow omitting the type distribution vector, in which case they assume a uniform distribution.
  - `igraph_asymmetric_preference_game()` now accept a different number of in-types and out-types.
- `igraph_subisomorphic_lad()` now supports graphs with self-loops.
- `igraph_is_chordal()` and `igraph_maximum_cardinality_search()` now support non-simple graphs and directed graphs.
- `igraph_realize_degree_sequence()` has an additional argument controlling whether multi-edges or self-loops are allowed.
- `igraph_is_connected()` now returns false for the null graph; see <https://github.com/igraph/igraph/issues/1538> for the reasoning behind this decision.
- `igraph_lapack_ddot()` is renamed to `igraph_blas_ddot()`.
- `igraph_to_directed()`: added RANDOM and ACYCLIC modes (PR #1511).
- `igraph_topological_sorting()` now issues an error if the input graph is not acyclic. Previously it issued a warning.
- `igraph_vector_(which_)(min|max|minmax)()` now handles NaN elements.
- `igraph_i_set_attribute_table()` is renamed to `igraph_set_attribute_table()`.
- `igraph_i_sparsemat_view()` is renamed to `igraph_sparsemat_view()`.

### Deprecated

- `igraph_is_degree_sequence()` and `igraph_is_graphical_degree_sequence()` are deprecated in favour of the newly added `igraph_is_graphical()`.
- `igraph_closeness_estimate()` is deprecated in favour of the newly added `igraph_closeness_cutoff()`.
- `igraph_betweenness_estimate()` and `igraph_edge_betweenness_estimate()` are deprecated in favour of the newly added `igraph_betweenness_cutoff()` and `igraph_edge_betweenness_cutoff()`.
- `igraph_adjlist_remove_duplicate()` and `igraph_inclist_remove_duplicate()` are now deprecated in favour of the new constructor arguments in `igraph_adjlist_init()` and `igraph_inclist_init()`.

### Removed

- The following functions, all deprecated in igraph 0.6, have been removed (PR #1562):
  - `igraph_adjedgelist_init()`, `igraph_adjedgelist_destroy()`, `igraph_adjedgelist_get()`, `igraph_adjedgelist_print()`, `igraph_adjedgelist_remove_duplicate()`.
  - `igraph_lazy_adjedgelist_init()`, `igraph_lazy_adjedgelist_destroy()`, `igraph_lazy_adjedgelist_get()`, `igraph_lazy_adjedgelist_get_real()`.
  - `igraph_adjacent()`.
  - `igraph_es_adj()`.
  - `igraph_subgraph()`.
- `igraph_pagerank_old()`, deprecated in 0.7, has been removed.
- `igraph_vector_bool` and `igraph_matrix_bool` functions that relied on inequality-comparing `igraph_bool_t` values are removed.

### Fixed

- Betweenness calculations are no longer at risk from integer overflow.
- The actual cutoff distance used in closeness calculation was one smaller than the `cutoff` parameter. This is corrected (PR #1630).
- `igraph_layout_gem()` was not interruptible; now it is.
- `igraph_barabasi_aging_game()` now checks its parameters more carefully.
- `igraph_callaway_traits_game()` and `igraph_establishment_game()` now check their parameters.
- `igraph_lastcit_game()` checks its parameters more carefully, and no longer crashes with zero vertices (PR #1625).
- `igraph_cited_type_game()` incorrectly rounded the attractivity vector entries to integers.
- `igraph_residual_graph()` now returns the correct _residual_ capacities; previously it wrongly returned the original capacities (PR #1598).
- `igraph_psumtree_update()` now checks for negative values and NaN.
- `igraph_communities_spinglass()`: fixed several memory leaks in the `IGRAPH_SPINCOMM_IMP_NEG` implementation.
- `igraph_incident()` now returns edges in the same order as `igraph_neighbors()`.
- `igraph_modularity_matrix()` returned incorrect results for weighted graphs. This is now fixed. (PR #1649, thanks to Daniel Noom!)
- `igraph_lapack_dgetrf()` would crash when passing `NULL` for its `ipiv` argument (thanks for the fix to Daniel Noom).
- Some `igraph_matrix` functions would fail to report errors on out-of-memory conditions.
- `igraph_maxdegree()` now returns 0 for the null graph or empty vector set. Previously, it did not handle this case.
- `igraph_vector_bool_all_e()` now considers all nonzero (i.e. "true") values to be the same.
- PageRank (PR #1640):
  - `igraph_(personalized_)pagerank(_vs)()` now check their parameters more carefully.
  - `igraph_personalized_pagerank()` no longer modifies its `reset` parameter.
  - `igraph_(personalized_)pagerank(_vs)`: the `IGRAPH_PAGERANK_ALGO_ARPACK` method now handles self-loops correctly.
  - `igraph_personalized_pagerank(_vs)()`: the result retuned for edgeless or all-zero-weight graphs with the `IGRAPH_PAGERANK_ALGO_ARPACK` ignored the personalization vector. This is now corrected.
  - `igraph_personalized_pagerank(_vs)()` with a non-uniform personalization vector, a disconnected graph and the `IGRAPH_PAGERANK_ALGO_PRPACK` method would return results that were inconsistent with `IGRAPH_PAGERANK_ALGO_ARPACK`. This happened because PRPACK always used a uniform reset distribution when the random walk got stuck in a sink vertex. Now it uses the user-specified reset distribution for this case as well.
- Fixed crashes in several functions when passing a weighted graph with zero edges (due to `vector_min` being called on the zero-length weight vector).
- Fixed problems in several functions when passing in a graph with zero vertices.
- Weighted betweenness, closeness, PageRank, shortest path calculations and random walk functions now check if any weights are NaN.
- Many functions now reject input arguments containing NaN values.
- Compatibility with the PGI compiler.

### Other

- Documentation improvements.
- Improved error and warning messages.
- More robust error handling.
- General code cleanup to reduce the number of compiler warnings.
- igraph's source files have been re-organized for better maintainability.
- Debugging aid: When igraph is build with AddressSanitizer, the default error handler prints a stack trace before exiting.
- igraph can now be built with an external CXSparse library.
- The references to igraph source files in error and warning messages are now always relative to igraph's base directory.
- When igraph is built as a shared library, only public symbols are exported even on Linux and macOS.

### Acknowledgments

- Thanks to Daniel Noom for significantly expanding igraph's test coverage and exposing several issues in the process!

## [0.8.5] - 2020-12-07

### Changed

- `igraph_write_graph_pajek()`: the function now always uses the platform-native line endings (CRLF on Windows, LF on Unix and macOS). Earlier versions tried to enforce Windows line endings, but this was error-prone, and since all recent versions of Pajek support both line endings, enforcing Windows line endings is not necessary any more.

### Fixed

- Fixed several compilation issues with MINGW32/64 (PR #1554)
- `igraph_layout_davidson_harel()` was not interruptible; now it is.
- Added a missing memory cleanup call in `igraph_i_cattribute_combine_vertices()`.
- Fixed a few memory leaks in test cases.

## [0.8.4] - 2020-11-24

### Fixed

- `igraph_i_cattribute_combine_vertices()`: fixed invalid cleanup code that eventually filled up the "finally" stack when combining vertices with attributes extensively.
- `igraph_hrg_sample()`: fixed incorrect function prototype
- `igraph_is_posinf()` and `igraph_is_neginf()`: fixed incorrect result on platforms where the sign of the result of `isinf()` is not indicative of the sign of the input.
- Fixed building with vendored LAPACK and external BLAS
- Fixed building with XCode 12.2 on macOS

### Other

- Documentation improvements
- General code cleanup to reduce the number of compiler warnings

## [0.8.3] - 2020-10-02

### Added

- `igraph_vector_binsearch_slice()` performs binary search on a sorted slice of a vector.

### Changed

- `igraph_eigenvector_centrality()` assumes the adjacency matrix of undirected graphs to have twice the number of self-loops for each vertex on the diagonal. This makes the results consistent between an undirected graph and its directed equivalent when each edge is replaced by a mutual edge pair.

### Fixed

- `igraph_isomorphic()` now verifies that the input graphs have no multi-edges (PR #1464).
- `igraph_difference()` was creating superfluous self loops (#597).
- `igraph_count_multiple()` was giving incorrect results for self-loops in directed graph (PR #1399).
- `igraph_betweenness_estimate()`: fixed incorrect results with finite cutoff (PR #1392).
- `igraph_count_multiple()` was giving incorrect results for self-loops in directed graph (PR #1399).
- `igraph_eigen_matrix_symmetric()`: fixed incorrect matrix multiplication (PR #1379).
- Corrected several issues that could arise during an error condition (PRs #1405, #1406, #1438).
- `igraph_realize_degree_sequence()` did not correctly detect some non-graphical inputs.
- `igraph_is_graphical_degree_sequence()`: fixed incorrect results in undirected case (PR #1441).
- `igraph_community_leiden()`: fixed incorrect result when self-loops are present (PR #1476).
- `igraph_eigenvector_centrality()`: fixed incorrect value for isolated vertices in weighted graphs.
- `igraph_eigenvector_centrality()`: corrected the handling of self-loops.
- `igraph_layout_reingold_tilford()`: fixed an issue where branches of the tree would sometimes overlap.

### Other

- `igraph_degree_sequence_game()`: improved performance with `IGRAPH_DEGSEQ_SIMPLE_NO_MULTIPLE_UNIFORM` method.
- Improved the robustness of the test suite.
- Documentation improvements.
- Improved error and warning messages.
- Improved compatibility with recent versions of Microsoft Visual C.

## [0.8.2] - 2020-04-28

### Changed

- Improved argument checking: `igraph_all_st_mincuts()` and `igraph_sir()`
- Improved interruptibility: `igraph_sir()`

### Fixed

- `igraph_community_leiden()`: fixed crash when interrupting
- The tests are now more robust. Some incorrect test failures were fixed when
  running on i386 architecture, or when using different versions of external
  dependencies.

### Other

- Improved error messages from `igraph_sir()`.
- Improved compatibility with more recent versions of Microsoft Visual C.

## [0.8.1] - 2020-03-13

### Changed

- Improved interruptability: `igraph_degree_sequence_game()`
- Improved argument checking: `igraph_forest_fire_game()`
- Updated the plfit library to version 0.8.1

### Fixed

- `igraph_community_edge_betweenness()`: fix for graphs with no edges (PR #1312)
- `igraph_bridges()` now handles multigraphs correctly (PR #1335)
- `igraph_avg_nearest_neighbor_degree()`: fix for memory leak in weighted case (PR #1339)
- `igraph_community_leiden()`: fix crash bug (PR #1357)

### Other

- Included `ACKOWLEDGEMENTS.md`
- Documentation improvements

## [0.8.0] - 2020-01-29

### Added

- Trees
  - `igraph_to_prufer()` and `igraph_from_prufer()` convert labelled trees to/from Prüfer sequences
  - `igraph_tree_game()` samples uniformly from the set of labelled trees
  - `igraph_is_tree()` checks if a graph is a tree
  - `igraph_random_spanning_tree()` picks a spanning tree of a graph uniformly at random
  - `igraph_random_edge_walk()` returns the indices of edges traversed by a random walk; useful for multigraphs

- Community detection
  - `igraph_community_fluid_communities()` detects communities based on interacting fluids
  - `igraph_community_leiden()` detects communities with the Leiden method

- Cliques
  - `igraph_maximal_cliques_hist()` counts maximal cliques of each size
  - `igraph_maximal_cliques_callback()` calls a function for each maximal clique
  - `igraph_clique_size_hist()` counts cliques of each size
  - `igraph_cliques_callback()` calls a function for each clique
  - `igraph_weighted_cliques()` finds weighted cliques in graphs with integer vertex weights
  - `igraph_weighted_clique_number()` computes the weighted clique number
  - `igraph_largest_weighted_cliques()` finds the largest weighted cliques

- Graph generators
  - `igraph_hsbm_game()` for a hierarchical stochastic block model
  - `igraph_hsbm_list_game()` for a more general hierarchical stochastic block model
  - `igraph_correlated_game()` generates pairs of correlated random graphs by perturbing existing adjacency matrix
  - `igraph_correlated_pair_game()` generates pairs of correlated random graphs
  - `igraph_tree_game()` samples uniformly from the set of labelled trees
  - `igraph_dot_product_game()` generates a random dot product graph
  - `igraph_realize_degree_sequence()` creates a single graph with a given degree sequence (Havel-Hakimi algorithm)

- Graph embeddings
  - `igraph_adjacency_spectral_embedding()` and `igraph_laplacian_spectral_embedding()` provide graph embedddings
  - `igraph_dim_select()` provides dimensionality selection for singular values using profile likelihood

- Isomorphism
  - `igraph_automorphism_group()` computes the generators of the automorphism group of a simple graph
  - `igraph_simplify_and_colorize()` encodes edge and self-loop multiplicities into edge and vertex colors; use in conjunction with VF2 to test isomorphism of non-simple graphs

- Other
  - `igraph_bridges()` finds edges whose removal would disconnect a graph
  - `igraph_vertex_coloring_greedy()` computes a vertex coloring using a greedy algorithm
  - `igraph_rewire_directed_edges()` randomly rewires only the starting points or only the endpoints of directed edges
  - Various `igraph_local_scan_*` functions provide local counts and statistics of neighborhoods
  - `igraph_sample_sphere_surface()` samples points uniformly from the surface of a sphere
  - `igraph_sample_sphere_volume()` samples points uniformly from the volume of a sphere
  - `igraph_sample_dirichlet()` samples points from a Dirichlet distribution
  - `igraph_malloc()`, to be paired with the existing `igraph_free()`

### Changed

- `igraph_degree_sequence_game()`: new method added for uniform sampling: `IGRAPH_DEGSEQ_SIMPLE_NO_MULTIPLE_UNIFORM`
- `igraph_modularity_matrix()`: removed `membership` argument (PR #1194)
- `igraph_avg_nearest_neighbor_degree()`: added `mode` and `neighbor_degree_mode` arguments (PR #1214).
- `igraph_get_all_simple_paths()`: added `cutoff` argument (PR #1232).
- `igraph_unfold_tree()`: no longer preserves edge ordering of original graph
- `igraph_decompose()`: support strongly connected components
- `igraph_isomorphic_bliss()`, `igraph_canonical_permutation()`, `igraph_automorphisms()`: added additional arguments to support vertex colored graphs (PR #873)
- `igraph_extended_chordal_ring`: added argument to support direction (PR #1096), and fixed issue #1093.

### Other

- The [Bliss isomorphism library](http://www.tcs.hut.fi/Software/bliss/) was updated to version 0.73. This version adds support for vertex colored and directed graphs.
- igraph now uses the high-performance [Cliquer library](https://users.aalto.fi/~pat/cliquer.html) to find (non-maximal) cliques
- Provide proper support for Windows, using `__declspec(dllexport)` and `__declspec(dllimport)` for `DLL`s and static usage by using `#define IGRAPH_STATIC 1`.
- Provided integer versions of `dqueue` and `stack` data types.

[1.0.1]: https://github.com/igraph/igraph/compare/1.0.0..1.0.1
[1.0.0]: https://github.com/igraph/igraph/compare/0.10.17..1.0.0
[0.10.17]: https://github.com/igraph/igraph/compare/0.10.16..0.10.17
[0.10.16]: https://github.com/igraph/igraph/compare/0.10.15..0.10.16
[0.10.15]: https://github.com/igraph/igraph/compare/0.10.13..0.10.15
[0.10.13]: https://github.com/igraph/igraph/compare/0.10.12..0.10.13
[0.10.12]: https://github.com/igraph/igraph/compare/0.10.11..0.10.12
[0.10.11]: https://github.com/igraph/igraph/compare/0.10.10..0.10.11
[0.10.10]: https://github.com/igraph/igraph/compare/0.10.9..0.10.10
[0.10.9]: https://github.com/igraph/igraph/compare/0.10.8..0.10.9
[0.10.8]: https://github.com/igraph/igraph/compare/0.10.7..0.10.8
[0.10.7]: https://github.com/igraph/igraph/compare/0.10.6..0.10.7
[0.10.6]: https://github.com/igraph/igraph/compare/0.10.5..0.10.6
[0.10.5]: https://github.com/igraph/igraph/compare/0.10.4..0.10.5
[0.10.4]: https://github.com/igraph/igraph/compare/0.10.3..0.10.4
[0.10.3]: https://github.com/igraph/igraph/compare/0.10.2..0.10.3
[0.10.2]: https://github.com/igraph/igraph/compare/0.10.1..0.10.2
[0.10.1]: https://github.com/igraph/igraph/compare/0.10.0..0.10.1
[0.10.0]: https://github.com/igraph/igraph/compare/0.9.10..0.10.0
[0.9.10]: https://github.com/igraph/igraph/compare/0.9.9...0.9.10
[0.9.9]: https://github.com/igraph/igraph/compare/0.9.8...0.9.9
[0.9.8]: https://github.com/igraph/igraph/compare/0.9.7...0.9.8
[0.9.7]: https://github.com/igraph/igraph/compare/0.9.6...0.9.7
[0.9.6]: https://github.com/igraph/igraph/compare/0.9.5...0.9.6
[0.9.5]: https://github.com/igraph/igraph/compare/0.9.4...0.9.5
[0.9.4]: https://github.com/igraph/igraph/compare/0.9.3...0.9.4
[0.9.3]: https://github.com/igraph/igraph/compare/0.9.2...0.9.3
[0.9.2]: https://github.com/igraph/igraph/compare/0.9.1...0.9.2
[0.9.1]: https://github.com/igraph/igraph/compare/0.9.0...0.9.1
[0.9.0]: https://github.com/igraph/igraph/compare/0.8.5...0.9.0
[0.8.5]: https://github.com/igraph/igraph/compare/0.8.4...0.8.5
[0.8.4]: https://github.com/igraph/igraph/compare/0.8.3...0.8.4
[0.8.3]: https://github.com/igraph/igraph/compare/0.8.2...0.8.3
[0.8.2]: https://github.com/igraph/igraph/compare/0.8.1...0.8.2
[0.8.1]: https://github.com/igraph/igraph/compare/0.8.0...0.8.1
[0.8.0]: https://github.com/igraph/igraph/releases/tag/0.8.0
