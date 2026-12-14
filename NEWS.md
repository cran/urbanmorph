# urbanmorph 0.1.1

* A reference-geometry test no longer fails on builds without long double (noLD).
* `standardise(method = "robust")`, `robust_z()` and the type cards treat an IQR of
  floating-point noise size (at most `sqrt(.Machine$double.eps) * max(1, median(abs(x)))`)
  as zero and use the standard deviation instead, with a warning naming the columns; a
  standard deviation of noise size gives 0. Before, values equal up to rounding gave
  scores near 1e15 and robust scaling of the demo town collapsed to one principal
  component.
* `describe_neighbourhoods()` and `contextual()` return 0 for an IQR or IDR of rounding
  noise (relative tolerance `sqrt(.Machine$double.eps)`).
* k-means keeps the best of 30 starts by default (`kmeans_pp()`, `cluster_fit()` and the
  new `n_init` argument of `morph_typology()`); `select_k()` uses 10 starts per `k`.
  On the demo town the elbow now proposes 5 types (the sheds join the towers) instead
  of 6; the articles show how to set `k`.
* `select_k()` names the search range in its `rule`; the dependence of the elbow on
  `k_max` is documented in `select_k()`, `kneedle()` and the articles.
* `morph_typology()` stops when `k` is less than 2.
* `contiguity()` warns when no two polygons are neighbours; the units and scale of
  `tolerance` are documented.
* `building_characters()` warns about footprints whose exterior ring has fewer than
  three distinct vertices, and gives them `NA` shape and height characters.

# urbanmorph 0.1.0

* First version: urban morphometrics and urban-fabric typology in base R.
* Shape kernel: shoelace area, centroid, convex hull, minimum rotated rectangle,
  smallest enclosing circle, vertex angles, polygon distance and shared wall length.
* 25 building, 15 cell and 8 block characters with a registry of formulas (plain
  text and KaTeX), units and references (`morph_indicators()`).
* Spatial weights: queen and rook contiguity on matched vertices, higher order,
  k nearest neighbours, distance band.
* Contextual statistics: mean, median, IQR, IDR, Simpson diversity, Theil, Gini.
* Standardisation, PCA, k-means++, Ward (nearest-neighbour chain), silhouette,
  Calinski-Harabasz, Davies-Bouldin, adjusted Rand index, cluster margin, Kneedle
  elbow and `select_k()`.
* Rule-based type names and type cards; `morph_typology()` runs the whole chain.
* `demo_town()`: a synthetic town with six planted fabrics.
* The test suite checks analytic values and, through fixtures computed by an
  independent Python (numpy) implementation, shape, context and clustering numbers.
