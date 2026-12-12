# urbanmorph 0.1.0

* First version: the analytical core of the QGIS plugin 02Morphometrics in base R.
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
* The test suite reproduces the plugin's analytic values and, through fixtures
  generated from the plugin's numpy code, its shape, context and clustering numbers.
