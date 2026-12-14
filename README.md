# urbanmorph

Urban morphometrics and urban-fabric typology in base R: characters, formulas,
spatial weights, contextual statistics, clustering and type cards, without GEOS
or sf. Its test suite checks analytic values and, through fixtures computed by an
independent Python (numpy) implementation, shape, context and clustering numbers.

What it computes:

- 25 building characters (area, perimeter, longest axis, equivalent rectangular
  index, circular and square compactness, convexity, rectangularity, elongation,
  shape index, fractal dimension, corners, squareness, centroid-corner distances,
  courtyard area and index, facade ratio, orientation, shared walls; with heights
  volume, floor area, form factor, volume to facade ratio), 15 cell characters and
  8 block characters, each with a formula, a KaTeX form, a unit and a reference
  (`morph_indicators()`);
- spatial weights: queen and rook contiguity, higher order, k nearest neighbours,
  distance band;
- contextual statistics over $k$-order neighbourhoods: mean, median, IQR, IDR,
  Simpson diversity, Theil and Gini;
- z or robust scores, principal components, k-means++ and Ward clustering,
  silhouette, Calinski-Harabasz, Davies-Bouldin, adjusted Rand index, the Kneedle
  elbow and rule-based type cards.

Tessellation itself (Voronoi cells around footprints) and street-network
characters are not computed; cells from any source (plots, a tessellation made
with sf or another tool) can be used here.

## Installation

```r
# from GitLab
install.packages("remotes")
remotes::install_gitlab("geophilo1/urbanmorph", build_vignettes = TRUE)
```

The package needs only base R (`stats`, `utils`). `sf` is optional: sf objects
are accepted directly because their geometries use the same nesting of lists and
coordinate matrices.

## Usage

```r
library(urbanmorph)

town <- demo_town()                         # six planted fabrics, 393 buildings, 434 cells
b <- building_characters(town$buildings, height = town$height)
w <- contiguity(town$cells, "queen")
cc <- cell_characters(town$cells, town$buildings, town$building_of, weights = w,
                      height = town$height)

# the whole chain: characters, context, z-scores, PCA, elbow k, k-means, type cards
lab <- morph_typology(town$buildings, town$cells, town$building_of, town$height)
lab$k                                        # the elbow proposes 5: sheds join the towers
lab6 <- morph_typology(town$buildings, town$cells, town$building_of, town$height, k = 6)
lab6$types
adjusted_rand_index(lab6$labels, town$truth) # 1: the planted fabrics
```

With sf data:

```r
library(sf)
bld <- st_read("buildings.gpkg")             # projected CRS in metres
chars <- building_characters(bld, height = bld$height)
```

## Method

Contextual statistics are taken over $N_k(i) = \{i\} \cup \{\, j : \delta(i, j) \le k \,\}$,
the units within $k$ contiguity steps. Among them the Theil index
$T = \frac{1}{n} \sum_{j} \frac{x_j}{\mu} \ln \frac{x_j}{\mu}$ and the Gini
coefficient $G = \frac{2 \sum_{r} r\, x_{(r)}}{n \sum_{j} x_j} - \frac{n + 1}{n}$.
Characters are standardised as $z_{if} = (x_{if} - \bar x_f) / s_f$, reduced to
the first $q$ principal components that reach a share $\tau$ of the variance, and
clustered. The number of types is the elbow of the within-cluster sum of squares,

$$
k^{*} = \arg\max_{k} \left[ (1 - \tilde k) - \tilde W_k \right], \qquad
\tilde k = \frac{k - k_{\min}}{k_{\max} - k_{\min}}, \quad
\tilde W_k = \frac{W_k - \min W}{\max W - \min W},
$$

(Kneedle, Satopaa et al. 2011). Type cards report, for each type $c$ and
character $f$, the median robust score
$\zeta_{c,f} = \operatorname{median}_{i \in c} (x_{if} - \tilde x_f) / (\mathrm{IQR}_f / 1.349)$.

The vignette `vignette("urbanmorph")` runs every step on the demo town.

## Citation

```r
citation("urbanmorph")
```

## References

- Fleischmann, M. (2019). momepy: Urban Morphology Measuring Toolkit. *Journal of
  Open Source Software*, 4(43), 1807. doi:10.21105/joss.01807
- Fleischmann, M., Feliciotti, A., Romice, O. and Porta, S. (2022). Methodological
  foundation of a numerical taxonomy of urban form. *Environment and Planning B:
  Urban Analytics and City Science*, 49(4), 1283-1299. doi:10.1177/23998083211059835
- Satopaa, V., Albrecht, J., Irwin, D. and Raghavan, B. (2011). Finding a "kneedle"
  in a haystack: detecting knee points in system behavior. *ICDCS Workshops*,
  166-171. doi:10.1109/ICDCSW.2011.20

## Contributing and support

Questions, bug reports and feature requests go to the issue tracker,
<https://gitlab.com/geophilo1/urbanmorph/-/work_items>. Merge requests are welcome; see
[CONTRIBUTING.md](https://gitlab.com/geophilo1/urbanmorph/-/blob/main/CONTRIBUTING.md) for the development workflow and the tests a change
needs, and [CODE_OF_CONDUCT.md](https://gitlab.com/geophilo1/urbanmorph/-/blob/main/CODE_OF_CONDUCT.md) for the code of conduct.

## Licence

GPL (>= 2). Author: Yusuf Eminoğlu
([ORCID 0009-0005-6000-2934](https://orcid.org/0009-0005-6000-2934)).
