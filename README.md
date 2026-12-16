# permanovaR

An open-source R implementation of PERMANOVA (Anderson 2001; McArdle &
Anderson 2001) and related distance-based methods: PERMDISP (Anderson 2006),
PCO, DISTLM, dbRDA (Legendre & Anderson 1999; McArdle & Anderson 2001) and
CAP (Anderson & Willis 2003). Each term is tested against the denominator
given by its expected mean squares, permuting the units that denominator
names (Anderson & ter Braak 2003), so random, nested and mixed designs are
analysed as the original papers describe.

## Credit

The methods implemented here were developed in the papers listed under
[Key references](#key-references). permanovaR is an independent
implementation written from those papers and from the PERMANOVA+ manual
(Anderson, Gorley & Clarke 2008); it is not affiliated with PRIMER-e. If you
use permanovaR, please cite the original papers for the analyses you report,
as well as the package.

## What permanovaR adds

In R, PERMANOVA is usually run with `vegan::adonis2()` (Oksanen et al. 2025),
directly or through packages built on it (see
[Related software](#related-software)). `adonis2()` tests every term over the
residual mean square. That is the right test for one-way designs and for
designs whose terms are all fixed. When a design has random or nested
factors, however, the denominator for a term is the mean square of another
term, given by the expected mean squares, and the units to permute are the
levels of that term (Anderson 2001; Anderson & ter Braak 2003). The
difference is in the choice of denominator, not in the accuracy of the
computation: both packages compute the same sums of squares and exact
permutation *P*-values for the test they perform.

permanovaR builds each term's pseudo-*F* from the expected mean squares,
permutes the units its denominator names, and prints the expected mean
squares and how each pseudo-*F* was built, so the test can be checked. It
also estimates components of variation from the expected mean squares. It
accepts distances from `vegan::vegdist()` and gives the same sums of squares
and pseudo-*F* as `adonis2()` wherever the design calls for the same test;
the test suite checks this.

### Example: a nested design

The synthetic dataset `dummy_nested`, included in the package, has four
random locations, two sites per location, two areas per site and five
replicates per area. Location varies only among sites, so it must be tested
over Site(Location), with 4 degrees of freedom, not over the residual
variation among the 80 replicates:

```r
library(permanovaR)
library(vegan)
data(dummy_nested)
D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
adonis2(D ~ Location/Site/Area, data = dummy_nested$meta, by = "terms")
```

| Term | `adonis2()`: denominator | Pseudo-*F* | permanovaR: denominator | Pseudo-*F* |
|---|---|---|---|---|
| Location | Residual (64 df) | 59.97 | Site(Location) (4 df) | 2.29 |
| Site(Location) | Residual (64 df) | 26.18 | Area(Site(Location)) (8 df) | 3.23 |
| Area(Site(Location)) | Residual (64 df) | 8.11 | Residual (64 df) | 8.11 |

The sums of squares are identical; only the tests differ. Testing Location
and Site over the residual treats replicates as independent observations of
those factors (pseudoreplication; Hurlbert 1984), which inflates *F* and
makes *P*-values for the higher levels of the design far too small.
Restricting `adonis2()` permutations to whole sites with `permute::how()`
gives an approximately valid *P*-value for Location in this case, but it must
be set up by hand for each term, and its *F* (19.5) is still not the ratio
the design calls for. The full permanovaR analysis of this dataset is shown
[below](#reproducing-a-permanova-analysis).

## Who is this for?

### If you analyse data in R

permanovaR is for designs with random, nested or mixed factors, where each
term needs its own denominator. For one-way designs and designs in which
every term is properly tested over the residual, `adonis2()` gives the same
test; vegan's restricted permutations, through `strata` and
`permute::how()`, also cover many blocked and repeated-measures layouts.
permanovaR works with vegan: it accepts `vegdist()` distances, and its
results can be passed to the rest of an R analysis.

### If you are a student or teach these methods

permanovaR is free and open source (MIT licence), so that these methods can
be taught, learned and reproduced in an R script alongside the rest of an
analysis. The [worked example](#reproducing-a-permanova-analysis) reproduces
a PERMANOVA+ table.

### If you are an author of these methods, or develop related software

Corrections are very welcome. If anything here misrepresents the methods,
their authors or related software, or does not behave as the published
methods specify, please
[open an issue](https://github.com/miguelmatias/permanovaR/issues) and it
will be corrected. The [settings table](#reproducing-a-permanova-analysis)
below maps the options in the PERMANOVA+ dialog to permanovaR arguments; if
a result differs from PERMANOVA+ for the same data and settings, please
open an issue too. permanovaR is meant to complement PRIMER and vegan, and
contributions that would be better placed in either are welcome to move
there.

## Reproducing a PERMANOVA analysis

The PERMANOVA dialog in PRIMER and the arguments of `permanova()`:

| PERMANOVA+ setting | permanovaR |
|---|---|
| Resemblance matrix (e.g. Bray–Curtis on square-root transformed data) | `resemblance(sqrt(x), method = "bray", percent = TRUE)`; `percent = TRUE` puts dissimilarities on the 0–100 scale, so sums of squares match |
| Factors: fixed or random, and nesting | `permanova_design(A = factor_spec("fixed"), B = factor_spec("random", nested_in = "A"))` |
| Sums of squares: Type III (partial) | `ss_type = 3` (default); `1` and `2` are also available |
| Fixed effects sum to zero for mixed terms | `restricted_ems = TRUE` (default) |
| Permutation of residuals under a reduced model | `method = "reduced"` (default); `"full"` for a full model |
| Number of permutations | `permutations = 9999` |
| Monte Carlo *P*-values | `mc = TRUE` |
| Pooling terms | `pool = "term"` or `pool_terms()` |
| Pair-wise tests | `pairwise_permanova(fit, "A", within = "B")` |
| Estimates of components of variation | printed with the table; `fit$components` |
| PERMDISP | `permdisp(D, groups)` |

The package includes two synthetic communities built for checking results
against PERMANOVA+. The author analysed `dummy_nested` (the nested design
above) in PRIMER 6 with the PERMANOVA+ 1.0.1 add-on, and permanovaR
reproduces that table:

```r
library(permanovaR)
data(dummy_nested)
D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
des <- permanova_design(
  Location = factor_spec("random"),
  Site     = factor_spec("random", nested_in = "Location"),
  Area     = factor_spec("random", nested_in = "Site")
)
fit <- permanova(D, dummy_nested$meta, des, ss_type = 1,
                 permutations = 9999, seed = 1)
fit
```

```
                     df        SS        MS Pseudo-F P(perm) Unique perms
Location              3 143918.37 47972.789   2.2906 0.00952            4
Site(Location)        4  83773.24 20943.311   3.2276 < 0.001          399
Area(Site(Location))  8  51911.11  6488.889   8.1111 < 0.001         9998
Residual             64  51200.00   800.000
Total                79 330802.72
```

The output also shows the expected mean squares, how each pseudo-*F* was
built (Location over Site(Location), and so on) and the components of
variation. Degrees of freedom, sums of squares, mean squares, pseudo-*F* and
components of variation agree with PRIMER to the precision it prints.
Location has only 105 distinct permutations here, so its *P*-value is exact
(1/105); the others vary slightly from run to run in either program,
because the permutations are random.

The PRIMER-importable files for both synthetic datasets are in
`inst/extdata` (`dummy_nested.txt`, `dummy_nestedenv.txt`, `dummy_mixed.txt`,
`dummy_mixedenv.txt`), so anyone with PRIMER can rerun the comparison.

## What it provides

- **PERMANOVA** for fixed, random, nested and mixed designs, with
  - pseudo-*F* ratios built from the expected mean squares of each term
    (quasi-*F* when no single mean square matches);
  - Type I, II and III sums of squares, covariates and pooling of terms;
  - components of variation estimated from the expected mean squares.
- **Permutation tests** following Anderson & ter Braak (2003): permutation of
  residuals under a reduced or full model, or of raw data, with the
  exchangeable units named by each test's denominator; exact enumeration
  when the number of units is small; Monte Carlo *P*-values.
- **Pairwise PERMANOVA** between levels of a factor, optionally within levels
  of another.
- **PERMDISP**, the test of homogeneity of multivariate dispersions
  (Anderson 2006), around centroids or spatial medians, with pairwise tests.
- **PCO**, **DISTLM** (distance-based linear models with marginal tests and
  forward, backward, stepwise or best-subset selection by AICc, AIC, BIC or
  *R*²), **dbRDA** and **CAP**.

## Related software

- **PERMANOVA+ for PRIMER** (Anderson, Gorley & Clarke 2008): a commercial
  implementation of these methods within the PRIMER suite, which also
  provides nMDS, CLUSTER, SIMPER, BEST and much more, with a graphical
  interface.
- **[vegan](https://CRAN.R-project.org/package=vegan)** (Oksanen et al. 2025):
  `adonis2()`, `betadisper()`, `dbrda()`, `capscale()`, `vegdist()` and a
  wide range of ordination and diversity methods. permanovaR's one-way
  PERMANOVA and its PERMDISP are tested against vegan.
- **[permute](https://CRAN.R-project.org/package=permute)** (Simpson 2025):
  restricted permutation designs, used by vegan.

Other R packages run PERMANOVA too, mostly through `adonis2()`:

- **[BiodiversityR](https://CRAN.R-project.org/package=BiodiversityR)**
  (Kindt & Coe 2005): `nested.npmanova()` handles one main factor with one
  nested factor. It tests the main factor over the nested factor, permuting
  whole nested units, which is the same test permanovaR uses for that
  design; it does not cover more factors.
- **[LDM](https://github.com/yijuanhu/LDM)** (Hu & Satten 2020):
  `permanovaFL()` is its own implementation, not built on `adonis2()`. It
  adjusts for covariates by Freedman–Lane permutation and can permute whole
  clusters, but does not build denominators from expected mean squares.
- **[readyomics](https://CRAN.R-project.org/package=readyomics)**
  (Martinez-Gili 2026): `permanova()` wraps `adonis2()` and
  `permute::shuffleSet()`, testing terms jointly or one at a time.

## Validation

The test suite checks results against:

- PERMANOVA+ output for the two synthetic datasets, `dummy_nested` (nested
  random) and `dummy_mixed` (fixed × random): sums of squares, mean squares,
  pseudo-*F*, expected mean squares, components of variation and the exact
  permutation *P*-values;
- `vegan::adonis2()` for one-way designs, and `vegan::betadisper()` with
  `vegan::permutest()` for PERMDISP;
- univariate linear models fitted with `lm`, for Type I, II and III sums of
  squares in balanced and unbalanced crossed, nested and mixed designs.

## Known limitations

- Agreement with PERMANOVA+ is checked for the designs in the test suite, not
  for every possible design.
- In unbalanced mixed designs, expected mean squares follow the unrestricted
  mixed model (see `vignette("methods")`, section 5.2). Results for the random
  factor in such designs may differ from PRIMER.
- Designs in which a factor is nested within a combination of other factors
  (for example ponds nested in Salinity × Nutrients, measured on several
  days) are not yet supported.
- Monte Carlo *P*-values are not given for quasi-*F* tests.
- permanovaR covers the PERMANOVA+ methods only, not the core PRIMER routines.

## Installation

permanovaR is installed from GitHub. It is written entirely in R, so no
compiler or extra tools are needed. In R:

```r
# 1. Install the 'remotes' package (once)
install.packages("remotes")

# 2. Install the current release of permanovaR, with its vignettes
remotes::install_github("miguelmatias/permanovaR@v0.1.3",
                        build_vignettes = TRUE)

# 3. Load it
library(permanovaR)
```

To install the latest development version instead, leave out `@v0.1.3`.
Building the vignettes needs the `knitr` and `rmarkdown` packages; if you
don't need them, leave out `build_vignettes = TRUE`. Comparisons with
`adonis2()` in the examples and vignettes use the
[vegan](https://CRAN.R-project.org/package=vegan) package, which you can
install with `install.packages("vegan")`.

Releases are listed on the
[releases page](https://github.com/miguelmatias/permanovaR/releases).

The vignettes explain the methods and how each one is implemented:

```r
vignette("methods", package = "permanovaR")
vignette("ems-designs", package = "permanovaR")
```

## Citation

To cite the package, use `citation("permanovaR")`. Please also cite the
methods papers below that apply to your analysis.

## Key references

- Anderson, M. J. (2001). A new method for non-parametric multivariate
  analysis of variance. *Austral Ecology* 26, 32–46.
- McArdle, B. H. & Anderson, M. J. (2001). Fitting multivariate models to
  community data: a comment on distance-based redundancy analysis.
  *Ecology* 82, 290–297.
- Anderson, M. J. & ter Braak, C. J. F. (2003). Permutation tests for
  multi-factorial analysis of variance. *Journal of Statistical Computation
  and Simulation* 73, 85–113.
- Anderson, M. J. & Willis, T. J. (2003). Canonical analysis of principal
  coordinates: a useful method of constrained ordination for ecology.
  *Ecology* 84, 511–525.
- Anderson, M. J. (2006). Distance-based tests for homogeneity of
  multivariate dispersions. *Biometrics* 62, 245–253.
- Legendre, P. & Anderson, M. J. (1999). Distance-based redundancy analysis:
  testing multispecies responses in multifactorial ecological experiments.
  *Ecological Monographs* 69, 1–24.
- Anderson, M. J., Gorley, R. N. & Clarke, K. R. (2008). *PERMANOVA+ for
  PRIMER: Guide to Software and Statistical Methods*. PRIMER-E, Plymouth, UK.
- Hu, Y.-J. & Satten, G. A. (2020). Testing hypotheses about the microbiome
  using the linear decomposition model (LDM). *Bioinformatics* 36,
  4106–4115.
- Hurlbert, S. H. (1984). Pseudoreplication and the design of ecological
  field experiments. *Ecological Monographs* 54, 187–211.
- Kindt, R. & Coe, R. (2005). *Tree Diversity Analysis: A Manual and Software
  for Common Statistical Methods for Ecological and Biodiversity Studies*.
  World Agroforestry Centre (ICRAF), Nairobi.
- Martinez-Gili, L. (2026). *readyomics: Ready-to-Use Omics Formatting,
  Analysis, and Visualization Pipeline*. R package version 0.2.1.
  <https://CRAN.R-project.org/package=readyomics>
- Oksanen, J., Simpson, G. L., Blanchet, F. G., et al. (2025). *vegan:
  Community Ecology Package*. R package version 2.7-1.
  <https://doi.org/10.32614/CRAN.package.vegan>
- Simpson, G. L. (2025). *permute: Functions for Generating Restricted
  Permutations of Data*. R package version 0.9-8.
  <https://doi.org/10.32614/CRAN.package.permute>

## Acknowledgement

permanovaR owes much to the vegan package (Oksanen et al. 2025). vegan's
`adonis2()` and `betadisper()` are the benchmarks against which permanovaR's
one-way PERMANOVA and PERMDISP are tested, using vegan's `dune` data; the
permutation scheme of `permdisp()` follows `vegan::permutest.betadisper()`;
and `resemblance()` hands dissimilarity measures it does not implement to
`vegan::vegdist()`. No vegan code is included in permanovaR.

Parts of the code, tests and documentation were written with the help of
Claude (Anthropic), an AI assistant. All methods follow the published
algorithms cited in the documentation, and results are checked against
PERMANOVA+ benchmarks, `vegan` and linear models in the test suite.

## License

MIT. PRIMER and PERMANOVA+ are products of PRIMER-e; their names are used
here only to describe the methods and the published benchmarks.
