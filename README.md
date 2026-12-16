# permanovaR

An open-source R implementation of PERMANOVA and the related distance-based
methods developed by Marti J. Anderson and colleagues: PERMDISP, PCO, DISTLM,
dbRDA and CAP. Each term is tested against the denominator given by its
expected mean squares, so random, nested and mixed designs are analysed the
way the methods' authors describe.

## Credit

PERMANOVA and the family of methods around it are the work of Marti J.
Anderson and her co-authors. The theory, the test statistics, the rules for
building pseudo-*F* ratios from expected mean squares and the permutation
strategies were all developed and published by them (see
[Key references](#key-references)). Their reference implementation is
PERMANOVA+ for PRIMER, and its manual (Anderson, Gorley & Clarke 2008) remains
the most complete guide to using these methods well.

permanovaR is an independent re-implementation written from those published
papers and the manual. It is not affiliated with or endorsed by PRIMER-e or by
the authors of the methods. All credit for the methods belongs to their
authors: if you use permanovaR, please cite the original papers for the
analyses you report, as well as the package.

## Who is this for?

### If you use PRIMER and PERMANOVA+

PRIMER remains the reference implementation, and it offers much that
permanovaR does not, including a graphical interface and routines such as
nMDS, CLUSTER, SIMPER and BEST. permanovaR may be useful to you as a
complement:

- to run the same PERMANOVA, PERMDISP or DISTLM analysis inside an R script,
  next to data cleaning, models and figures, so that the whole analysis can be
  re-run from code;
- to share an analysis with co-authors, reviewers or students who do not have
  PRIMER;
- to check a result independently.

The [settings table](#reproducing-a-permanova-analysis) below maps the
options in the PERMANOVA dialog to permanovaR arguments. If a result differs
from PRIMER for the same data and settings, please treat PRIMER as the
reference and [open an issue](https://github.com/miguelmatias/permanovaR/issues).

### If you analyse data in R

The [vegan](https://CRAN.R-project.org/package=vegan) package, built by Jari
Oksanen, Gavin Simpson and many co-authors over more than two decades, is
the foundation of multivariate community ecology in R, and permanovaR rests
on the conventions it established. Its `adonis2()` is how most R users first
meet PERMANOVA, and it is exactly the right tool for many analyses: one-way
designs, and designs in which every term is properly tested over the
residual. vegan's support for restricted permutations, through `strata` and
`permute::how()`, also covers many blocked and repeated-measures layouts.

permanovaR adds one thing to that toolkit. For designs with random, nested
or mixed factors, it builds each term's pseudo-*F* from the expected mean
squares, as Anderson describes, so that, for example, Location is tested
over Site(Location) with whole sites as the units that are permuted. It
prints the expected mean squares and how each pseudo-*F* was built, so the
test can be checked. It accepts distances from `vegan::vegdist()`, and the
two packages give the same sums of squares and pseudo-*F* wherever the
design calls for the same test; the test suite checks this.

permanovaR also reports components of variation estimated from the
expected mean squares, as PERMANOVA+ does.

### If you are a student or teach these methods

permanovaR is free and open source (MIT licence), so that these methods can
be taught, learned and reproduced in an R script alongside the rest of an
analysis. The [worked example](#reproducing-a-permanova-analysis) reproduces
a published PERMANOVA+ table.

The best way to learn the methods themselves is still to read Anderson's
papers, the PERMANOVA+ manual (Anderson, Gorley & Clarke 2008) and her guide
*Should I use PRIMER or R?* (Anderson 2024). This package implements what
they describe; it does not replace them.

### If you are an author of these methods, or develop related software

Corrections are very welcome. If anything here misrepresents the methods,
their authors or related software, or does not behave as the published
methods specify, please
[open an issue](https://github.com/miguelmatias/permanovaR/issues) and it
will be corrected. permanovaR is meant to complement PRIMER and vegan, and
contributions that would be better placed in either are welcome to move
there.

## Why this package exists

PERMANOVA was developed by Marti J. Anderson, and PERMANOVA+ for PRIMER is
its reference implementation. In R, vegan brought distance-based
multivariate analysis to a generation of ecologists. In her guide
[*Should I use PRIMER or R? Use both! They are good at different things*](https://learninghub.primer-e.com/books/should-i-use-primer-or-r)
(Anderson 2024), Anderson explains how the two programs differ for designs
with random or nested factors, where the pseudo-*F* denominator and the
units to permute follow from the expected mean squares, and she encourages
analysts to use both.

permanovaR is offered in that spirit: a small bridge that brings the
expected-mean-squares tests she describes into R workflows built on vegan,
checked against published PERMANOVA+ output. It is a complement to both
programs, not a substitute for either.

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
against PRIMER. `dummy_nested` is a fully nested random design (four
locations, two sites per location, two areas per site, five replicates per
area). The author analysed it in PRIMER 6 with the PERMANOVA+ 1.0.1 add-on,
and permanovaR reproduces that table:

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
Anderson's guide works through a real nested example with the same design;
its data are distributed with PERMANOVA+ and are not included here.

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

- **PERMANOVA+ for PRIMER** (Anderson, Gorley & Clarke 2008): the reference
  implementation of these methods, within the PRIMER suite, which also
  provides nMDS, CLUSTER, SIMPER, BEST and much more, with a graphical
  interface.
- **[vegan](https://CRAN.R-project.org/package=vegan)** (Oksanen et al.):
  `adonis2()`, `betadisper()`, `dbrda()`, `capscale()`, `vegdist()` and a
  wide range of ordination and diversity methods. permanovaR's one-way
  PERMANOVA and its PERMDISP are tested against vegan.
- **[permute](https://CRAN.R-project.org/package=permute)** (Simpson):
  restricted permutation designs, used by vegan.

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
remotes::install_github("miguelmatias/permanovaR@v0.1.2",
                        build_vignettes = TRUE)

# 3. Load it
library(permanovaR)
```

To install the latest development version instead, leave out `@v0.1.2`.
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
- Anderson, M. J. (2024). *Should I use PRIMER or R? Use both! They are good
  at different things.* PRIMER-e Learning Hub.
  <https://learninghub.primer-e.com/books/should-i-use-primer-or-r>
- Anderson, M. J., Gorley, R. N. & Clarke, K. R. (2008). *PERMANOVA+ for
  PRIMER: Guide to Software and Statistical Methods*. PRIMER-E, Plymouth, UK.

## Acknowledgement

Parts of the code, tests and documentation were written with the help of
Claude (Anthropic), an AI assistant. All methods follow the published
algorithms cited in the documentation, and results are checked against
PERMANOVA+ benchmarks, `vegan` and linear models in the test suite.

## License

MIT. PRIMER and PERMANOVA+ are products of PRIMER-e; their names are used
here only to describe the methods and the published benchmarks.
