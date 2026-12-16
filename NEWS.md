# permanovaR 0.1.4

Preparation for CRAN.

* Every exported function now has a runnable example.
* `dbrda_fit()`: when given a `distlm()` fit, the biplot had an extra row
  of `NA`s for the intercept (with a warning). Constant columns are now
  dropped by value, not by name.
* `cap()`: the discriminant trace statistic was the Hotelling–Lawley
  trace, Σδ²/(1 − δ²), not the CAP trace
  Σδ² of Anderson & Willis (2003), and became extremely
  large when groups separated perfectly. It is now Σδ², the
  squared canonical correlations are returned (`canonical_cor`) and
  printed, and the permutation P-value is computed from the same
  statistic. Canonical-correlation CAP was already correct.
* DESCRIPTION and the `ems-designs` vignette cite the methods papers, with
  DOIs, instead of naming people.

# permanovaR 0.1.3

Bug fixes:

* `permanova(method = "reduced")` (the default) gave wrong P-values in
  unbalanced designs: null terms got P near 1 (Type III interaction:
  mean P 0.999 instead of 0.5 in simulations). The reduced model was the
  span of the other terms' partial projections, which in unbalanced
  designs neither span the reduced model nor are orthogonal. It is now an
  orthonormal basis of the model columns, made orthogonal to the tested
  term and the denominator, for Types I, II and III. Permuted pseudo-*F*
  values now equal a hand-coded Freedman & Lane (1983) test exactly.
  `pairwise_permanova()` inherits the fix. Balanced designs with
  restricted (nested or interaction) denominators are unchanged; the
  PRIMER benchmarks are unchanged.
* With freely permuted units, the reduced model for a main effect now
  also fits the terms that contain it, as Freedman & Lane requires;
  0.1.2 left them in the residuals.
* `P_param` (in `$aov`, not printed) is now documented as valid only for
  univariate data.

# permanovaR 0.1.2

Bug fixes:

* `permanova(method = "full")`: the full-model fit was added back to every
  permuted residual matrix, so the tested effect was present in every
  permutation and P was always 1. *F* is now computed from the permuted
  full-model residuals alone (ter Braak 1992).
* `permanova(mc = TRUE)`: Monte Carlo P-values were always 1, for the same
  reason. They now come from the asymptotic distribution of Anderson &
  Robinson (2003), a ratio of eigenvalue-weighted chi-squared sums, with
  the weights taken from the denominator named by the EMS (the residual or
  a nested or interaction term). Quasi-*F* tests get no Monte Carlo P.
* Permuting blocks of unequal size (unbalanced nested designs) repeated
  some samples and dropped others. A block is now exchanged only with
  blocks of the same size, so every permutation is a true rearrangement,
  and a warning says so. Exact enumeration is used only when all blocks
  have the same size.
* A design counted as balanced whenever replication was equal, even if
  nested factors had different numbers of levels within each parent (or
  covariates were present). Such designs now use the quadratic-form EMS;
  before, the balanced rules used the largest number of levels, which gave
  wrong EMS coefficients and components of variation.

Data:

* Example data that belong to PRIMER-E are no longer distributed, and the
  function that read them is removed.
* The synthetic `dummy_nested` and `dummy_mixed` datasets, analysed by the
  author in PRIMER 6 with PERMANOVA+ 1.0.1, are now the package's PRIMER
  benchmarks. Their tests check sums of squares, mean squares, pseudo-*F*,
  EMS and components of variation to PRIMER's printed precision (they
  previously allowed 2%), and the exact permutation *P*-values.
* The README example and the vignettes use `dummy_nested`, `sim_nested`
  and vegan's `dune` data instead.

Other:

* The ANOVA table prints blank cells instead of `NA`.

Documentation:

* DESCRIPTION, README and vignettes reworded to describe how the package
  builds on vegan and on Anderson's methods and PERMANOVA+, rather than
  contrasting them. New "Related software" section in the README.
* The vignette `primer-vs-adonis2` is now `ems-designs`
  ("Multi-factor designs: expected mean squares alongside adonis2").
* Package title no longer uses the product name "PERMANOVA+".

New tests: `test-fixes-0.1.2.R`.

# permanovaR 0.1.1

Bug fixes. Type I results, including the dummy PRIMER benchmarks, are unchanged.
Type III changes only for nested designs and unbalanced data; Type II changes for any design
with interactions or nesting.

* `expected_mean_squares()` (unbalanced path, `ems_quadratic()`): fixed terms other than the
  tested one no longer enter its EMS. Previously every term was treated as random, so in an
  unbalanced all-fixed design main effects were tested over interactions with a quasi-F
  instead of over the residual.
* `partition_ss()`: residual SS now comes from the full model. It was total − Σ term SS,
  which is wrong for Type II/III SS when the design is unbalanced. The permutation loop
  (`evaluate_f()`) uses the same full-model residual.
* `permdisp()`: the permutation test now permutes the least-squares residuals of the
  distances to centroid (Anderson 2006), as `vegan::permutest.betadisper()` does; on the
  same permutations the P-values are identical. It used to add the fitted group means back
  to the shuffled residuals, so the null kept the group differences and P-values were far
  too large. Pairwise tests still permute the distances of the two groups, as in vegan.
* Pseudo-F: a term with 0 df (e.g. confounded with other terms) now gets no test (F and P
  are NA, printed as "no test (0 df)"). Its all-zero EMS row used to match another 0-df
  term as an "exact" denominator, giving meaningless ratios. Terms with 0 df are no longer
  used as denominators.
* `partition_ss()`, Type III: a nested factor was coded with contrasts over all of its
  cells, which also span its parent. In every nested design, balanced or not, the parent
  (and any crossed × parent interaction) got 0 df and no test: a Location / Site / Area
  design under `ss_type = 3` gave Location 0 df. Nested factors are now coded by contrasts within each parent cell,
  and interactions with a nested factor use those contrasts. Type I results are unchanged.
* `partition_ss()`, Type II: each term was tested against the full model, so its SS and df
  included every higher-order term that contains it (e.g. df 12 instead of 2 for A in
  A × B × C). Type II is now SS(T | terms not containing T), matching `car::Anova(type = 2)`.

Documentation:

* Unbalanced designs use the unrestricted mixed model for EMS, and `restricted_ems` applies
  only to balanced designs. In fixed × random designs the random factor is tested over the
  interaction (by quasi-F) when unbalanced and over the residual when balanced. This is now
  stated in `?permanova` and the methods vignette (section 5.2); behaviour is unchanged.
* README and vignettes state that the methods and the credit for them belong to Marti J.
  Anderson and co-authors, with PERMANOVA+ for PRIMER as the reference implementation.
* `METHODS.md` is now the vignette `vignette("methods")`, so it ships with the package.

Other:

* `inst/CITATION`: `citation("permanovaR")` gives the reference to cite.

New tests:

* `test-ems-unbalanced-fixed.R`: unbalanced all-fixed and mixed EMS.
* `test-permdisp-null.R`: F and P equal `vegan::betadisper()` / `permutest()`.
* `test-ss-types-nested.R`: Type II/III SS against `lm.fit` references in unbalanced
  crossed, nested and crossed × nested designs; a balanced nested design gives the same
  table under Types I, II and III.
* `test-zero-df.R`: 0-df terms get no test and are never used as denominators.
