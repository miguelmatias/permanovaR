#' Simulated three-level nested design
#'
#' Balanced 3-factor nested random design (simulated counts) used in the
#' examples and vignettes: 4 locations × 2 sites × 2 areas × 5
#' replicates.
#'
#' @format A list with
#' \describe{
#'   \item{counts}{80 × 12 numeric matrix}
#'   \item{meta}{data frame with `Location`, `Site`, `Area`}
#' }
"sim_nested"

#' Dummy nested community with a known signal
#'
#' A synthetic community (4 locations × 2 sites × 2 areas × 5
#' replicates = 80 samples) created for this package. The 33 taxa are
#' constructed so each spatial scale has its own endemic
#' presence/absence markers. Residual MS is the within-area
#' replicate noise (species `Noisea`–`Noisee`).
#'
#' This is the package's PRIMER benchmark. The table below was obtained
#' by the package author in PRIMER 6 with the PERMANOVA+ 1.0.1 add-on,
#' from the import files `inst/extdata/dummy_nested.txt` (data) and
#' `dummy_nestedenv.txt` (factors). Resemblance S7 Jaccard, Type I SS,
#' Location / Site(Location) / Area(Site) all random, 9999
#' permutations of residuals under a reduced model.
#'
#' Expected Type I Jaccard-% table (SS and F are exact; Location *P*
#' is the exact 8-site enumeration; Site and Area *P* are 9999-perm
#' Monte Carlo with seed 1, here *n*(>=) = 0 so *P* = 0.0001):
#'
#' | Source | df | SS | MS | Pseudo-F | P(perm) | Unique |
#' |---|---:|---:|---:|---:|---:|---:|
#' | Location | 3 | 143918.37 | 47972.79 | 2.2906 | 0.00952 | 4 |
#' | Site(Location) | 4 | 83773.24 | 20943.31 | 3.2276 | 0.0001 | 399 |
#' | Area(Site(Lo)) | 8 | 51911.11 | 6488.89 | 8.1111 | 0.0001 | 9998 |
#' | Residual | 64 | 51200.00 | 800.00 |  |  |  |
#' | Total | 79 | 330802.72 |  |  |  |  |
#'
#' Components of variation: Location 1351.47 (28.54%), Site 1445.44
#' (30.53%), Area 1137.78 (24.03%), Residual 800 (16.90%). EMS
#' coefficients are 20 / 10 / 5. Location unique *F* is 4 (not 105)
#' because the dummy markers are symmetric across sites.
#'
#' @format A list with
#' \describe{
#'   \item{counts}{80 × 33 presence/absence matrix}
#'   \item{meta}{data frame with `Location`, `Site`, `Area`}
#' }
"dummy_nested"

#' Dummy mixed-model community (Treatment fixed × Location random)
#'
#' Balanced two-way mixed design: 2 treatments × 4 locations × 10
#' replicates = 80 samples. Endemic presence/absence markers for
#' Treatment, Location, the interaction, and replicate-position noise.
#' This is the first check that is *not* an all-random nested model:
#' under restricted EMS, Treatment is tested over Treatment × Location
#' (8 cells), and Location over Residual (Anderson & ter Braak 2003,
#' Table AI(iii)).
#'
#' PRIMER benchmark: the table below was obtained by the package author
#' in PRIMER 6 with the PERMANOVA+ 1.0.1 add-on, from the import files
#' `inst/extdata/dummy_mixed.txt` and `dummy_mixedenv.txt`. Jaccard S7,
#' Type I, Treatment **fixed**,
#' Location **random**, 9999 reduced-model permutations, fixed effects
#' sum to zero.
#'
#' Expected Type I Jaccard-% table (SS/F exact; Treatment *P* exact
#' from the 8 cell-block permutations = 2/70 = 0.02857; Location and
#' interaction *P* are 9999-perm Monte Carlo, seed 1):
#'
#' | Source | df | SS | MS | Pseudo-F | P(perm) | Unique |
#' |---|---:|---:|---:|---:|---:|---:|
#' | Treatment | 1 | 68253.52 | 68253.52 | 4.6452 | 0.02857 | 27 |
#' | Location | 3 | 124420.41 | 41473.47 | 51.8418 | 0.0001 | 9998 |
#' | TreatmentxLocation | 3 | 44080.27 | 14693.42 | 18.3668 | 0.0001 | 9999 |
#' | Residual | 72 | 57600.00 | 800.00 |  |  |  |
#' | Total | 79 | 294354.20 |  |  |  |  |
#'
#' Restricted EMS: Treatment 40*S(Tr) + 10*V(Tr×Lo) + V(Res);
#' Location 20*V(Lo) + V(Res) (no interaction term); Tr×Lo
#' 10*V(Tr×Lo) + V(Res). Components 1339.00 / 2033.67 / 1389.34 / 800
#' (24.07 / 36.56 / 24.98 / 14.38%).
#'
#' @format A list with
#' \describe{
#'   \item{counts}{80 × 24 presence/absence matrix}
#'   \item{meta}{data frame with `Treatment`, `Location`}
#' }
"dummy_mixed"
