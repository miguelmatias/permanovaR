set.seed(2026)
n_loc <- 4L
n_site <- 2L
n_area <- 2L
n_rep <- 5L
n <- n_loc * n_site * n_area * n_rep
Location <- factor(rep(paste0("L", seq_len(n_loc)), each = n_site * n_area * n_rep))
Site <- factor(rep(rep(paste0("S", seq_len(n_loc * n_site)), each = n_area * n_rep)))
Area <- factor(rep(rep(paste0("A", seq_len(n_loc * n_site * n_area)), each = n_rep)))
loc_eff <- matrix(rnorm(n_loc * 12, sd = 1.2), n_loc, 12)
site_eff <- matrix(rnorm(n_loc * n_site * 12, sd = 0.6), n_loc * n_site, 12)
area_eff <- matrix(rnorm(n_loc * n_site * n_area * 12, sd = 0.4),
                   n_loc * n_site * n_area, 12)
counts_h <- matrix(0, n, 12)
for (i in seq_len(n)) {
  mu <- loc_eff[as.integer(Location[i]), ] +
    site_eff[as.integer(Site[i]), ] +
    area_eff[as.integer(Area[i]), ]
  counts_h[i, ] <- pmax(round(10 * exp(mu / 3) * rpois(12, 2) / 2), 0)
}
colnames(counts_h) <- paste0("sp", seq_len(12))
rownames(counts_h) <- paste0("hf", seq_len(n))
sim_nested <- list(
  counts = counts_h,
  meta = data.frame(Location, Site, Area, row.names = rownames(counts_h))
)

dir.create("data", showWarnings = FALSE)
save(sim_nested, file = "data/sim_nested.rda", compress = "xz")

# Dummy nested Location / Site / Area design with known endemic markers (no RNG).
locs <- paste0("L", 1:4)
sites <- c("1", "2")
areas <- c("1", "2")
reps <- letters[1:5]
meta <- do.call(rbind, lapply(locs, function(loc) {
  do.call(rbind, lapply(sites, function(si) {
    do.call(rbind, lapply(areas, function(ar) {
      data.frame(
        sample = paste0(loc, "S", si, "A", ar, reps),
        Location = loc,
        Site = si,
        Area = ar,
        stringsAsFactors = FALSE
      )
    }))
  }))
}))
rownames(meta) <- meta$sample
n <- nrow(meta)
sp_names <- c(
  paste0("Loc", locs),
  as.vector(outer(locs, sites, function(l, s) paste0("Site", l, "s", s))),
  unlist(lapply(locs, function(l) {
    unlist(lapply(sites, function(s) paste0("Area", l, "s", s, "a", areas)))
  })),
  paste0("Noise", reps)
)
counts_d <- matrix(0, n, length(sp_names),
                   dimnames = list(meta$sample, sp_names))
for (i in seq_len(n)) {
  loc <- meta$Location[i]
  si <- meta$Site[i]
  ar <- meta$Area[i]
  rp <- reps[match(substr(meta$sample[i], nchar(meta$sample[i]),
                          nchar(meta$sample[i])), reps)]
  counts_d[i, paste0("Loc", loc)] <- 1
  counts_d[i, paste0("Site", loc, "s", si)] <- 1
  counts_d[i, paste0("Area", loc, "s", si, "a", ar)] <- 1
  counts_d[i, paste0("Noise", rp)] <- 1
}
dummy_nested <- list(
  counts = counts_d,
  meta = data.frame(
    Location = factor(meta$Location, levels = locs),
    Site = factor(meta$Site, levels = sites),
    Area = factor(meta$Area, levels = areas),
    row.names = meta$sample
  )
)
save(dummy_nested, file = "data/dummy_nested.rda", compress = "xz")

# PRIMER-importable worksheets (species as rows).
extd <- "inst/extdata"
dir.create(extd, showWarnings = FALSE)
nested_lines <- c(
  "Dummy nested community",
  paste0("\t", paste(rownames(counts_d), collapse = "\t")),
  vapply(seq_len(ncol(counts_d)), function(j) {
    paste(c(colnames(counts_d)[j], counts_d[, j]), collapse = "\t")
  }, character(1))
)
writeLines(nested_lines, file.path(extd, "dummy_nested.txt"))
env_lines <- c(
  "Dummy nested factors",
  paste(c("", "Location", "Site", "Area"), collapse = "\t"),
  vapply(seq_len(n), function(i) {
    paste(c(meta$sample[i], meta$Location[i], meta$Site[i], meta$Area[i]),
          collapse = "\t")
  }, character(1))
)
writeLines(env_lines, file.path(extd, "dummy_nestedenv.txt"))

# Dummy mixed model: Treatment (fixed) × Location (random), n = 10.
treats <- c("T1", "T2")
mix_locs <- paste0("L", 1:4)
mix_reps <- letters[1:10]
mix_meta <- do.call(rbind, lapply(treats, function(tr) {
  do.call(rbind, lapply(mix_locs, function(loc) {
    data.frame(
      sample = paste0(tr, loc, mix_reps),
      Treatment = tr,
      Location = loc,
      stringsAsFactors = FALSE
    )
  }))
}))
rownames(mix_meta) <- mix_meta$sample
mix_n <- nrow(mix_meta)
mix_sp <- c(
  paste0("Tr", treats),
  paste0("Loc", mix_locs),
  as.vector(outer(treats, mix_locs, function(t, l) paste0("Int", t, l))),
  paste0("Noise", mix_reps)
)
mix_counts <- matrix(0, mix_n, length(mix_sp),
                     dimnames = list(mix_meta$sample, mix_sp))
for (i in seq_len(mix_n)) {
  tr <- mix_meta$Treatment[i]
  loc <- mix_meta$Location[i]
  rp <- substr(mix_meta$sample[i], nchar(mix_meta$sample[i]),
               nchar(mix_meta$sample[i]))
  mix_counts[i, paste0("Tr", tr)] <- 1
  mix_counts[i, paste0("Loc", loc)] <- 1
  mix_counts[i, paste0("Int", tr, loc)] <- 1
  mix_counts[i, paste0("Noise", rp)] <- 1
}
dummy_mixed <- list(
  counts = mix_counts,
  meta = data.frame(
    Treatment = factor(mix_meta$Treatment, levels = treats),
    Location = factor(mix_meta$Location, levels = mix_locs),
    row.names = mix_meta$sample
  )
)
save(dummy_mixed, file = "data/dummy_mixed.rda", compress = "xz")
mix_lines <- c(
  "Dummy mixed Treatment x Location",
  paste0("\t", paste(rownames(mix_counts), collapse = "\t")),
  vapply(seq_len(ncol(mix_counts)), function(j) {
    paste(c(colnames(mix_counts)[j], mix_counts[, j]), collapse = "\t")
  }, character(1))
)
writeLines(mix_lines, file.path(extd, "dummy_mixed.txt"))
mix_env <- c(
  "Dummy mixed factors",
  paste(c("", "Treatment", "Location"), collapse = "\t"),
  vapply(seq_len(mix_n), function(i) {
    paste(c(mix_meta$sample[i], mix_meta$Treatment[i], mix_meta$Location[i]),
          collapse = "\t")
  }, character(1))
)
writeLines(mix_env, file.path(extd, "dummy_mixedenv.txt"))

cat("sim_nested:", dim(sim_nested$counts), "\n")
cat("dummy_nested:", dim(dummy_nested$counts), "\n")
cat("dummy_mixed:", dim(dummy_mixed$counts), "\n")
