# Released R implementation of the robust permutration test (repermulize::repermulize_wrapper, github.com/pbradleylab/
# repermulize, commit e97d17948f01b44f8709a62a5df39c2ce0940150) on one habitat variable and a subset of families,
# with the settings of the paper: tip extension from the per-species standard errors (add_uncertainty_to_tree),
# perm_method "permutrate" (10 depth bins), 1,000 null phenotypes, robust regression (MASS::rlm), early stopping
# a = 10, p = 0.1, normal approximation of the null statistics; no adaptive shrinkage.
# The released code takes a single tree: the input is the joined tree of prep_subset.py.
# repermulize_wrapper returns the estimate and P value only; the t value of the observed phenotype is recomputed with
# the same functions (add_uncertainty_to_tree is deterministic, so the extended tree is the one the wrapper used).
#
# Usage (as run on 2 December 2026, one 192-core node per call):
#   Rscript r_subset.R RLIB TREE PHENO_TSV OG_SUBSET_GZ SUBSET_TSV VAR SEED WORKERS OUT_TSV
# PHENO_TSV: mag, y (preference), se (standard error) for the species of VAR (prep_subset.py).
# SUBSET_TSV: og, var (families to test for VAR). Seeds used: 1 and 2.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 9)
.libPaths(c(args[1], .libPaths()))
suppressMessages({
  library(ape); library(castor); library(phylolm); library(MASS); library(future)
  library(dplyr); library(purrr); library(tibble); library(pbapply)
  library(repermulize)  # its NAMESPACE imports nothing; permutrate() calls map_dbl() unqualified, hence library(purrr)
})
tr <- read.tree(args[2]); tr$root.edge <- NULL
ph_tab <- read.delim(args[3])
ph <- setNames(ph_tab$y, ph_tab$mag); sdv <- setNames(ph_tab$se, ph_tab$mag)
sub <- read.delim(args[5]); fams <- unique(sub$og[sub$var == args[6]])
L <- readLines(gzfile(args[4]))
ids <- sapply(strsplit(L, "\t"), `[`, 1); L <- L[ids %in% fams]; ids <- ids[ids %in% fams]
sp <- intersect(tr$tip.label, names(ph))
G <- t(vapply(L, function(l) { s <- strsplit(strsplit(l, "\t")[[1]][3], ",")[[1]]; as.numeric(sp %in% s) }, numeric(length(sp))))
rownames(G) <- ids; colnames(G) <- sp
cat(args[6], "species", length(sp), "families", nrow(G), "\n")
seed <- as.integer(args[7]); set.seed(seed)
plan(multicore, workers = as.integer(args[8]))
t0 <- Sys.time()
r <- repermulize_wrapper(ph[sp], G, tr, real_pheno_sd = sdv[sp], perm_method = "permutrate", n = 1000,
                         regression_method = "rlm", early_a = 10, early_p = 0.1,
                         use_futures = TRUE, verbose = TRUE, pb_type = "none")
cat("wrapper", format(Sys.time() - t0), "\n")
r <- t(as.matrix(r))  # one row per family, in the order of the rows of G (column names are mangled)
stopifnot(nrow(r) == nrow(G))
# t value of the observed phenotype, as in repermulize_test
red <- keep.tip(tr, sp); php <- ph[red$tip.label]
aug <- add_uncertainty_to_tree(red, php, sdv[red$tip.label])
cat("tip extension log10 scale, logit mix:", aug$best_par, "\n")
yp <- order_pic_wrapper(aug$aug_tree, php)
tv <- unlist(parallel::mclapply(rownames(G), function(o) {
  g <- order_pic_wrapper(aug$aug_tree, G[o, red$tip.label])
  summary(MASS::rlm(yp ~ g - 1))$coefficients[1, "t value"]
}, mc.cores = as.integer(args[8])))
out <- data.frame(og = rownames(G), var = args[6], seed = seed, t = tv, estimate = r[, "Estimate"],
                  p = r[, "p.value"], log10_scale = aug$best_par[1], logit_mix = aug$best_par[2])
write.table(out, args[9], sep = "\t", quote = FALSE, row.names = FALSE)
cat("done", format(Sys.time() - t0), "\n")
