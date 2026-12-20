# Synthetic check of 24 Nov 2026 (originally rep_cmp.R in a session scratch folder; paths made arguments 2 Dec 2026).
# Runs the released repermulize code on the bacterial tree of the synthetic set (300 species, 200 families,
# planted effects on RS for og0-og9) and writes estimate and P value per family.
# Usage: Rscript rep_cmp.R RLIB MINI2_DIR OUT_TSV   (RLIB holds repermulize at commit e97d179 and its imports; seed 1)
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], .libPaths()))
suppressMessages({library(ape); library(castor); library(phylolm); library(dplyr); library(purrr); library(tibble); library(repermulize)})
tr <- read.tree(file.path(args[2], "bac120.tree")); tr$root.edge <- NULL
P <- read.delim(file.path(args[2], "q4_species_pref.tsv")); S <- read.delim(file.path(args[2], "se.tsv"))
ph <- setNames(P$RS_all, P$mag); sd <- setNames(S$se_RS, S$mag)
ph <- ph[tr$tip.label]; sd <- sd[tr$tip.label]
L <- readLines(gzfile(file.path(args[2], "og_by_species.tsv.gz")))
G <- t(sapply(L, function(l){ f<-strsplit(l,"\t")[[1]]; s<-strsplit(f[3],",")[[1]]; as.numeric(tr$tip.label %in% s)}))
rownames(G) <- sapply(strsplit(L,"\t"),`[`,1); colnames(G) <- tr$tip.label
set.seed(1)
aug <- add_uncertainty_to_tree(tr, ph, sd); print(aug$best_par)
r <- repermulize_wrapper(ph, G, tr, real_pheno_sd = sd, perm_method="permutrate", regression_method="rlm", n=1000, use_futures=FALSE, verbose=FALSE, pb_type="none")
write.table(r, args[3], sep="\t", quote=F)
