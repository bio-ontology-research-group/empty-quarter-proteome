# Synthetic check of 24 Nov 2026: ashr::ash posterior means and SDs for x.txt, s.txt written by t_rlm.py.
# Usage: Rscript ash_cmp.R RLIB X_TXT S_TXT OUT_TSV   (RLIB holds ashr 2.2)
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], .libPaths())); library(ashr)
x <- scan(args[2], quiet=T); s <- scan(args[3], quiet=T)
a <- ash(x, s, mixcompdist="halfuniform", prior="nullbiased", nullweight=10, df=Inf)
write.table(data.frame(pm=a$result$PosteriorMean, psd=a$result$PosteriorSD), args[4], sep="\t", row.names=F)
g <- get_fitted_g(a); print(round(cbind(g$a, g$b, g$pi), 4))
