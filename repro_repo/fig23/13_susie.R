args <- commandArgs(TRUE); n <- as.integer(args[1]); p <- as.integer(args[2]); d <- args[3]
.libPaths(c(file.path(Sys.getenv("HOME"), "Rlib"), .libPaths())); suppressMessages(library(susieR))
X <- matrix(readBin(file.path(d, "X.bin"), "double", n * p), n, p); y <- readBin(file.path(d, "y.bin"), "double", n)
fit <- susie(X, y, L = 5, coverage = 0.95, min_abs_corr = 0.5, standardize = FALSE, intercept = FALSE, max_iter = 200)
cs <- if (is.null(fit$sets$cs)) 0 else length(fit$sets$cs)
write.table(data.frame(var = seq_len(p), pip = fit$pip), file.path(d, "susie_pip.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat(cs, as.integer(fit$converged), "\n", file = file.path(d, "susie_meta.txt"))
