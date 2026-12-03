
suppressMessages(library(ape))
a <- commandArgs(TRUE); D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
N <- as.matrix(read.csv(a[2], row.names=1, check.names=FALSE)); out <- a[3]
V <- ifelse(N > 0, 1 / N, NA); diag(V) <- 0
fits <- list(njs = function() njs(D), bionjs = function() bionjs(D), mvrs = function() mvrs(D, V))
if (!anyNA(D)) fits$fastme <- function() fastme.bal(D, nni=TRUE, spr=TRUE)
for (m in names(fits)) {
  t0 <- proc.time()[3]
  tr <- tryCatch(fits[[m]](), error = function(e) NULL)
  if (is.null(tr)) { cat(m, "FAIL\n"); next }
  cat(m, proc.time()[3] - t0, "\n"); write.tree(tr, paste0(out, ".", m, ".tre"))
}
