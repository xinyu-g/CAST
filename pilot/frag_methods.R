
suppressMessages(library(ape))
a <- commandArgs(TRUE); pre <- a[1]
rd <- function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))
D <- rd(paste0(pre, ".D.csv")); V <- rd(paste0(pre, ".V.csv"))
save <- function(tr, name) if (!is.null(tr)) write.tree(tr, paste0(pre, ".", name, ".tre"))
try1 <- function(expr) tryCatch(expr, error=function(e) NULL)
b <- try1(bionjs(D)); save(b, "bionjs")
save(try1(njs(D)), "njs"); save(try1(mvrs(D, V)), "mvrs")
start <- b
if (is.null(start)) {  # fall back to average linkage with missing entries set to the largest distance
  F <- D; F[is.na(F)] <- max(D, na.rm=TRUE)
  start <- as.phylo(hclust(as.dist(F), method="average"))
}
T <- cophenetic(start)[rownames(D), colnames(D)]
miss <- is.na(D); obs <- !miss & row(D) != col(D)
fit <- lm(D[obs] ~ T[obs])
for (v in c("raw", "cal")) {
  C <- D
  C[miss] <- if (v == "raw") T[miss] else coef(fit)[1] + coef(fit)[2] * T[miss]
  C[C < 0] <- 0; diag(C) <- 0
  save(try1(fastme.bal(C, nni=TRUE, spr=TRUE)), paste0("fill_", v))
}
