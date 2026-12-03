
suppressMessages(library(ape))
a <- commandArgs(TRUE); out <- a[1]; nstudy <- as.integer(a[2])
rd <- function(f) as.matrix(read.csv(f, row.names=1, check.names=FALSE))
D <- rd(paste0(out, ".D.csv")); V2 <- rd(paste0(out, ".V2.csv")); VE <- rd(paste0(out, ".VE.csv"))
save <- function(tr, name) if (!is.null(tr)) write.tree(tr, paste0(out, ".", name, ".tre"))
try1 <- function(expr) tryCatch(expr, error=function(e) NULL)
save(try1(mvrs(D, V2)), "mvrs_d2")
save(try1(mvrs(D, VE)), "mvrs_emp")
# SKIP_ADD is set by extras.py after additive() ran past its time limit on this matrix
if (Sys.getenv("SKIP_ADD") == "") {
A <- try1(additive(D))
if (!is.null(A)) dimnames(A) <- dimnames(D)  # additive() drops the taxon names
# four-point completion can blow up on noisy matrices with large missing blocks (values far below 0);
# FastME then segfaults, so treat out-of-range completions as failures
ok <- !is.null(A) && !anyNA(A) && min(A) >= 0 && max(A) <= 2 * max(D, na.rm=TRUE)
writeLines(if (is.null(A)) "error" else if (ok) "ok" else "out_of_range", paste0(out, ".add_status.txt"))
if (ok) save(try1(fastme.bal(A, nni=TRUE, spr=TRUE)), "add_fme")
}
if (nstudy > 1) {
  mats <- lapply(seq_len(nstudy), function(k) rd(paste0(out, ".S", k, ".csv")))
  w <- as.numeric(readLines(paste0(out, ".Sw.txt")))
  r <- try1(do.call(SDM, c(mats, as.list(w))))
  if (!is.null(r)) tryCatch({
    Dc <- r[[1]]; Vc <- r[[2]]
    Dc <- Dc[rownames(D), colnames(D)]; Vc <- Vc[rownames(D), colnames(D)]  # errors if SDM lost a taxon
    save(try1(mvrs(Dc, Vc)), "sdm_mvrs")
    save(try1(bionjs(Dc)), "sdm_bionjs")
  }, error=function(e) NULL)
}
