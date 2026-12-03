
suppressMessages(library(ape))
a <- commandArgs(TRUE)
D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
Fl <- as.matrix(read.csv(a[2], row.names=1, check.names=FALSE))
tr <- tryCatch(bionjs(D), error=function(e) NULL)
if (!is.null(tr)) write.tree(tr, paste0(a[3], ".bionjs.tre"))
C <- ifelse(is.na(D), Fl, D); diag(C) <- 0
write.tree(fastme.bal(C, nni=TRUE, spr=TRUE), paste0(a[3], ".fillfme.tre"))
