
suppressMessages(library(ape))
a <- commandArgs(TRUE); D <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
t0 <- proc.time()[3]; tr <- fastme.bal(D, nni=TRUE, spr=TRUE)
write.tree(tr, a[2]); cat(proc.time()[3] - t0, "\n")
