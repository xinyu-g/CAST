
suppressMessages(library(ape))
a <- commandArgs(TRUE)
C <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE))
write.tree(fastme.bal(C, nni=TRUE, spr=(a[3] == "spr")), a[2])
