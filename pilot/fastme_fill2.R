
suppressMessages(library(ape))
a <- commandArgs(TRUE)
for (k in seq(1, length(a), by = 2)) {
  tryCatch({
    C <- as.matrix(read.csv(a[k], row.names=1, check.names=FALSE))
    write.tree(fastme.bal(C, nni=TRUE, spr=TRUE), a[k + 1])
  }, error = function(e) NULL)
}
