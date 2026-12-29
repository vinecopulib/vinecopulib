# three more fresh data sets with clusters or ridges, chosen before any result, since tll is hardly ever selected on those of hold.R
out <- function(x, nm) { x <- as.matrix(x); storage.mode(x) <- "double"; x <- x[complete.cases(x), , drop = FALSE]; write.table(format(x, digits = 12, trim = TRUE), paste0(nm, ".txt"), row.names = FALSE, col.names = FALSE, quote = FALSE); cat(nm, dim(x), "\n") }
out(ggplot2::txhousing[, c("sales", "volume", "median", "listings", "inventory")], "txhouse5"); data(xclara, package = "cluster"); out(xclara, "xclara2"); out(iris[, 1:4], "iris4")
