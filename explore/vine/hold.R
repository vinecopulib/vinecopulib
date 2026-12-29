# two real data sets nobody used before the rule was final
suppressMessages(library(xts)); out <- function(x, nm) { x <- as.matrix(x); storage.mode(x) <- "double"; x <- x[complete.cases(x), , drop = FALSE]; write.table(format(x, digits = 12, trim = TRUE), paste0(nm, ".txt"), row.names = FALSE, col.names = FALSE, quote = FALSE); cat(nm, dim(x), "\n") }
data(EURSTX_const, package = "qrmdata"); s <- EURSTX_const["2003-01-01/2015-12-31"]; ok <- colMeans(is.na(s)) < .02; r <- diff(log(s[, which(ok)[1:5]]))[-1]; cat(colnames(r), "\n"); out(coredata(r), "eurstx5")
data(cancer, package = "survival"); f <- survival::flchain; out(f[, c("age", "kappa", "lambda", "creatinine", "futime")], "flchain5")
