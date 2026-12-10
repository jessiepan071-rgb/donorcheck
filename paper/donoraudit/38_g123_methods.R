# GSE123604: score five reference-based deconvolution methods (plan notes/consequence_plan_2026-11-14.md, A3).
# Usage: Rscript 38_g123_methods.R <scoring> ; reads tables g123_in_<scoring>_expr (gene, lib, count), g123_in_<scoring>_role (lib, role:
# reference|test, line for references), g123_in_<scoring>_truth (lib, line, fraction) from db/donoraudit.duckdb, writes logs/g123_est_<scoring>.tsv.
suppressMessages({library(duckdb); library(nnls); library(limSolve); library(FARDEEP); library(EPIC); library(e1071)})
sc <- commandArgs(TRUE)[1]
con <- dbConnect(duckdb(), "db/donoraudit.duckdb", read_only = TRUE)
ex <- dbGetQuery(con, sprintf("select * from g123_in_%s_expr", sc)); role <- dbGetQuery(con, sprintf("select * from g123_in_%s_role", sc))
dbDisconnect(con, shutdown = TRUE)
M <- unclass(xtabs(count ~ gene + lib, data = ex)); M <- M[rowSums(M) > 0, ]
cpm <- t(t(M) / colSums(M)) * 1e6
lines <- c("MCF7", "Hs 343.T", "hTERT-HME1", "Namalwa")
ref <- sapply(lines, function(k) rowMeans(cpm[, role$lib[role$role == "reference" & role$line == k], drop = FALSE]))
con <- dbConnect(duckdb(), "db/donoraudit.duckdb", read_only = TRUE)
if (sprintf("g123_in_%s_refs", sc) %in% dbListTables(con)) {          # reference profiles given explicitly (reads scoring, amendment 1)
  rf <- dbGetQuery(con, sprintf("select * from g123_in_%s_refs", sc)); R2 <- unclass(xtabs(cpm ~ gene + line, data = rf))
  ref <- matrix(0, nrow(cpm), length(lines), dimnames = list(rownames(cpm), lines)); g <- intersect(rownames(cpm), rownames(R2)); ref[g, ] <- R2[g, lines]
}
dbDisconnect(con, shutdown = TRUE)
# signature: 200 genes per line with the largest log2 fold change over the highest other reference (CPM >= 10 in that line)
sig <- unique(unlist(lapply(lines, function(k) {
  o <- apply(ref[, setdiff(lines, k), drop = FALSE], 1, max); fc <- log2((ref[, k] + 1) / (o + 1)); fc[ref[, k] < 10] <- -Inf
  names(sort(fc, decreasing = TRUE))[1:200] })))
S <- ref[sig, ]; tests <- role$lib[role$role == "test"]; X <- cpm[sig, tests, drop = FALSE]
norm1 <- function(w) { w[w < 0] <- 0; w / sum(w) }
est <- list()
est$NNLS <- t(apply(X, 2, function(y) norm1(nnls::nnls(S, y)$x)))
est$`Constrained least squares` <- t(apply(X, 2, function(y) {   # DeconRNASeq's quadratic programme: w >= 0, sum(w) = 1
  norm1(lsei(A = S / max(S), B = y / max(S), E = matrix(1, 1, ncol(S)), F = 1, G = diag(ncol(S)), H = rep(0, ncol(S)), type = 2)$X) }))
est$FARDEEP <- { f <- fardeep(S, X, permn = 0); r <- as.matrix(f$relative.beta); r[, lines] }
est$EPIC <- { ep <- EPIC(bulk = cpm[, tests, drop = FALSE], reference = list(refProfiles = ref, sigGenes = sig, refProfiles.var = ref * 0 + 1),
                          mRNA_cell = setNames(rep(1, 4), lines), withOtherCells = FALSE, scaleExprs = TRUE)$mRNAProportions; ep[, lines] }
est$`nu-SVR (CIBERSORT)` <- t(apply(X, 2, function(y) {
  Sz <- (S - mean(S)) / sd(as.vector(S)); yz <- (y - mean(y)) / sd(y); best <- NULL
  for (nu in c(0.25, 0.5, 0.75)) {
    m <- svm(Sz, yz, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE); w <- as.vector(t(m$coefs) %*% m$SV)
    w <- norm1(w); r <- sqrt(mean((yz - Sz %*% w)^2)); if (is.null(best) || r < best$r) best <- list(w = w, r = r) }
  best$w }))
out <- do.call(rbind, lapply(names(est), function(m) { e <- est[[m]]; colnames(e) <- lines
  data.frame(method = m, lib = rep(rownames(e), 4), line = rep(lines, each = nrow(e)), estimate = as.vector(e)) }))
write.table(out, sprintf("logs/g123_est_%s.tsv", sc), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sc, "signature genes", length(sig), "tests", length(tests), "\n")
cat("versions:", paste(sapply(c("nnls", "limSolve", "FARDEEP", "EPIC", "e1071"), function(p) paste(p, packageVersion(p))), collapse = "; "), "\n")
