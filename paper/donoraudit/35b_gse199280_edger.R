# GSE199280: edgeR quasi-likelihood test of injured versus healthy on the pseudobulk of 35_gse199280_contrast.py
# (plan notes/consequence_plan_2026-11-14.md, section B). Writes logs/gse199280_edger.tsv (read back by 35c into the project db).
suppressMessages({library(edgeR); library(duckdb)})
con <- dbConnect(duckdb(), "db/donoraudit.duckdb", read_only = TRUE)
pb <- dbGetQuery(con, "select * from gse199280_pseudobulk"); dbDisconnect(con, shutdown = TRUE)
person <- c(GSM5968653 = "A", GSM5968654 = "A", GSM5968655 = "A", GSM5968656 = "B", GSM5968657 = "A", GSM5968658 = "A")
cond <- c(GSM5968653 = "healthy", GSM5968654 = "healthy", GSM5968655 = "healthy", GSM5968656 = "injured", GSM5968657 = "injured", GSM5968658 = "injured")
out <- list()
for (what in c("all_cells", "col1a1_cells")) {
  M <- xtabs(as.formula(paste(what, "~ gene + gsm")), data = pb); M <- unclass(M); M <- M[, names(cond)]
  g <- factor(cond[colnames(M)], levels = c("healthy", "injured"))
  y <- DGEList(M, group = g); keep <- filterByExpr(y); y <- y[keep, , keep.lib.sizes = FALSE]; y <- calcNormFactors(y)
  # (i) as stated: six libraries are six donors, 3 healthy versus 3 injured
  d1 <- model.matrix(~ g); y1 <- estimateDisp(y, d1); f1 <- glmQLFit(y1, d1); t1 <- topTags(glmQLFTest(f1, coef = 2), n = Inf)$table
  n_stated <- sum(t1$FDR < 0.05)
  # (ii) as the reads show: person is the unit; one unit per person and condition (A healthy, A injured, B injured)
  unit <- paste(person[colnames(M)], cond[colnames(M)]); U <- sapply(split(colnames(M), unit), function(s) rowSums(y$counts[, s, drop = FALSE]))
  gu <- factor(sub("^. ", "", colnames(U)), levels = c("healthy", "injured")); pu <- factor(substr(colnames(U), 1, 1))
  du <- model.matrix(~ pu + gu); df_resid <- ncol(U) - qr(du)$rank
  # within-person view: man A only, libraries as replicates (3 healthy, 2 injured)
  a <- names(person)[person == "A"]; ya <- y[, a]; ga <- droplevels(g[match(a, colnames(y))]); da <- model.matrix(~ ga)
  ya <- estimateDisp(ya, da); ta <- topTags(glmQLFTest(glmQLFit(ya, da), coef = 2), n = Inf)$table
  lc <- cpm(y, log = TRUE, prior.count = 1); r <- cor(lc, method = "pearson")
  same <- r[outer(person[colnames(r)], person[colnames(r)], "==") & upper.tri(r)]; diff <- r[outer(person[colnames(r)], person[colnames(r)], "!=") & upper.tri(r)]
  out[[what]] <- data.frame(cells = what, genes_tested = nrow(y), de_stated_fdr05 = n_stated, units_reads = ncol(U), resid_df_reads = df_resid,
                            de_within_A_fdr05 = sum(ta$FDR < 0.05), r_same_person_median = median(same), r_same_person_min = min(same),
                            r_diff_person_median = median(diff), r_diff_person_max = max(diff))
  print(out[[what]])
}
write.table(do.call(rbind, out), "logs/gse199280_edger.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")
