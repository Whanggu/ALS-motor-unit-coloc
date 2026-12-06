## Multi-signal colocalization (SuSiE-coloc) for the main ALS pairs, LD from 1000 Genomes phase 3 EUR (n = 503).
suppressMessages({library(coloc); library(susieR); library(data.table)})
cd <- Sys.getenv("ALS_SUSIE_DIR", "susie_input")  # per-pair aligned summary statistics and 1000G genotype matrices
idx <- fread(file.path(cd, "index.csv"))
s2 <- c(TBK1_H7_GLAUCOMA_NTG = 2938 / 400000, MOBP_FG_CVD = 0.5)
out <- list(); detail <- list()
for (i in seq_len(nrow(idx))) {
  pr <- idx$pair[i]
  d <- fread(file.path(cd, idx$file[i]))
  G <- as.matrix(fread(file.path(cd, idx$geno[i]), header = FALSE))
  R <- cor(t(G)); R[is.na(R)] <- 0; dimnames(R) <- list(d$snp, d$snp)
  D1 <- list(beta = setNames(d$b1, d$snp), varbeta = setNames(d$v1, d$snp), N = idx$N1[i], type = "cc", s = 27205 / 138086, snp = d$snp, LD = R)
  D2 <- if (idx$type2[i] == "quant") list(beta = setNames(d$b2, d$snp), varbeta = setNames(d$v2, d$snp), N = idx$N2[i], type = "quant", sdY = 1, snp = d$snp, LD = R) else
        list(beta = setNames(d$b2, d$snp), varbeta = setNames(d$v2, d$snp), N = idx$N2[i], type = "cc", s = s2[[pr]], snp = d$snp, LD = R)
  abf <- suppressMessages(coloc.abf(D1[c("beta", "varbeta", "type", "s", "snp")], if (D2$type == "quant") D2[c("beta", "varbeta", "type", "sdY", "snp")] else D2[c("beta", "varbeta", "type", "s", "snp")], p12 = 1e-5))$summary
  S1 <- tryCatch(suppressMessages(runsusie(D1, repeat_until_convergence = FALSE, maxit = 1000)), error = function(e) {message(pr, " S1: ", conditionMessage(e)); NULL})
  S2 <- tryCatch(suppressMessages(runsusie(D2, repeat_until_convergence = FALSE, maxit = 1000)), error = function(e) {message(pr, " S2: ", conditionMessage(e)); NULL})
  n1 <- if (is.null(S1)) NA else length(S1$sets$cs); n2 <- if (is.null(S2)) NA else length(S2$sets$cs)
  z1 <- d$b1 / sqrt(d$v1)
  kr <- tryCatch(kriging_rss(z1, R, n = idx$N1[i])$conditional_dist, error = function(e) NULL)
  row <- data.table(pair = pr, n_snps = nrow(d), abf_PP_H4 = abf[["PP.H4.abf"]], n_cs_ALS = n1, n_cs_trait2 = n2,
                    susie_n_cs_pairs = 0L, susie_max_PP_H4 = NA_real_, susie_PP_H3_at_max = NA_real_, hit_ALS = NA_character_, hit_trait2 = NA_character_,
                    gwas_ld_outliers = if (is.null(kr)) NA_integer_ else sum(kr$logLR > 2 & abs(kr$z) > 2))
  if (!is.na(n1) && !is.na(n2) && n1 > 0 && n2 > 0) {
    r <- suppressMessages(coloc.susie(S1, S2, p12 = 1e-5))$summary
    if (!is.null(r) && nrow(r)) {
      b <- r[which.max(r$PP.H4.abf), ]
      row$susie_n_cs_pairs <- nrow(r); row$susie_max_PP_H4 <- b$PP.H4.abf; row$susie_PP_H3_at_max <- b$PP.H3.abf
      row$hit_ALS <- b$hit1; row$hit_trait2 <- b$hit2
      detail[[pr]] <- cbind(pair = pr, as.data.table(r))
    }
  }
  out[[i]] <- row; print(row)
}
res <- rbindlist(out)
dir.create("revision", showWarnings = FALSE)
fwrite(res, "revision/SuSiE_coloc_main_pairs.csv")
if (length(detail)) fwrite(rbindlist(detail, fill = TRUE), "revision/SuSiE_coloc_credible_set_pairs.csv")
print(res[, .(pair, n_snps, abf_PP_H4, n_cs_ALS, n_cs_trait2, susie_n_cs_pairs, susie_max_PP_H4, susie_PP_H3_at_max, hit_ALS, hit_trait2, gwas_ld_outliers)], digits = 3)
