library(coloc); library(data.table)

dir <- "./"
gwas_file <- paste0(dir, "63064-conditioning-rounds-results.tsv")
eqtls <- list(
  list(name = "NucleusAccumbens_26555",  file = paste0(dir, "20017762800026555-conditioning-rounds-results.tsv"), n = 284),
  list(name = "CerebellarHemisphere_26549", file = paste0(dir, "20017762800026549-conditioning-rounds-results.tsv"), n = 276))

read_unc <- function(f) {
  d <- fread(f)
  d <- d[round == "unconditioned" & !is.na(beta)]
  d[!duplicated(cpra)]
}

g <- read_unc(gwas_file)
res <- list()

for (e in eqtls) {
  q <- read_unc(e$file)
  common <- intersect(g$cpra, q$cpra)
  gg <- g[cpra %in% common][order(cpra)]
  qq <- q[cpra %in% common][order(cpra)]
  cat(e$name, "- shared variants:", length(common), "\n")

  d1 <- list(snp = gg$cpra, beta = gg$beta, varbeta = gg$standard_error^2,
             MAF = gg$minor_allele_frequency, N = 161740, s = 2864/161740, type = "cc")

  for (sd in c(0.15, 0.3, 0.5)) {
    d2 <- list(snp = qq$cpra, beta = qq$beta, varbeta = qq$standard_error^2,
               MAF = qq$minor_allele_frequency, N = e$n, sdY = sd/0.15, type = "quant")
    s <- suppressMessages(coloc.abf(d1, d2))$summary
    res[[length(res) + 1]] <- data.table(eqtl = e$name, eqtl_prior_sd = sd, n_snps = s[["nsnps"]],
      H0 = s[["PP.H0.abf"]], H1 = s[["PP.H1.abf"]], H2 = s[["PP.H2.abf"]],
      H3 = s[["PP.H3.abf"]], H4 = s[["PP.H4.abf"]])
  }
}

res <- rbindlist(res)
print(res, digits = 3)
fwrite(res, paste0(dir, "coloc_results.tsv"), sep = "\t")
