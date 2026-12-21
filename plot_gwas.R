args <- commandArgs(trailingOnly = TRUE)
gwas_dir <- args[1]
out_dir  <- args[2]

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(qqman)
})

glm_files <- Sys.glob(file.path(gwas_dir, "*.glm.linear"))
if (length(glm_files) == 0) stop("Nie znaleziono plikow *.glm.linear w ", gwas_dir)

for (glm_file in glm_files) {
  
  # nazwa fenotypu z nazwy pliku: gwas.YPDCUSO410MM.glm.linear -> YPDCUSO410MM
  pheno <- sub("\\.glm\\.linear$", "", sub("^[^.]+\\.", "", basename(glm_file)))
  message("Fenotyp: ", pheno)
  
  res <- read.table(glm_file, sep = "\t", header = TRUE,
                    comment.char = "", check.names = FALSE) %>%
    rename(CHROM = `#CHROM`) %>%
    filter(!is.na(P), P > 0, P <= 1)
  
  # FDR z pliku .adjusted (do tabeli wynikow)
  adj_file <- paste0(glm_file, ".adjusted")
  if (file.exists(adj_file)) {
    adj <- read.table(adj_file, sep = "\t", header = TRUE,
                      comment.char = "", check.names = FALSE) %>%
      select(ID, BONF, FDR_BH)
    res <- left_join(res, adj, by = "ID")
  }
  
  # numery chromosomow
  chr_num <- suppressWarnings(as.integer(as.character(res$CHROM)))
  res$CHR_num <- if (anyNA(chr_num)) match(res$CHROM, unique(res$CHROM)) else chr_num
  
  n_var  <- nrow(res)
  bonf   <- -log10(0.05 / n_var)
  lambda <- median(qchisq(1 - res$P, 1)) / qchisq(0.5, 1)
  message(sprintf("  warianty: %d | lambda: %.3f | prog Bonferroniego: p < %.2e",
                  n_var, lambda, 0.05 / n_var))
  
  # QQ-plot (surowe p)
  png(file.path(out_dir, paste0("qq_", pheno, ".png")),
      width = 800, height = 800, res = 150)
  qq(res$P, main = sprintf("%s, lambda = %.2f", pheno, lambda))
  dev.off()
  
  # Manhattan (surowe p + linie progow)
  png(file.path(out_dir, paste0("manhattan_", pheno, ".png")),
      width = 1400, height = 600, res = 150)
  manhattan(res, chr = "CHR_num", bp = "POS", p = "P", snp = "ID",
            genomewideline = bonf,
            suggestiveline = -log10(1e-5),
            main = pheno)
  dev.off()
  
  # tabela 20 najlepszych wariantow
  top <- res %>%
    arrange(P) %>%
    select(any_of(c("CHROM", "POS", "ID", "REF", "ALT", "A1_FREQ",
                    "BETA", "SE", "P", "BONF", "FDR_BH"))) %>%
    head(20)
  write.table(top, file.path(out_dir, paste0("top_hits_", pheno, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  print(head(top, 10))
}