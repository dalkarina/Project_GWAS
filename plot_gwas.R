
args <- commandArgs(trailingOnly = TRUE)
gwas_dir <- args[1]
out_dir  <- args[2]

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

library(dplyr)
library(qqman)

# Wczytanie wynikow GWAS
glm_file <- Sys.glob(file.path(gwas_dir, "*.glm.linear"))
adj_file <- Sys.glob(file.path(gwas_dir, "*.glm.linear.adjusted"))

if (length(glm_file) == 0 || length(adj_file) == 0) {
  stop("Nie znaleziono plikow wynikowych GWAS.")
}

general_results <- read.table(
  glm_file[1],
  sep = "\t",
  header = TRUE,
  comment.char = "",
  check.names = FALSE
)

adjusted <- read.table(
  adj_file[1],
  sep = "\t",
  header = TRUE,
  comment.char = "",
  check.names = FALSE
) %>%
  select(ID, FDR_BH)

# Polaczenie wynikow regresji z korekta FDR
combined <- left_join(general_results, adjusted, by = "ID")


# QQ-plot
qq_data <- combined %>%
  filter(!is.na(P), P > 0, P <= 1)

png(file.path(out_dir, "qq_plot.png"),
    width = 800, height = 800, res = 150)

qq(qq_data$P, main = "QQ-plot")

dev.off()


# Manhattan plot
man_data <- combined %>%
  filter(
    !is.na(.data[["#CHROM"]]),
    !is.na(POS),
    !is.na(FDR_BH),
    FDR_BH > 0,
    FDR_BH <= 1
  )

# Przygotowanie numerow chromosomow
chr_values <- as.character(man_data[["#CHROM"]])
chr_num <- suppressWarnings(as.integer(chr_values))

if (anyNA(chr_num)) {
  chr_levels <- unique(chr_values)
  man_data$CHR_num <- match(chr_values, chr_levels)
} else {
  man_data$CHR_num <- chr_num
}

png(file.path(out_dir, "manhattan_plot.png"),
    width = 1400, height = 600, res = 150)

manhattan(
  x = man_data,
  chr = "CHR_num",
  bp = "POS",
  p = "FDR_BH",
  snp = "ID",
  genomewideline = 5,
  suggestiveline = FALSE
)

dev.off()
