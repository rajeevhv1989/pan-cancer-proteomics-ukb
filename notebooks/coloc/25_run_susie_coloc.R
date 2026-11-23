library(data.table)
library(dplyr)
library(coloc)
library(susieR)

# Configuration
gene_chr <- "6"
gene_pos <- 32185686
window_bp <- 500000
region_start <- gene_pos - window_bp
region_end <- gene_pos + window_bp

print("Loading GWAS and pQTL data...")
pqtl <- fread("data/coloc_inputs/4125_52_AGER_sRAGE.txt.gz")
gwas <- fread("data/coloc_inputs/finngen_R9_C3_COLORECTAL_EXALLC.gz")

# Filter to region
pqtl <- pqtl[Chrom == paste0("chr", gene_chr) & Pos >= region_start & Pos <= region_end]
gwas <- gwas[`#chrom` == gene_chr & pos >= region_start & pos <= region_end]

# Harmonize datasets (using chr:pos as rsid)
pqtl <- pqtl %>% distinct(Pos, .keep_all=TRUE)
gwas <- gwas %>% distinct(pos, .keep_all=TRUE)
merged <- inner_join(pqtl, gwas, by=c("Pos"="pos"))
merged$rsid <- paste0("chr", gene_chr, ":", merged$Pos)

print("Loading PLINK bim file...")
bim <- fread("data/coloc_inputs/1kg/ager_eur_plink.bim", col.names=c("chr", "id", "cm", "pos", "a1", "a2"))
bim$orig_index <- 1:nrow(bim)

# Merge with our harmonized data
merged_all <- inner_join(merged, bim, by=c("Pos"="pos"))

# Align alleles with PLINK's A1 (which the LD matrix is based on)
# pQTL uses effectAllele as effect allele
effect_pqtl <- toupper(merged_all$effectAllele)
a1 <- toupper(merged_all$a1)
a2 <- toupper(merged_all$a2)

merged_all$beta_pqtl_aligned <- ifelse(effect_pqtl == a1, merged_all$Beta, 
                                    ifelse(effect_pqtl == a2, -merged_all$Beta, NA))
merged_all$varbeta_pqtl <- merged_all$SE^2

# GWAS uses alt as effect allele
effect_gwas <- toupper(merged_all$alt)
merged_all$beta_gwas_aligned <- ifelse(effect_gwas == a1, merged_all$beta, 
                                    ifelse(effect_gwas == a2, -merged_all$beta, NA))
merged_all$varbeta_gwas <- merged_all$sebeta^2

# Drop any SNPs that couldn't be aligned (e.g., multiallelic or indels that don't match)
merged_all <- merged_all %>% 
  filter(!is.na(beta_pqtl_aligned) & !is.na(beta_gwas_aligned)) %>%
  distinct(Pos, .keep_all = TRUE)

print(paste("Number of aligned SNPs:", nrow(merged_all)))

if(nrow(merged_all) == 0) {
  stop("No SNPs remained after allele alignment!")
}

# Ensure the order matches the bim file exactly for the remaining SNPs
merged_all <- merged_all %>% arrange(orig_index)

print("Loading LD Matrix...")
# The LD matrix has rows/cols corresponding to the original bim file.
# We must extract only the rows/cols that remain in merged_all.
ld_matrix <- fread("data/coloc_inputs/1kg/ager_ld.ld", data.table=FALSE)
ld_matrix <- as.matrix(ld_matrix)

# Subset LD matrix to the remaining aligned SNPs
kept_indices <- merged_all$orig_index
R <- ld_matrix[kept_indices, kept_indices]

# Drop SNPs with NA in LD matrix (e.g. monomorphic in 1KG EUR)
valid_ld <- !is.na(diag(R))
if(any(!valid_ld)) {
  print(paste("Dropping", sum(!valid_ld), "SNPs due to NA on LD matrix diagonal (likely monomorphic in 1KG EUR)"))
  R <- R[valid_ld, valid_ld, drop=FALSE]
  merged_all <- merged_all[valid_ld, , drop=FALSE]
}

# Set any remaining NAs (e.g. from PLINK missing pairs) to 0
R[is.na(R)] <- 0

# Fix any slight non-positive-definite issues from correlation matrix rounding
R <- (R + t(R)) / 2
diag(R) <- 1
rownames(R) <- merged_all$rsid
colnames(R) <- merged_all$rsid

# Create coloc datasets
d1 <- list(
  type = "quant",
  N = 35559,
  MAF = merged_all$ImpMAF,
  beta = merged_all$beta_pqtl_aligned,
  varbeta = merged_all$varbeta_pqtl,
  LD = R,
  snp = merged_all$rsid,
  position = merged_all$Pos
)

d2 <- list(
  type = "cc",
  s = 9891 / 377277, # FinnGen R9 Colorectal Cancer approx case ratio
  N = 377277,
  MAF = merged_all$ImpMAF,
  beta = merged_all$beta_gwas_aligned,
  varbeta = merged_all$varbeta_gwas,
  LD = R,
  snp = merged_all$rsid,
  position = merged_all$Pos
)

print("Running SuSiE on pQTL (AGER)...")
susie1 <- runsusie(d1)
print(summary(susie1))

print("Running SuSiE on GWAS (Lung Cancer)...")
susie2 <- runsusie(d2)
print(summary(susie2))

if(requireNamespace("susieR", quietly=TRUE)) {
  print("Running Coloc-SuSiE...")
  res <- coloc.susie(susie1, susie2)
  print(summary(res))
  
  # Save results
  capture.output(summary(res), file="focused_coloc_check/results/coloc_susie_ager_lung.txt")
}
