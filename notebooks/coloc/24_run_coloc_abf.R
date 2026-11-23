library(data.table)
library(dplyr)
library(coloc)

# Define candidates
candidates <- list(
  AGER = list(
    file = "data/coloc_inputs/4125_52_AGER_sRAGE.txt.gz",
    chr = "6",
    pos = 32185686, # GRCh38
    pos_37 = 32142750,
    cancers = c("Lung_Cancer" = "finngen_R9_C3_BRONCHUS_LUNG_EXALLC.gz",
                "Colorectal_Cancer" = "finngen_R9_C3_COLORECTAL_EXALLC.gz")
  ),
  KLK3 = list(
    file = "data/coloc_inputs/8468_19_KLK3_PSA.txt.gz",
    chr = "19",
    pos = 42721614, # GRCh38
    pos_37 = 51353272,
    cancers = c("Prostate_Cancer" = "finngen_R9_C3_PROSTATE_EXALLC.gz")
  )
)

window_bp <- 500000
results_list <- list()

for(gene in names(candidates)) {
  info <- candidates[[gene]]
  
  region_start <- info$pos - window_bp
  region_end <- info$pos + window_bp
  
  cat("\n========================================\n")
  cat("Running", gene, "colocalization in window chr", info$chr, ":", region_start, "-", region_end, "\n")
  
  decode_file <- info$file
  if(!file.exists(decode_file)) {
    cat("Warning:", gene, "pQTL file not found! Expected at:", decode_file, "\n")
    next
  }
  
  # Load pQTL (deCODE format uses 'chr6' instead of '6')
  pqtl <- fread(cmd = paste0("gunzip -c ", decode_file, " | awk -v c=\"chr", info$chr, "\" -v s=", region_start, " -v e=", region_end, " 'NR==1 || ($1==c && $2>=s && $2<=e)'"))
  
  if(nrow(pqtl) < 10) {
    cat("Few variants found with GRCh38. Assuming GRCh37...\n")
    region_start_37 <- info$pos_37 - window_bp
    region_end_37 <- info$pos_37 + window_bp
    pqtl <- fread(cmd = paste0("gunzip -c ", decode_file, " | awk -v c=\"chr", info$chr, "\" -v s=", region_start_37, " -v e=", region_end_37, " 'NR==1 || ($1==c && $2>=s && $2<=e)'"))
  }
  
  if(!"Beta" %in% colnames(pqtl) && "effect" %in% colnames(pqtl)) setnames(pqtl, "effect", "Beta")
  if(!"Pval" %in% colnames(pqtl) && "pval" %in% colnames(pqtl)) setnames(pqtl, "pval", "Pval")
  if(!"SE" %in% colnames(pqtl) && "se" %in% colnames(pqtl)) setnames(pqtl, "se", "SE")
  
  pqtl <- pqtl %>% filter(!is.na(Beta) & !is.na(Pval) & !is.na(SE)) %>% mutate(varbeta = SE^2)
  
  for(cancer_name in names(info$cancers)) {
    gwas_file <- paste0("data/coloc_inputs/", info$cancers[[cancer_name]])
    if(!file.exists(gwas_file)) {
      cat(cancer_name, "GWAS file not found, skipping.\n")
      next
    }
    
    cat("Processing", cancer_name, "...\n")
    # FinnGen uses just '6' for chrom
    gwas <- fread(cmd = paste0("gunzip -c ", gwas_file, " | awk -v c=\"", info$chr, "\" -v s=", region_start, " -v e=", region_end, " 'NR==1 || ($1==c && $2>=s && $2<=e)'"))
    
    if(nrow(gwas) == 0) {
      cat("No variants found in GWAS region.\n")
      next
    }
    
    gwas <- gwas %>% filter(!is.na(beta) & !is.na(pval) & !is.na(sebeta)) %>% mutate(varbeta = sebeta^2)
    
    # Harmonize
    if("rsids" %in% colnames(pqtl) && "rsids" %in% colnames(gwas)) {
      pqtl$rsid <- sapply(strsplit(as.character(pqtl$rsids), ","), `[`, 1)
      gwas$rsid <- sapply(strsplit(as.character(gwas$rsids), ","), `[`, 1)
      
      # Drop NA and deduplicate
      pqtl <- pqtl %>% filter(!is.na(rsid) & rsid != "NA" & rsid != "") %>% distinct(rsid, .keep_all=TRUE)
      gwas <- gwas %>% filter(!is.na(rsid) & rsid != "NA" & rsid != "") %>% distinct(rsid, .keep_all=TRUE)
      
      merged <- inner_join(pqtl, gwas, by="rsid")
    } else {
      pqtl <- pqtl %>% distinct(Pos, .keep_all=TRUE)
      gwas <- gwas %>% distinct(pos, .keep_all=TRUE)
      merged <- inner_join(pqtl, gwas, by=c("Pos"="pos"))
      merged$rsid <- paste0("chr", info$chr, ":", merged$Pos)
    }
    
    if(nrow(merged) < 10) {
      cat("Insufficient overlapping variants (<10).\n")
      results_list[[paste(gene, cancer_name)]] <- data.frame(pair=paste0(gene, "-", cancer_name), window_kb=1000, nsnps=nrow(merged), PP0=NA, PP1=NA, PP2=NA, PP3=NA, PP4=NA, interpretation="not feasible", notes="<10 overlapping SNPs")
      next
    }
    
    merged <- merged %>% mutate(flip = case_when(effectAllele == alt & otherAllele == ref ~ FALSE, effectAllele == ref & otherAllele == alt ~ TRUE, TRUE ~ NA)) %>% filter(!is.na(flip))
    merged$beta_gwas_harmonized <- ifelse(merged$flip, -merged$beta, merged$beta)
    
    cat("Running coloc.abf with", nrow(merged), "harmonized SNPs...\n")
    
    d1 <- list(beta = merged$Beta, varbeta = merged$varbeta.x, type = "quant", snp = merged$rsid, sdY = 1, N = 35000)
    d2 <- list(beta = merged$beta_gwas_harmonized, varbeta = merged$varbeta.y, type = "cc", snp = merged$rsid, s = 0.05, N = 377277)
    
    coloc_res <- coloc.abf(dataset1=d1, dataset2=d2)
    
    pp <- coloc_res$summary
    pp_df <- data.frame(
      pair = paste0(gene, "-", cancer_name),
      window_kb = 1000, nsnps = pp["nsnps"],
      PP0 = pp["PP.H0.abf"], PP1 = pp["PP.H1.abf"], PP2 = pp["PP.H2.abf"], PP3 = pp["PP.H3.abf"], PP4 = pp["PP.H4.abf"]
    )
    
    pp_df$interpretation <- ifelse(pp_df$PP4 >= 0.8, "strong shared", ifelse(pp_df$PP4 >= 0.5, "moderate shared", ifelse(pp_df$PP3 > 0.5, "distinct signals", "insufficient/no evidence")))
    pp_df$notes <- "Successful run"
    results_list[[paste(gene, cancer_name)]] <- pp_df
  }
}

if(length(results_list) > 0) {
  final_res <- do.call(rbind, results_list)
  write.csv(final_res, "focused_coloc_check/results/coloc_abf_results.csv", row.names=FALSE)
  cat("\nColoc analysis complete! Results saved.\n")
} else {
  cat("\nNo results generated.\n")
}
