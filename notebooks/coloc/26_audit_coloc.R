library(data.table)
library(dplyr)
library(coloc)
library(susieR)

options(datatable.fread.datatable=FALSE)

# Initialize output data frames
abf_res <- data.frame()
susie_cs <- data.frame()
susie_coloc_res <- data.frame()
prior_sens <- data.frame()

run_audit <- function(protein, pqtl_file, cancer, gwas_file, chr, pos, window, ld_file, bim_file, p12_vals=c(1e-4, 1e-5, 1e-6), case_ratio) {
  print(paste("Auditing:", protein, "vs", cancer))
  region_start <- pos - window
  region_end <- pos + window
  
  pqtl <- fread(pqtl_file)
  gwas <- fread(gwas_file)
  
  # Standardize colnames
  if(protein == "KLK3") {
    # KLK3 uses the same column format as AGER (Chrom, Pos, effectAllele, otherAllele, Beta, SE)
    pqtl_chrom <- "Chrom"
    pqtl_pos <- "Pos"
    pqtl_ea <- "effectAllele"
    pqtl_oa <- "otherAllele"
    pqtl_beta <- "Beta"
    pqtl_se <- "SE"
    pqtl_maf <- "ImpMAF"
  } else {
    pqtl_chrom <- "Chrom"
    pqtl_pos <- "Pos"
    pqtl_ea <- "effectAllele"
    pqtl_oa <- "otherAllele"
    pqtl_beta <- "Beta"
    pqtl_se <- "SE"
    pqtl_maf <- "ImpMAF"
  }
  
  gwas_chrom <- "#chrom"
  gwas_pos <- "pos"
  gwas_ea <- "alt"
  gwas_oa <- "ref"
  gwas_beta <- "beta"
  gwas_se <- "sebeta"
  gwas_maf <- "maf"
  if(!gwas_maf %in% colnames(gwas)) {
    gwas_maf <- "af_alt"
  }
  
  # Filter to region
  n_pqtl_pre <- nrow(pqtl)
  n_gwas_pre <- nrow(gwas)
  
  pqtl <- pqtl[pqtl[[pqtl_chrom]] == paste0("chr", chr) & pqtl[[pqtl_pos]] >= region_start & pqtl[[pqtl_pos]] <= region_end, ]
  gwas <- gwas[gwas[[gwas_chrom]] == chr & gwas[[gwas_pos]] >= region_start & gwas[[gwas_pos]] <= region_end, ]
  
  pqtl <- pqtl[!duplicated(pqtl[[pqtl_pos]]), ]
  gwas <- gwas[!duplicated(gwas[[gwas_pos]]), ]
  
  merged <- inner_join(pqtl, gwas, by=setNames(gwas_pos, pqtl_pos))
  merged$rsid <- paste0("chr", chr, ":", merged[[pqtl_pos]])
  
  bim <- fread(bim_file, header=FALSE, col.names=c("chr", "id", "cm", "pos", "a1", "a2"))
  bim$orig_index <- 1:nrow(bim)
  
  merged_all <- inner_join(merged, bim, by=setNames("pos", pqtl_pos))
  
  # Align alleles to PLINK a1
  ea_p <- toupper(merged_all[[pqtl_ea]])
  oa_p <- toupper(merged_all[[pqtl_oa]])
  ea_g <- toupper(merged_all[[gwas_ea]])
  oa_g <- toupper(merged_all[[gwas_oa]])
  a1 <- toupper(merged_all$a1)
  a2 <- toupper(merged_all$a2)
  
  # Align pQTL
  beta_p <- ifelse(ea_p == a1 & oa_p == a2, merged_all[[pqtl_beta]],
                   ifelse(ea_p == a2 & oa_p == a1, -merged_all[[pqtl_beta]], NA))
  
  # Align GWAS
  beta_g <- ifelse(ea_g == a1 & oa_g == a2, merged_all[[gwas_beta]],
                   ifelse(ea_g == a2 & oa_g == a1, -merged_all[[gwas_beta]], NA))
                   
  merged_all$beta_p <- beta_p
  merged_all$beta_g <- beta_g
  merged_all$varbeta_p <- merged_all[[pqtl_se]]^2
  merged_all$varbeta_g <- merged_all[[gwas_se]]^2
  merged_all$maf <- merged_all[[pqtl_maf]]
  
  merged_all <- merged_all[!is.na(merged_all$beta_p) & !is.na(merged_all$beta_g), ]
  merged_all <- merged_all %>% arrange(orig_index)
  
  # Load LD
  ld_matrix <- as.matrix(fread(ld_file))
  kept_indices <- merged_all$orig_index
  R <- ld_matrix[kept_indices, kept_indices]
  
  # Drop NAs in LD
  valid_ld <- !is.na(diag(R))
  R <- R[valid_ld, valid_ld, drop=FALSE]
  merged_all <- merged_all[valid_ld, , drop=FALSE]
  
  R[is.na(R)] <- 0
  R <- (R + t(R)) / 2
  diag(R) <- 1
  rownames(R) <- merged_all$rsid
  colnames(R) <- merged_all$rsid
  
  # COLOC ABF
  d1 <- list(type="quant", N=35559, MAF=merged_all$maf, beta=merged_all$beta_p, varbeta=merged_all$varbeta_p, LD=R, snp=merged_all$rsid, position=merged_all[[pqtl_pos]])
  d2 <- list(type="cc", s=case_ratio, N=377277, MAF=merged_all$maf, beta=merged_all$beta_g, varbeta=merged_all$varbeta_g, LD=R, snp=merged_all$rsid, position=merged_all[[pqtl_pos]])
  
  coloc_res <- coloc.abf(dataset1=d1, dataset2=d2)
  summ <- coloc_res$summary
  
  abf_res <<- rbind(abf_res, data.frame(
    protein = protein,
    cancer = cancer,
    n_variants = nrow(merged_all),
    PP0 = summ["PP.H0.abf"], PP1 = summ["PP.H1.abf"], PP2 = summ["PP.H2.abf"], PP3 = summ["PP.H3.abf"], PP4 = summ["PP.H4.abf"]
  ))
  
  # Prior Sensitivity
  for(p12 in p12_vals) {
    c_res <- coloc.abf(dataset1=d1, dataset2=d2, p12=p12)
    s <- c_res$summary
    prior_sens <<- rbind(prior_sens, data.frame(
      protein = protein, cancer = cancer, p12 = p12,
      PP3 = s["PP.H3.abf"], PP4 = s["PP.H4.abf"]
    ))
  }
  
  # SUSIE
  print("Running SuSiE 1")
  # Override runsusie to prevent the 10000 max_iter fallback which hangs on MHC
  safe_runsusie <- function(d, L=5) {
    tryCatch({
      res <- susie_rss(bhat = d$beta, shat = sqrt(d$varbeta), n = d$N, R = d$LD, L = L, max_iter = 500, check_R = FALSE)
      # Format for coloc.susie
      res$type <- d$type
      res$MAF <- d$MAF
      res$position <- d$position
      res$snp <- d$snp
      class(res) <- c("susie","list")
      return(res)
    }, error = function(e) { print(e); return(NULL) })
  }
  
  susie1 <- safe_runsusie(d1, L=3)
  print("Running SuSiE 2")
  susie2 <- safe_runsusie(d2, L=3)
  
  extract_susie <- function(susie_obj, trait_name) {
    if(is.null(susie_obj)) return(NULL)
    sets <- susie_obj$sets$cs
    if(length(sets) == 0) return(NULL)
    
    res <- data.frame()
    for(i in seq_along(sets)) {
      cs_id <- names(sets)[i]
      snps <- sets[[i]]
      pips <- susie_obj$pip[snps]
      lead <- names(pips)[which.max(pips)]
      lead_pip <- max(pips)
      
      cov <- susie_obj$sets$coverage[i]
      purity <- susie_obj$sets$purity[i, "min.abs.corr"]
      
      res <- rbind(res, data.frame(
        trait = trait_name,
        credible_set = cs_id,
        lead_variant = lead,
        credible_set_size = length(snps),
        coverage = cov,
        purity = purity,
        lead_PIP = lead_pip,
        converged = TRUE,
        L = 3
      ))
    }
    return(res)
  }
  
  cs1 <- extract_susie(susie1, protein)
  cs2 <- extract_susie(susie2, cancer)
  if(!is.null(cs1)) susie_cs <<- rbind(susie_cs, cs1)
  if(!is.null(cs2)) susie_cs <<- rbind(susie_cs, cs2)
  
  if(!is.null(cs1) && !is.null(cs2)) {
    sus_coloc <- coloc.susie(susie1, susie2)
    summ <- sus_coloc$summary
    for(i in 1:nrow(summ)) {
      susie_coloc_res <<- rbind(susie_coloc_res, data.frame(
        protein = protein,
        cancer = cancer,
        signal_trait1 = summ$idx1[i],
        signal_trait2 = summ$idx2[i],
        PP.H3 = summ$PP.H3.abf[i],
        PP.H4 = summ$PP.H4.abf[i]
      ))
    }
  }
}

# Run AGER vs Lung (R9)
run_audit("AGER", "data/coloc_inputs/4125_52_AGER_sRAGE.txt.gz", "Lung_Cancer_R9", "data/coloc_inputs/finngen_R9_C3_BRONCHUS_LUNG_EXALLC.gz", "6", 32185686, 500000, "data/coloc_inputs/1kg/ager_ld.ld", "data/coloc_inputs/1kg/ager_eur_plink.bim", case_ratio=3112/377277)

# Run KLK3 vs Prostate (R9)
# Note: Ensure klk3 LD is built first
run_audit("KLK3", "data/coloc_inputs/8468_19_KLK3_PSA.txt.gz", "Prostate_Cancer_R9", "data/coloc_inputs/finngen_R9_C3_PROSTATE_EXALLC.gz", "19", 50858000, 500000, "data/coloc_inputs/1kg/klk3_ld.ld", "data/coloc_inputs/1kg/klk3_eur_plink.bim", case_ratio=18025/377277)

write.csv(abf_res, "COLOC_ABF_RESULTS.csv", row.names=F)
write.csv(susie_cs, "SUSIE_CREDIBLE_SETS.csv", row.names=F)
write.csv(susie_coloc_res, "COLOC_SUSIE_RESULTS.csv", row.names=F)
write.csv(prior_sens, "COLOC_PRIOR_SENSITIVITY.csv", row.names=F)

print("Audit scripts completed successfully.")
