libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
pacman::p_load(tidyverse, ggplot2, patchwork,data.table,VennDiagram,CMplot)
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

od <- file.path(run_home, "results/3.0.snp_disease/")
mkdir(od)

load(str_glue("{run_home}/results/2.0.sqtl_eqtl/intersect_snp.RData"))
sqtl_dat <- read.csv(str_glue("{run_home}/data/UCEC_sQTLs.csv"))
disease_gwas <- fread(str_glue("{run_home}/data/R12_C3_CORPUS_UTERI_EXALLC.gz"))

CMplot(disease_gwas %>% dplyr::select(rsids,"#chrom",pos,pval),
       plot.type = "m",
       threshold =c(5E-6),
       threshold.col=c('black'),
       threshold.lty = c(1),
       threshold.lwd = c(1),
       amplify = T,
       signal.cex = c(1),
       signal.pch = c(10),
       signal.col =c("#d47a7a"))
CMplot(disease_gwas %>% dplyr::select(rsids,"#chrom",pos,pval),
        plot.type="q",box=FALSE,dpi=300,
		conf.int=TRUE,conf.int.col=NULL,threshold.col="red",threshold.lty=2,
		file.output=TRUE,verbose=TRUE,width=5,height=5)

# snp_disease <- intersect(intersect_snp,disease_gwas %>% filter(pval < 0.05) %>% pull(rsids))
# write.csv(snp_disease,str_glue("{od}/snp_disease_loci.csv"))

# sgene <- sqtl_dat %>% filter(SNP.ID %in% snp_disease) %>% pull(Gene) %>% unique()
# write.csv(sgene,str_glue("{od}/sgene_list.csv"))

snp_dat <- fread(str_glue("{run_home}/results/2.0.sqtl_eqtl/intersected_snps_eqtl_sqtl_tf.vcf")) %>% pull(V3)
snp_disease <- intersect(snp_dat,disease_gwas %>% filter(pval < 0.05) %>% pull(rsids))
sgene <- sqtl_dat %>% filter(SNP.ID %in% snp_disease) %>% pull(Gene) %>% unique()
write.csv(sgene,str_glue("{od}/sgene_list2.csv"))

genes <- intersect(sgene,exprs_degs$DEGs)
# [1] "GNPTG" "SIDT2"
write.csv(genes,str_glue("{od}/sgene_list_deg_inter.csv"))

