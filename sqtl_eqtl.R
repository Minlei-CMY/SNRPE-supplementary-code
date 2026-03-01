libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
pacman::p_load(tidyverse, ggplot2, patchwork,data.table,VennDiagram,CMplot)
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

od <- file.path(run_home, "results/2.0.sqtl_eqtl/")
mkdir(od)

# nohup xargs -L 1 curl -O -J -L < files.txt &
# histone_meta <- fread(str_glue("{run_home}/data/histone_chip_seq_files/metadata.tsv")) %>% select(file = "File accession",histone = "Experiment target")
# walk(unique(histone_meta$histone),function(histone_tmp){
#   histone_name <- gsub("-human","",histone_tmp)
#   dir.create(str_glue("{run_home}/data/histone_chip_seq_files/{histone_name}"))
#   file_list <- histone_meta %>% filter(histone == histone_tmp) %>% pull(file)
#   walk(file_list,function(file_tmp){
#     file_path <- list.files(str_glue("{run_home}/data/histone_chip_seq_files/"),pattern = file_tmp,full.names = T)
#     file.rename(from = file_path,to = str_glue("{run_home}/data/histone_chip_seq_files/{histone_name}/{file_tmp}.bed.gz"))
#   })
# })

# zcat *gz|sort -k1,1 -k2,2n > merged_sorted.bed
# bedtools intersect -a UCEC_sQTLs.vcf -b ../../data/TF_chip_seq_files/merged_sorted.bed -wa | uniq > intersected_snps_tf.vcf
# bedtools intersect -a UCEC_sQTLs.vcf -b ../../data/histone_chip_seq_files/merged_sorted.bed -wa | uniq > intersected_snps_histone.vcf
# bedtools intersect -a ../../data/TF_chip_seq_files/merged_sorted.bed -b ../../data/histone_chip_seq_files/merged_sorted.bed -wa | uniq > intersected_snps_tf_histone.vcf

                
venn.plot <- draw.pairwise.venn(
  area1 = fread(str_glue("{run_home}/data/UCEC_sQTLs.csv")) %>% pull("SNP ID") %>% unique() %>% length(),
  area2 = fread(str_glue("{run_home}/data/TF_chip_seq_files/merged_sorted.bed")) %>% nrow(),
  cross.area = fread(str_glue("{run_home}/results/2.0.sqtl_eqtl/intersected_snps_tf.vcf")) %>% nrow(),
  category = c("RBP_sites","sQTLs"),scaled = F,
  fill = c("skyblue", "pink"),fontface = 5,
    cat.pos = c(-135, 135), 
    filename = NULL,
    col = "white",
    #lty = "white",
    alpha = 0.50,
    cat.cex = 1,cat.dist = 0.1,
    cat.fontface = "bold",
    margin = 0.1
)

pdf(str_glue("{od}/sQTL_TFs_RBP_venn.pdf"), width = 4, height = 4)
grid.draw(venn.plot)
dev.off()

sqtl_dat <- read.csv(str_glue("{run_home}/data/UCEC_sQTLs.csv")) %>% 
                mutate(snp_chr = str_split_i(SNP.position,":",1),
                snp_pos = as.numeric(str_split_i(SNP.position,":",2)),
                splice_chr = str_split_i(Splice.position,":",1),
                splice_pos = as.numeric(str_split_i(Splice.position,":",2)),
                distance_to_as = (snp_pos-splice_pos)/1000)
# UCEC eqtl data download from database online  http://gong_lab.hzau.edu.cn/PancanQTL/
# wget http://gong_lab.hzau.edu.cn/PancanQTL/static/download/whole_GWAS_eQTL_re_0711

#eqtl_dat <- fread(str_glue("{run_home}/data/whole_GWAS_eQTL_re_0711.txt")) %>% filter(cancer_type == "UCEC")
#eqtl_dat <- arrow::read_feather("/data/eQTL_database/eQTL/feather/all.feather")
eqtl_dat <- arrow::read_feather("/data/eQTL_database/eQTL/feather/FDR0.05.feather")

# CMplot(eqtl_dat %>% mutate(CHR = gsub("chr","",s_chr)) %>% 
#         select(SNP,CHR,BP = s_pos,P = "p-value"),
CMplot(eqtl_dat %>% select(SNP,chr,pos,pval),
       plot.type = "m",
       threshold =c(5E-8),
       threshold.col=c('black'),
       threshold.lty = c(1),
       threshold.lwd = c(1),
       amplify = T,
       signal.cex = c(1),
       signal.pch = c(10),
       signal.col =c("#d47a7a"))

venn.plot <- venn.diagram(
    x = list(
        eQTL = eqtl_dat$SNP,sQTL = sqtl_dat$SNP.ID
    ),
    cat.pos = c(-135, 135), # 集合名称分别在圈圈的什么角度
    filename = NULL,
    col = "white",scaled =F,
    fill = c( "#70bd5b","skyblue"),
    #lty = "blank",
    alpha = 0.50,
    cat.cex = 1,cat.dist = 0.1,
    cat.fontface = "bold",
    margin = 0.1
)
pdf(file = str_glue("{od}/sqtl_eqtl_venn.pdf"), height = 4, width = 4)
grid.draw(venn.plot)
dev.off()

intersect_snp <- Reduce(intersect, list(sQTL = sqtl_dat$SNP.ID,eQTL = eqtl_dat$SNP))
save(intersect_snp, file = str_glue("{od}/intersect_snp.RData"))

# sgene1 <- sqtl_dat %>% filter(SNP.ID %in% intersect_snp) %>% pull(Gene) %>% unique()
# sgene2 <- eqtl_dat %>% filter(SNP %in% intersect_snp) %>% pull(gene) %>% unique()
# #sgene1 <- c(sgene1,sgene2) %>% unique()
# write.csv(sgene1,str_glue("{od}/sgene_list.csv"))

sQTL <- sqtl_dat %>% filter(SNP.ID %in% intersect_snp) %>% 
                mutate(snp_chr = str_split_i(SNP.position,":",1),
                snp_pos = as.numeric(str_split_i(SNP.position,":",2)),
                splice_chr = str_split_i(Splice.position,":",1),
                splice_pos = as.numeric(str_split_i(Splice.position,":",2)),
                distance_to_as = (snp_pos-splice_pos)/1000)
vcf_data <- data.frame(
  CHROM = sapply(strsplit(sQTL$SNP.position, ":"), `[`, 1),
  POS = sapply(strsplit(sQTL$SNP.position, ":"), `[`, 2),
  ID = sQTL$SNP.ID,
  REF = sapply(strsplit(sQTL$Alleles, "/"), `[`, 1),
  ALT = sapply(strsplit(sQTL$Alleles, "/"), `[`, 2),
  QUAL = ".",
  FILTER = "PASS",
  INFO = "."
)
write.table(vcf_data, str_glue("{od}/UCEC_sQTLs_eqtl.vcf"), sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
header <- c(
  "##fileformat=VCFv4.2",
  "##INFO=<ID=UCEC_sQTL_eqtl,Number=0,Type=Flag,Description=\"UCEC splicing QTL_eqtl\">",
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
)
system(paste("echo '", paste(header, collapse="'\n'"), "' | cat - UCEC_sQTLs_eqtl.vcf > temp && mv temp UCEC_sQTLs_eqtl.vcf", sep=""))

