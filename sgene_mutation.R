libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
suppressMessages(library(tidyverse))
pacman::p_load(tidyverse, ggplot2, patchwork,biomaRt,maftools)


od <- file.path(run_home, "results/5.0.xgene_mutation/")
mkdir(od)

# 读数据
load(str_glue("{run_home}/data/TCGA-UCEC/data_CNV_Segment.RData"))
#load(str_glue("{run_home}/data/TCGA-UCEC/data_CNV_Gene.RData"))
load(str_glue("{run_home}/data/gene_map.RData"))
load(str_glue("{run_home}/data/TCGA-UCEC/data_SNV.RData"),verbose = T)

genelist <- read.csv(str_glue("{run_home}/results/3.0.snp_disease/sgene_list.csv")) %>% pull(x)
genelist[!genelist %in% gene_map$gene_name]
# [1] "ATPIF1"ATP5IF1    "ATP5SL"DMAC2    "MLF1IP"CENPU    "MRE11A"MRE11    "C14orf2"ATP5MJ   "PCNXL4"PCNX4   
# [7] "C2orf43"LDAH  "RQCD1"CNOT9     "MARCH2"MARCHF2    "SEPT2"SEPTIN6     "FAM154B"SAXO2   "FAM173A"ANTKMT  
# [13] "LRRC16A"CARMIL1   "C14orf159"DGLUCY "C1orf63"RSRP1
"MRE11" %in% gene_map$gene_name
genelist <- c(genelist[genelist %in% gene_map$gene_name],
            "ATP5IF1","DMAC2","CENPU","MRE11","ATP5MJ","PCNX4",
            "LDAH","CNOT9","MARCHF2","SEPTIN6","SAXO2","ANTKMT","CARMIL1","DGLUCY","RSRP1") %>% unique()
write.csv(genelist,str_glue("{od}/sgene_symbol_list.csv"))
cn_data_all <- map_df(genelist[genelist %in% gene_map$gene_name],function(gene){
  g_chr <- gene_map %>% filter(gene_name == gene) %>% pull(seqnames) %>% gsub("chr","",.)
  g_start <- gene_map %>% filter(gene_name == gene) %>% pull(start)
  g_end <- gene_map %>% filter(gene_name == gene) %>% pull(end)
  cn_data <- data_CNV_Segment %>% filter(substr(Sample,14,15)=="01") %>% 
              filter(Chromosome == g_chr & Start <= g_end & End >= g_start) %>% 
              mutate(Sample = substr(Sample,1,16)) %>% 
              dplyr::select(Sample,Chromosome, Start, End,Num_Probes,Segment_Mean)
})
cn_data_all <- cn_data_all %>% arrange(Chromosome) %>% unique()
cn_data_all <- data_CNV_Segment %>% filter(substr(Sample,14,15)=="01") %>%
               #mutate(Sample = substr(Sample,1,16)) %>%
               dplyr::select(Sample,Chromosome, Start, End,Num_Probes,Segment_Mean) %>% 
               arrange(Chromosome) %>% unique()
write.table(cn_data_all,file = str_glue("{od}/cnv_data_all.txt"),sep = "\t",quote = F,row.names = F)
write.table(cn_data_all,file = str_glue("{od}/cnv_data.txt"),sep = "\t",quote = F,row.names = F)
#https://gdc.cancer.gov/about-data/gdc-data-processing/gdc-reference-files
# hg38_marker_file <- data.table::fread(str_glue("{run_home}/data/snp6.na35.remap.hg38.subset.txt.gz"))
# hg_marker_file <- hg38_marker_file[hg38_marker_file$freqcnv == "FALSE",]
# hg_marker_file <- hg_marker_file[,c(1,2,3)]
# write.table(hg_marker_file,file = str_glue("{od}/hg38_marker.txt"),sep = "\t",quote = F,row.names = F)
# # # 进入虚拟环境
# conda activate /Pub/Users/cuiye/.conda/envs/GISTIC2/
# # 进入软件路径
# cd /Pub/Users/cuiye/.conda/envs/GISTIC2/Cellar/GISTIC2/external
# # 运行命令
# ./run_gistic_example  /Pub/Users/liff/project/F240712001-GWAS单细胞可变剪切子宫内膜耐药/results/5.0.xgene_mutation/sgene_cnv_out /Pub/Users/liff/project/F240712001-GWAS单细胞可变剪切子宫内膜耐药/results/5.0.xgene_mutation/cnv_data.txt
plot_gistic_cnv_single(od = od, input_dir = str_glue("{od}/cnv_out"), label = "TCGA_UCEC", conf = 90)

# load(str_glue("{run_home}/data/TCGA-UCEC/data_CNV_Gene.RData"))

# gene_cnv <- data_CNV_Gene[,-c(2,3)] %>% as.data.frame()
# rownames(gene_cnv) <- unlist(str_split(gene_cnv$`Gene Symbol`,"[.]",simplify=T))[,1]
# gene_cnv <- gene_cnv[,-1]

# gene_cnv <- exp_martix_id_convert_extract(input = gene_cnv, gene_map = gene_map,
#             type = c("protein_coding"), fun = c("median"))

# gene_cnv_p <- gene_cnv[rownames(gene_cnv) %in% genelist,]

# gene_cnv_p[gene_cnv_p > 0] <- "gain"
# gene_cnv_p[gene_cnv_p < 0] <- "loss"
# gene_cnv_p[gene_cnv_p == 0] <- "neutral"

# gene_cnv_plot <- as.data.frame(t(gene_cnv_p))
# gene_cnv_plot <- apply(gene_cnv_plot, 2, table)
# gene_cnv_plot <- as.data.frame(do.call(rbind,gene_cnv_plot))
# gene_cnv_plot$gene <- rownames(gene_cnv_plot)

# ggplot(gene_cnv_plot)+
#   geom_linerange(aes(x = gene ,ymin=0,ymax= ifelse(gain > loss, gain,loss)),
#                  linewidth=2,color="grey")+
#   geom_point(aes(x=gene, y=gain), color="red",size=4)+
#   geom_point(aes(x=gene, y=loss), color="blue",size=4)+
#   labs(x=NULL,y="CNV frequency")+
#   theme_bw()+
#   theme(axis.text.x = element_text(angle = 45,hjust = 1))

snv_dat <- read.maf(data_SNV)
pdf(file = str_glue("{od}/UCEC_mutation_summary.pdf"), height = 5, width = 8)
plotmafSummary(maf = snv_dat, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE, titvRaw = FALSE)
dev.off()

pdf(file = str_glue("{od}/UCEC_mutation_oncoplot.pdf"), height = 5, width = 5)
oncoplot(maf = snv_dat,top = 20)
dev.off()

snv_dat_sub <- subsetMaf(maf = snv_dat,genes = genelist)

pdf(file = str_glue("{od}/UCEC_mutation_snp_summary.pdf"), height = 5, width = 8)
plotmafSummary(maf = snv_dat_sub, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE, titvRaw = FALSE)
dev.off()

pdf(file = str_glue("{od}/UCEC_mutation_snp_oncoplot.pdf"), height = 5, width = 6)
oncoplot(maf = snv_dat_sub)
dev.off()

walk(snv_dat_sub@gene.summary$Hugo_Symbol %>% head(20),function(x){
  # x <- genelist[2] #2\5\6\7\8\9
  pdf(file = str_glue("{od}/lollipop/lollipop_{x}.pdf"), height = 5, width = 4)
  lollipopPlot(maf = snv_dat, gene = x, showDomainLabel = FALSE)
  dev.off()
})
