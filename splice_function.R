libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
pacman::p_load(tidyverse, ggplot2, patchwork,data.table,ggrepel,CMplot)

od <- file.path(run_home, "results/1.0.splice_function/")
mkdir(od)

splice_dat <- read.csv(str_glue("{run_home}/data/UCEC_sQTLs.csv")) %>% 
                mutate(snp_chr = str_split_i(SNP.position,":",1),
                snp_pos = as.numeric(str_split_i(SNP.position,":",2)),
                splice_chr = str_split_i(Splice.position,":",1),
                splice_pos = as.numeric(str_split_i(Splice.position,":",2)),
                distance_to_as = (snp_pos-splice_pos)/1000)

splice_dat[1,]
ggplot(splice_dat %>% filter(Beta>0),aes(x=-log10(`P.value`),y = `Beta`))+
  geom_point()

CMplot(splice_dat %>% mutate(CHR = gsub("chr","",snp_chr)) %>% 
        select(SNP = SNP.ID,CHR,BP = snp_pos,P = P.value),
       plot.type = "m",
       threshold =c(5E-8),
       threshold.col=c('black'),
       threshold.lty = c(1),
       threshold.lwd = c(1),
       amplify = T,
       signal.cex = c(1),
       signal.pch = c(10),
       signal.col =c("#d47a7a"))
p <- ggplot(splice_dat) + 
        geom_point(aes(x = distance_to_as,y = -log10(P.value)),colour ="#5656c2",alpha = 0.5) +
        theme_bw(10) +
    labs(x = "Distance to AS(Kb)", y = "P value of sQTLs(-log10)") +
    theme(panel.grid = element_blank())
ggsave(filename = str_glue("{od}/snp_distance_to_AS.pdf"), plot = p, width = 4, height = 3)

# Create a VCF-like data frame
vcf_data <- data.frame(
  CHROM = sapply(strsplit(splice_dat$SNP.position, ":"), `[`, 1),
  POS = sapply(strsplit(splice_dat$SNP.position, ":"), `[`, 2),
  ID = splice_dat$SNP.ID,
  REF = sapply(strsplit(splice_dat$Alleles, "/"), `[`, 1),
  ALT = sapply(strsplit(splice_dat$Alleles, "/"), `[`, 2),
  QUAL = ".",
  FILTER = "PASS",
  INFO = "."
)

# Write to VCF file
write.table(vcf_data, str_glue("{od}/UCEC_sQTLs.vcf"), sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
header <- c(
  "##fileformat=VCFv4.2",
  "##INFO=<ID=UCEC_sQTL,Number=0,Type=Flag,Description=\"UCEC splicing QTL\">",
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
)
system(paste("echo '", paste(header, collapse="'\n'"), "' | cat - UCEC_sQTLs.vcf > temp && mv temp UCEC_sQTLs.vcf", sep=""))

# export JAVA_HOME=/Pub/Users/liff/software/jdk-23.0.1
# export PATH=$JAVA_HOME/bin:$PATH
# java -jar snpEff.jar databases > all_annoation_dat.txt
# java -jar snpEff.jar download GRCh38.99
# java -jar snpEff.jar ann GRCh38.99 UCEC_sQTLs.vcf > UCEC_sQTLs_snpeff.vcf

# Read the VCF file as a regular text file
vcf_dat <- fread(str_glue("{od}/UCEC_sQTLs_snpeff.vcf"),skip = "#")
colnames(vcf_dat) <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")

ann_columns <- c("Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID", 
                 "Feature_Type", "Feature_ID", "Transcript_BioType", "Rank",
                 "HGVS.c", "HGVS.p", "cDNA.pos", "CDS.pos", "AA.pos", "Distance", "ERRORS_WARNINGS_INFO")

vcf_dat <- vcf_dat %>% separate(INFO, into = ann_columns, sep = "\\|", fill = "right")
table(vcf_dat$Annotation)

vcf_dat <- vcf_dat %>% mutate(
  SimplifiedEffect = case_when(
  grepl("&", Annotation) ~ "Mix",
  grepl("intron", Annotation) ~ "Intron",
  grepl("splice", Annotation) ~ "Splice region",
  grepl("missense", Annotation) ~ "Missense",
  grepl("3_prime", Annotation) ~ "3'UTR",grepl("5_prime", Annotation) ~ "5'UTR",
  grepl("intragenic", Annotation) ~ "Intergenic",
  grepl("upstream", Annotation) ~ "Upstream",grepl("downstream", Annotation) ~ "Downstream",
  grepl("non_coding", Annotation) ~ "Non coding",
  TRUE ~ "Other"
))
table(vcf_dat$SimplifiedEffect)
write.csv(vcf_dat,str_glue("{od}/sQTLs_anno.csv"))

vcf_dat$CHROM <- factor(vcf_dat$CHROM, levels = paste0("chr", c(1:22, "X", "Y")))

# Create the plot
p <- ggplot(vcf_dat, aes(x = CHROM, y = as.numeric(POS), color = SimplifiedEffect)) +
  geom_point(alpha = 0.6) +
  scale_y_log10() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(x = "Chromosome", y = "Position (log10 scale)", 
       color = "Effect", title = "SNP Locations Across the Genome") +
  scale_color_brewer(palette = "Set3")

p <- p + geom_text_repel(data = subset(vcf_dat, Annotation_Impact == "HIGH"), 
                    aes(label = Gene_Name), 
                    size = 3, 
                    box.padding = 0.5, 
                    point.padding = 0.5,
                    segment.color = 'grey50')
ggsave(filename = str_glue("{od}/snp_location_name.pdf"), plot = p, width = 8, height = 5)

# Distribution of effects
p <- ggplot(vcf_dat, aes(x = SimplifiedEffect)) +
  geom_bar(aes(fill = SimplifiedEffect)) +
  theme_minimal() +
  labs(x = "Effect", y = "Count", title = "Distribution of SNP Effects") +
  scale_fill_brewer(palette = "Set3") + guides(fill = guide_legend(ncol = 1,override.aes = list(.2)))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),legend.key.size = unit(10, "pt"))
ggsave(filename = str_glue("{od}/effect_distribution.pdf"), plot = p, width = 4, height = 3)

effect_counts <- vcf_dat %>%
  dplyr::count(SimplifiedEffect) %>%
  mutate(prop = n / sum(n),
         percentage = prop * 100,
         label = paste0(SimplifiedEffect, "\n", round(percentage, 1), "%"))

# Create the pie chart
p <- ggplot(effect_counts, aes(x = "", y = prop, fill = SimplifiedEffect)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  theme_void() +
  theme(legend.position = "right",legend.key.size = unit(10, "pt")) +
  geom_text_repel(aes(label = SimplifiedEffect),
            position = position_stack(vjust = 0.5),
            size = 4) +
  scale_fill_brewer(palette = "Set3") +
  labs(title = "Proportion of SNP Effects",
       fill = "Effect")
ggsave(filename = str_glue("{od}/effect_distribution_pie.pdf"), plot = p, width = 4, height = 3)
