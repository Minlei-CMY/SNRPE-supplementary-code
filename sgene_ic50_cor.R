
libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
suppressMessages(library(tidyverse))
pacman::p_load(tidyverse, ggplot2, patchwork)


od <- file.path(run_home, "results/7.0.xgene_ic50_cor/")
mkdir(od)


load(str_glue("{run_home}/data/TCGA-UCEC/data_exprs_FPKM.RData"))
load(str_glue("{run_home}/data/gene_map.RData"))
protein_gene <- gene_map %>% filter(gene_type == "protein_coding") %>% pull(gene_name)
exp <- log2(data_exprs_FPKM + 1) %>% as.data.frame() %>% filter(rownames(.) %in% protein_gene)


database <- "GDSC2"


data_ic50 <- oncoPredict_calcPhenotype(
    valid_exp = exp, database = database,
    drug_list = NULL,
    train_exp = NULL, train_ptype = NULL, od = str_glue("{od}/{database}")
)
data_ic50 <- read.csv(file = str_glue("{od}/{database}/calcPhenotype_Output/DrugPredictions.csv"), row.names = 1, check.names = FALSE)
genelist <- read.csv(str_glue("{run_home}/results/5.0.xgene_mutation/sgene_symbol_list.csv")) %>% pull(x)
drug_info <- read.csv(file = str_glue("{run_home}/data/PANCANCER_ANOVA_Tue_Oct_29_06_43_35_2024.csv"), check.names = FALSE) %>% 
                mutate(drug = paste(`Drug name`,`Drug ID`,sep ="_")) %>% dplyr::select(drug,pathway = "Target Pathway") %>% unique()
identical(colnames(exp),rownames(data_ic50))
exprs <- t(exp)
cor <- psych::corr.test(exprs[,genelist[genelist %in% colnames(exprs)]], data_ic50, method = "spearman", adjust = "none")
r <- cor$r %>% reshape2::melt(varnames = c("gene", "ic50"), value.name = "cor")
p <- cor$p %>% reshape2::melt(varnames = c("gene", "ic50"), value.name = "pvalue")
res <- merge(r, p, by = c("ic50", "gene"))
res <- res %>% inner_join(drug_info,by = join_by("ic50" == "drug"))
write.table(res, file = str_glue("{od}/gene_ic50_cor_pval.txt"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = T)

res <- data.table::fread(str_glue("{od}/gene_ic50_cor_pval.txt")) %>% mutate(drug = str_split_i(ic50,"_",1))

res <- res %>% filter(pvalue < 0.05,pathway != "",pathway != "Other") %>% 
        mutate(p_or_n_cor = ifelse(cor > 0,"positive","negative"))

show_feature <- res %>%
    group_by(ic50) %>%
    summarise(cor_gene_num = n()) %>%
    arrange(desc(cor_gene_num)) %>% head(50) %>% pull(ic50)

plot_feature <- res %>% filter(ic50 %in% show_feature) %>% 
    group_by(ic50,p_or_n_cor) %>%
    summarise(cor_gene_num = n()) %>%
    arrange(desc(cor_gene_num)) %>% 
    mutate(drug = str_split_i(ic50,"_",1))

p <- ggplot(plot_feature, aes(x = cor_gene_num,y = drug)) +
            geom_bar(stat = "identity",aes(fill = p_or_n_cor), position = position_dodge(),width = 0.8) +
            theme_classic() + scale_fill_manual(values = c("blue","red"))+
            labs(x = str_glue("Number of associated genes"), y = "") +
            theme(legend.position = "right",axis.text.x = element_text(size = 5)) +
            ggrepel::geom_text_repel(aes(x = cor_gene_num,y = drug,label = cor_gene_num),size = 2)
ggsave(filename = str_glue("{od}/sgene_drug_cor.pdf"), plot = p, width = 5, height = 6)

p <- ggplot(plot_feature %>% filter(p_or_n_cor == "positive"), aes(x = cor_gene_num,y = drug)) +
            geom_bar(stat = "identity", width = 0.8,fill = "red") +
            theme_classic() + 
            labs(x = str_glue("Number of positive associated genes"), y = "") +
            theme(legend.position = "none",axis.text.x = element_text(size = 5)) +
            geom_text(aes(x = cor_gene_num,y = drug,label = cor_gene_num))
ggsave(filename = str_glue("{od}/sgene_drug_positive.pdf"), plot = p, width = 5, height = 6)

p <- ggplot(plot_feature %>% filter(p_or_n_cor == "negative"), aes(x = cor_gene_num,y = drug)) +
            geom_bar(stat = "identity", width = 0.8,fill = "blue") +
            theme_classic() + 
            labs(x = str_glue("Number of negative associated genes"), y = "") +
            theme(legend.position = "none",axis.text.x = element_text(size = 5)) +
            geom_text(aes(x = cor_gene_num,y = drug,label = cor_gene_num))
ggsave(filename = str_glue("{od}/sgene_drug_negative.pdf"), plot = p, width = 5, height = 6)

pathway_feature <- res %>% filter(ic50 %in% show_feature) %>% 
    group_by(pathway) %>%
    summarise(cor_gene_num = n()) %>%
    arrange(desc(cor_gene_num)) %>% head(1) %>% pull(pathway)

show_genes <- res %>% filter(pathway == pathway_feature,ic50 %in% show_feature) %>% 
    group_by(gene) %>%
    summarise(cor_gene_num = n()) %>%
    arrange(desc(cor_gene_num)) %>% head(30) %>% pull(gene)

show_drug <- res %>% filter(pathway == pathway_feature,ic50 %in% show_feature) %>% pull(drug) %>% unique()
p <- res %>%
    filter(gene %in% show_genes,drug %in% show_drug) %>%
    ggplot(data = ., mapping = aes(x = drug, y = gene)) +
    geom_point(mapping = aes(colour = cor, size = -log(pvalue))) +
    theme_bw(10) + 
    labs(x = "", y = "") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1), panel.grid = element_blank()) +
    scale_size(range = c(0, 4)) +
    scale_color_gradient2(low = "#377EB8", high = "firebrick3", space = "Lab") +
    guides(colour = guide_colorbar(title = "Correlation"))
ggsave(filename = str_glue("{od}/drug_xgene_corpoint.pdf"), plot = p, width = 4, height = 5)
