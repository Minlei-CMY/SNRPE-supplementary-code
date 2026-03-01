libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
suppressMessages(library(tidyverse))
pacman::p_load(tidyverse,ggplot2, patchwork)


od <- file.path(run_home, "results/6.0.xgene_immune_cor/")
mkdir(od)


load(str_glue("{run_home}/data/TCGA-UCEC/data_exprs_FPKM.RData"))
load(str_glue("{run_home}/data/gene_map.RData"))
protein_gene <- gene_map %>% filter(gene_type == "protein_coding") %>% pull(gene_name)
exp <- log2(data_exprs_FPKM + 1) %>% as.data.frame() %>% filter(rownames(.) %in% protein_gene)


immunescore <- immune_score(
    exp = exp, arrays = FALSE, perm = 200, group_list = NULL,
    tumor = TRUE, scale_mrna = TRUE, od = str_glue("{od}/TME/"), ssgsea_geneSets = ssgsea_geneSets,
    method = c("cibersort")
)
save(immunescore, file = str_glue("{od}/immunescore.RData"))

load(str_glue("{od}/immunescore.RData"))
ciber_dat <- immunescore$cibersort %>% column_to_rownames("sample") %>% colMeans() %>% 
                as.data.frame() %>% rownames_to_column("cell_type") %>% rename(proportion = ".") %>% 
                mutate(proportion = 100 * proportion)
p <- ggplot(ciber_dat %>% filter(proportion > 0.5), aes(x = cell_type,y = proportion)) +
  geom_bar(aes(fill = cell_type),stat = "identity") +
  theme_classic() +
  labs(x = "", y = "Proportion of immune cells(%)") + coord_flip() +
  scale_fill_manual(values = color_fun4) +
  theme(legend.position = "none")
ggsave(filename = str_glue("{od}/immune_cell_proportion.pdf"), plot = p, width = 4, height = 4)

genelist <- read.csv(str_glue("{run_home}/results/5.0.xgene_mutation/sgene_symbol_list.csv")) %>% pull(x)
exprs <- t(exp) %>% as.data.frame()
identical(colnames(exp),immunescore$cibersort$sample)

cor <- psych::corr.test(exprs[,genelist[genelist %in% colnames(exprs)]], immunescore$cibersort %>% column_to_rownames("sample"), method = "spearman", adjust = "none")
r <- cor$r %>% reshape2::melt(varnames = c("sgene", "immune cells"), value.name = "cor")
p <- cor$p %>% reshape2::melt(varnames = c("sgene", "immune cells"), value.name = "pvalue")
res <- merge(r, p, by = c("immune cells", "sgene"))
write.table(res, file = str_glue("{od}/xgene_feature_cor_pval.txt"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = T)

show_feature <- res %>%
    filter(pvalue < 0.05) %>%
    group_by(sgene) %>%
    summarise(cor_gene_num = n()) %>%
    arrange(desc(cor_gene_num)) %>% head(30)
p <- res %>%
    mutate(pvalue = ifelse(pvalue < 0.05, pvalue, NA)) %>%
    filter(sgene %in% show_feature$sgene) %>%
    ggplot(data = ., mapping = aes(x = sgene, y = `immune cells`)) +
    geom_point(mapping = aes(colour = cor, size = -log(pvalue))) +
    theme_bw(10) +
    labs(x = "", y = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1,size = 5), panel.grid = element_blank()) +
    scale_size(range = c(0, 4)) +
    scale_color_gradient2(low = "#377EB8", high = "firebrick3", space = "Lab") +
    guides(colour = guide_colorbar(title = "Correlation"))
ggsave(filename = str_glue("{od}/immune_cells_xgene_corpoint.pdf"), plot = p, width = 6, height = 5)
