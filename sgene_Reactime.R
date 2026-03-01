libSources <- list.files("/Pub/Users/cuiye/RCodes/ProjectCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources, source))
options(bitmapType = "cairo")
suppressMessages(library(tidyverse))
pacman::p_load(tidyverse, Seurat, ggplot2, patchwork)


od <- file.path(run_home, "results/4.0.xgene_gokegg_survival/")
mkdir(od)

genelist <- read.csv(str_glue("{run_home}/results/3.0.snp_disease/sgene_list.csv")) %>% pull(x)

gene_enrich <- enrich(
        genetype = "sGenes", genelist = genelist, od = str_glue("{od}/"), organism = "hsa",
        pAdjustMethod = "none", color_fun = c("#2A7377", "white", "#B01A5B")
    )

save(gene_enrich, file = str_glue("{od}/gene_enrich.RData"))

gene_enrich <- enrich_Reactome(
        genetype = "sGenes", genelist = genelist, od = str_glue("{od}/"), organism = "hsa",
        pAdjustMethod = "none"
    )
nrow(gene_enrich$Reactome)
save(gene_enrich, file = str_glue("{od}/gene_Reactome.RData"))
