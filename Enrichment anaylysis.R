#Enrichment analysis----
suppressMessages(library(genefilter))
suppressMessages(library(SummarizedExperiment))
suppressMessages(library(TCGAbiolinks))
suppressMessages(library(limma))
suppressMessages(library(edgeR))
suppressMessages(library(DESeq2))
suppressMessages(library(cowplot))
suppressMessages(library(patchwork))
suppressMessages(library(ggplotify))
suppressMessages(library(stringr))
suppressMessages(library(tidyr))
suppressMessages(library(dplyr))
suppressMessages(library(AnnoProbe))
suppressMessages(library(tinyarray))
suppressMessages(library(GEOquery)) 
suppressMessages(library(ggplot2)) 
suppressMessages(library(ggstatsplot)) 
suppressMessages(library(reshape2))
suppressMessages(library(FactoMineR))
suppressMessages(library(factoextra))
suppressMessages(library(pheatmap))
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(clusterProfiler))
suppressMessages(library(enrichplot))
suppressMessages(library(UpSetR))
suppressMessages(library(WGCNA))
suppressMessages(library(org.Mm.eg.db))
suppressMessages(library(GSEABase))
suppressMessages(library(DOSE))
suppressMessages(library(ggstatsplot))
suppressMessages(library(ggsci))
suppressMessages(library(linkET))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(paletteer))
suppressMessages(library(Rtsne))

expr <- as.data.frame(cancer_vst)
HOPX_expr<-expr["SNRPE",]
HOPX_expr[,1:4]

cormatrixes<-function(x,y){
  tem<-linkET::correlate(t(x),t(y),engine="WGCNA")
  tem1<-as.data.frame(tem[[1]])
  tem1<-cbind(rownames(tem1),tem1)
  tem1_long<-reshape2::melt(tem1,value.name="correlation")
  tem2<-as.data.frame(tem[[2]])
  tem2<-cbind(rownames(tem2),tem2)
  tem2_long<-reshape2::melt(tem2,value.name="pvalue")
  result<-cbind(tem1_long,tem2_long$pvalue)
  names(result)<-c("v1","v2","correlation","pvalue")
  return(result)
}

identical(colnames(expr),colnames(HOPX_expr))
cor_res<-cormatrixes(HOPX_expr,expr)
cor_res<-na.omit(cor_res)

rownames(cor_res) <- cor_res$v2
colnames(cor_res) <- c("SNRPE","symbol","correlation","pvalue")

hopx_related_mrna<-cor_res%>%
  filter(correlation > 0.3,pvalue<0.05)%>%
  distinct(symbol)%>%
  pull(symbol)
length(hopx_related_mrna)
DEG <- cor_res
logFC_cutoff <- 0.3
k1 = (DEG$pvalue < 0.05)&(DEG$correlation <= -logFC_cutoff)
k2 = (DEG$pvalue < 0.05)&(DEG$correlation >= logFC_cutoff)
DEG$change = ifelse(k1,"DOWN",ifelse(k2,"UP","NOT"))
table(DEG$change)
df <- bitr(unique(DEG$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)#org.Hs.eg.db
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
gene_up= DEG[DEG$change=="UP",'ENTREZID']
gene_down=DEG[DEG$change == 'DOWN','ENTREZID'] 
gene_diff=c(gene_up,gene_down)
gene_all=as.character(DEG[ ,'ENTREZID'] )
geneList=DEG$correlation
names(geneList)=DEG$ENTREZID
geneList=sort(geneList,decreasing = T)
###GO----
ego_up <- enrichGO(gene       = gene_up,
                   universe      = names(geneList),
                   OrgDb         = org.Hs.eg.db,#org.Hs.eg.db
                   ont           = "ALL",#"BP", "MF", and "CC"
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   readable      = TRUE)
ego_up <- as.data.frame(ego_up)
go1 <- ego_up 
go1$p.adjust <- -log10(go1$p.adjust)
go1$GeneRatio <- ifelse(go1$ONTOLOGY=="BP",go1$Count/568*100,
                        ifelse(go1$ONTOLOGY=="CC", go1$Count/597*100, 
                               go1$Count/591*100))

go1<-go1[order(-go1$GeneRatio)[1:30],]

go1<-go1[order(-go1$GeneRatio),]
go1<-go1%>%
  group_by(ONTOLOGY)%>%
  slice(1:10)

p3 <- ggplot(go1,
             aes(Description,GeneRatio,fill=p.adjust))+  
  geom_bar(stat = "identity")+  
  coord_flip()+  
  scale_fill_gradient(low="blue",high="red")+  
  labs(x="",fill="-log10(adj.P)")+  
  ggtitle("GO enrichment")+  
  theme_bw()+
  theme(axis.title=element_text(size=18),
        axis.text=element_text(size=15),        
        legend.title = element_text(size = 18),  
        legend.text = element_text(size = 14), 
        plot.title = element_text(size = 20,face = "bold",hjust = 0.5),
        strip.text = element_text(size=18))
p3+facet_grid(ONTOLOGY~., scale = 'free_y', space = 'free_y',)

###KEGG----
kk_up <- enrichKEGG(gene         = gene_up,
                    organism     = 'hsa',
                    pvalueCutoff = 0.99)#0.05
kk_up <- as.data.frame(kk_up)


go1<-kk_up
go1$p.adjust <- -log10(go1$p.adjust)
go1$GeneRatio <- go1$Count/250*100
go1<-go1[order(-(go1$GeneRatio)),]
go1<-go1[order(-go1$GeneRatio)[1:20],]

p3 <- ggplot(go1,
             aes(Description,Count,fill=p.adjust))+  
  geom_bar(stat = "identity")+  
  coord_flip()+  
  scale_fill_gradient(low="blue",high="red")+  
  labs(x="",fill="-log10(adj.P)")+  
  ggtitle("KEGG enrichment")+  
  theme_bw()+
  theme(axis.title=element_text(size=18),
        axis.text=element_text(size=15),        
        legend.title = element_text(size = 18),  
        legend.text = element_text(size = 14), 
        plot.title = element_text(size = 20,face = "bold",hjust = 0.5))
p3
###HALLMARK-GSEA----

geneset<-read.gmt("h.all.v2025.1.Hs.entrez.gmt")
geneset$term=str_remove(geneset$term,"HALLMARK_")
geneList=DEG$log2FoldChange
geneList=DEG$correlation
names(geneList)=DEG$ENTREZID
geneList=sort(geneList,decreasing = T)
egmt<-GSEA(geneList,TERM2GENE=geneset,verbose=F)
egmt2<-setReadable(egmt,OrgDb=org.Hs.eg.db,keyType="ENTREZID")
kk_gse=egmt2 <- -
  kk_gse1 <- as.data.frame(kk_gse)
down<-kk_gse[kk_gse@result$p.adjust<0.05 & kk_gse@result$NES< 0,];down$group=-1
up<-kk_gse[kk_gse@result$p.adjust<0.05 & kk_gse@result$NES>0,];up$group=1
up <- down
pro='gsea'
lapply(1:nrow(up),function(i){
  plot <- gseaplot2(egmt2,up$ID[i],
                    title=up$Description[i],pvalue_table=T)
  
  ggsave(paste0(pro,'_up_',
                gsub('/','-',up$Description[i]),
                '.pdf'),plot = plot,width=8,height=6) 
  
  
})

group_list <- ifelse(exp$SNRPE > median(exp$SNRPE), "High","Low")

lapply(1:nrow(up),function(i){
  cg=strsplit(up$core_enrichment[i],'/')[[1]]
  dat <- exp 
  col_fun = colorRamp2(c(-2, 0, 2), c("#2fa1dd", "white", "#f87669"))
  top_annotation = HeatmapAnnotation(
    cluster = anno_block(gp = gpar(fill = c("#2fa1dd", "#f87669")),
                         labels = c("Low","High"),
                         labels_gp = gpar(col = "white", 
                                          fontsize = 20)))
  plot <- Heatmap(t(scale(t(dat[cg,]))),name = " ",
                  col = col_fun,
                  cluster_columns = F,
                  top_annotation = top_annotation,
                  column_split = group_list,
                  show_heatmap_legend = T,
                  border = F,
                  show_column_names = F,
                  show_row_names = T,
                  column_title = up$Description[i],
                  row_names_gp = gpar(fontsize = 16),
                  column_title_gp = gpar(fontsize = 24)
  )
  plot <- as.ggplot(plot)
  ggsave(paste0(pro,'_up_pheatmap_',
                gsub('/','-',up$Description[i]),
                '.pdf'), plot,width=16,height=16)
})
