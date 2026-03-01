#scRNA-seq----
suppressMessages(library(SingleR))
suppressMessages(library(ggsci))
suppressMessages(library(dplyr))
suppressMessages(library(future))
suppressMessages(library(Seurat))
suppressMessages(library(clustree))
suppressMessages(library(cowplot))
suppressMessages(library(data.table))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))
suppressMessages(library(stringr))
suppressMessages(library(qs))
suppressMessages(library(Matrix))
suppressMessages(library(GEOquery))
suppressMessages(library(magrittr))
suppressMessages(library(limma))
suppressMessages(library(harmony))
suppressMessages(library(tidyverse))
suppressMessages(library(reshape2))
suppressMessages(library(S4Vectors))
suppressMessages(library(tibble))
suppressMessages(library(SingleCellExperiment))
suppressMessages(library(DESeq2))
suppressMessages(library(ggrepel))
suppressMessages(library(COSG))
suppressMessages(library(SCP))
suppressMessages(library(Nebulosa))
suppressMessages(library(fs))
suppressMessages(library(celldex))
suppressMessages(library(gplots))
suppressMessages(library(ggthemes))
suppressMessages(library(tinyarray))
suppressMessages(library(gridExtra))
suppressMessages(library(VennDetail))
suppressMessages(library(VennDiagram))
suppressMessages(library(scatterplot3d))
suppressMessages(library(singleseqgset))
suppressMessages(library(devtools))
suppressMessages(library(grid))
suppressMessages(library(ggnewscale))
suppressMessages(library(ggstatsplot))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(FactoMineR))
suppressMessages(library(factoextra))
suppressMessages(library(pheatmap))
suppressMessages(library(genefilter))
suppressMessages(library(SummarizedExperiment))
suppressMessages(library(TCGAbiolinks))
suppressMessages(library(edgeR))
suppressMessages(library(ggplotify))
suppressMessages(library(tidyr))
suppressMessages(library(AnnoProbe))
suppressMessages(library(GEOquery)) 
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(clusterProfiler))
suppressMessages(library(enrichplot))
suppressMessages(library(UpSetR))
suppressMessages(library(WGCNA))
suppressMessages(library(ggpubr))
suppressMessages(library(RColorBrewer))
suppressMessages(library(GSVA))
suppressMessages(library(presto))
suppressMessages(library(DoubletFinder))
suppressMessages(library(decontX))
suppressMessages(library(CellChat))
suppressMessages(library(infercnv))
suppressMessages(library(infercnvNGCHM))
suppressMessages(library(rjags))
dir='EC'
samples=list.files( dir )
samples 
sceList = lapply(samples,function(pro){ 
  print(pro)  
  tmp = Read10X(file.path(dir,pro )) 
  if(length(tmp)==2){
    ct = tmp[[1]] 
  }else{ct = tmp}
  sce =CreateSeuratObject(counts =  ct ,
                          project =  pro  ,
                          min.cells = 3,
                          min.features = 500 )
  return(sce)
}) 

do.call(rbind,lapply(sceList, dim))
sce.all=merge(x=sceList[[1]],
              y=sceList[ -1 ],
              add.cell.ids = samples  )
names(sce.all@assays$RNA@layers)
dim(sce.all[["RNA"]]$counts)
LayerData(sce.all, assay = "RNA", layer = "counts")
sce.all
sce.all <- JoinLayers(sce.all)
sce.all
dim(sce.all[["RNA"]]$counts)
as.data.frame(sce.all@assays$RNA$counts[1:10, 1:2])
head(sce.all@meta.data, 10)
table(sce.all$orig.ident) 
length(sce.all$orig.ident)
phe = sce.all@meta.data
table(phe$orig.ident)
phe$patient = phe$orig.ident
table(phe$patient)
phe$sample = phe$patient
table(phe$sample)
phe$sample <- ifelse(str_detect(phe$sample,"NORM"),"Normal","Cancer")
phe$sample = gsub("Cancer1|Cancer2|Cancer3|Cancer4|Cancer5|Cancer6|Cancer7", "Cancer", phe$sample) 
phe$sample = gsub("Norm1|Norm2|Norm3|Norm4|Norm5", "Normal", phe$sample) 
phe$group <- phe$sample
table(phe$group)
sce.all@meta.data = phe
save(sce.all,file = "OV-ORIGINAL.rdata")

load("OV-ORIGINAL.rdata")
sp='human'
dir.create("./1-QC")
setwd("./1-QC")
source('../scRNA_scripts/qc.R')
#qc
basic_qc <- function(input_sce){
  mito_genes=rownames(input_sce)[grep("^MT-", rownames(input_sce),ignore.case = T)] 
  print(mito_genes) 
  input_sce=PercentageFeatureSet(input_sce, features = mito_genes, col.name = "percent_mito")
  fivenum(input_sce@meta.data$percent_mito)
  
  ribo_genes=rownames(input_sce)[grep("^Rp[sl]", rownames(input_sce),ignore.case = T)]
  print(ribo_genes)
  input_sce=PercentageFeatureSet(input_sce,  features = ribo_genes, col.name = "percent_ribo")
  fivenum(input_sce@meta.data$percent_ribo)
  
  Hb_genes=rownames(input_sce)[grep("^Hb[^(p)]", rownames(input_sce),ignore.case = T)]
  print(Hb_genes)
  input_sce=PercentageFeatureSet(input_sce,  features = Hb_genes,col.name = "percent_hb")
  fivenum(input_sce@meta.data$percent_hb)
  
  feats <- c("nFeature_RNA", "nCount_RNA", "percent_mito",
             "percent_ribo", "percent_hb")
  feats <- c("nFeature_RNA", "nCount_RNA")
  p1=VlnPlot(input_sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
    NoLegend()
  p1 
  w=length(unique(input_sce$orig.ident))/3+5;w
  ggsave(filename="Vlnplot1.pdf",plot=p1,width = w,height = 5)
  
  feats <- c("percent_mito", "percent_ribo", "percent_hb")
  p2=VlnPlot(input_sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3, same.y.lims=T) + 
    scale_y_continuous(breaks=seq(0, 100, 5)) +
    NoLegend()
  p2	
  w=length(unique(input_sce$orig.ident))/2+5;w
  ggsave(filename="Vlnplot2.pdf",plot=p2,width = w,height = 5)
  
  p3=FeatureScatter(input_sce, 
                    "nCount_RNA", 
                    "nFeature_RNA", 
                    group.by = "orig.ident", 
                    pt.size = 0.5)
  ggsave(filename="Scatterplot.pdf",plot=p3,width = 10,height = 10)
  
  if(F){
    selected_c <- WhichCells(input_sce, expression = nFeature_RNA > 500)
    selected_f <- rownames(input_sce)[Matrix::rowSums(input_sce@assays$RNA$counts > 0 ) > 3]
    input_sce.filt <- subset(input_sce, features = selected_f, cells = selected_c)
    dim(input_sce) 
    dim(input_sce.filt) 
  }
  
  input_sce.filt =  input_sce
  
  C=subset(input_sce.filt,downsample=100)@assays$RNA$counts
  dim(C)
  C=Matrix::t(Matrix::t(C)/Matrix::colSums(C)) * 100
  
  most_expressed <- order(apply(C, 1, median), decreasing = T)[50:1]
  
  pdf("TOP50_most_expressed_gene.pdf",width=8)
  boxplot(as.matrix(Matrix::t(C[most_expressed, ])),
          cex = 0.1, las = 1, 
          xlab = "% total count per cell", 
          col = (scales::hue_pal())(50)[50:1], 
          horizontal = TRUE)
  dev.off()
  rm(C)
  
  selected_mito <- WhichCells(input_sce.filt, expression = percent_mito < 25)
  selected_ribo <- WhichCells(input_sce.filt, expression = percent_ribo > 3)
  selected_hb <- WhichCells(input_sce.filt, expression = percent_hb < 1 )
  length(selected_hb)
  length(selected_ribo)
  length(selected_mito)
  
  input_sce.filt <- subset(input_sce.filt, cells = selected_mito)
  #input_sce.filt <- subset(input_sce.filt, cells = selected_ribo)
  input_sce.filt <- subset(input_sce.filt, cells = selected_hb)
  dim(input_sce.filt)
  
  table(input_sce.filt$orig.ident) 
  
  feats <- c("nFeature_RNA", "nCount_RNA")
  p1_filtered=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
    NoLegend()
  w=length(unique(input_sce.filt$orig.ident))/3+5;w 
  ggsave(filename="Vlnplot1_filtered.pdf",plot=p1_filtered,width = w,height = 5)
  
  feats <- c("percent_mito", "percent_ribo", "percent_hb")
  p2_filtered=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3) + 
    NoLegend()
  w=length(unique(input_sce.filt$orig.ident))/2+5;w 
  ggsave(filename="Vlnplot2_filtered.pdf",plot=p2_filtered,width = w,height = 5) 
  return(input_sce.filt) 
  
}


#
sce.all.filt = basic_qc(sce.all)
print(dim(sce.all))
print(dim(sce.all.filt))
save(sce.all.filt,file = "QC.rdata")
setwd('../')

rm(list = ls())
set.seed(2028)
load("1-QC/QC.rdata") 
table(sce.all.filt$orig.ident)

if(T){
  dir.create("2-harmony")
  getwd()
  setwd("2-harmony")
  source('../scRNA_scripts/harmony.R')
  sce.all.int = run_harmony(sce.all.filt)
  setwd('../')
}
#harmony
run_harmony <- function(input_sce){
  
  print(dim(input_sce))
  input_sce <- NormalizeData(input_sce, 
                             normalization.method = "LogNormalize",
                             scale.factor = 1e4) 
  input_sce <- FindVariableFeatures(input_sce)
  input_sce <- ScaleData(input_sce)
  input_sce <- RunPCA(input_sce, features = VariableFeatures(object = input_sce))
  seuratObj <- RunHarmony(input_sce, "orig.ident")
  names(seuratObj@reductions)
  seuratObj <- RunUMAP(seuratObj,  dims = 1:15, 
                       reduction = "harmony")
  
  input_sce=seuratObj
  input_sce <- FindNeighbors(input_sce, reduction = "harmony",
                             dims = 1:15) 
  input_sce.all=input_sce
  
  for (res in c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5,0.8,1)) {
    input_sce.all=FindClusters(input_sce.all, #graph.name = "CCA_snn", 
                               resolution = res, algorithm = 1)
  }
  colnames(input_sce.all@meta.data)
  apply(input_sce.all@meta.data[,grep("RNA_snn",colnames(input_sce.all@meta.data))],2,table)
  
  p1_dim=plot_grid(ncol = 3, 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.01", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.01"), 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.05", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.05"), 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.1", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.1"))
  
  ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_low.pdf",width = 21,height = 9)
  
  p1_dim=plot_grid(ncol = 3, 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.2", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.2"), 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.3", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.3"), 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.5", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.5"))
  
  ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_middle.pdf",width = 21,height = 9)
  
  p1_dim=plot_grid(ncol = 2, 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.0.8", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_0.8"), 
                   CellDimPlot(input_sce.all, 
                               group.by = "RNA_snn_res.1", 
                               reduction = "UMAP", 
                               label = T,
                               label.size = 4, 
                               label_repel = T, 
                               label_insitu = T,
                               label_point_size = 1, 
                               label_point_color =NA ,
                               label_segment_color = NA,
                               theme_use = ggplot2::theme_classic, 
                               theme_args = list(base_size = 13))+ 
                     ggtitle("louvain_1"))
  ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",width = 12,height = 6)
  
  p2_tree=clustree(input_sce.all@meta.data, 
                   prefix = "RNA_snn_res.")+
    theme_ggstatsplot()+
    theme(plot.title = element_text(size=20,hjust = 0.5),
          axis.title.x=element_text(size=20),
          axis.title.y=element_text(size=20),
          axis.text = element_text(color="black",size=16),
          legend.title = element_text(size=20),
          legend.text = element_text(size=18))
  
  ggsave(plot=p2_tree, filename="Tree_diff_resolution.pdf",width = 15,height = 9)
  table(input_sce.all@active.ident) 
  saveRDS(input_sce.all, "sce.all_int.rds")
  return(input_sce.all)
  
}

#
getwd()
dir.create('check-by-0.5')
setwd('check-by-0.5')
sel.clust = "RNA_snn_res.0.5"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 
scRNA <- sce.all.int 
sce.all.int = readRDS('2-harmony/sce.all_int.rds')

pdf('RNA_snn_res.0.5_umap.pdf',width = 9,height = 6)
umap <- CellDimPlot(scRNA, 
                    group.by = sel.clust, 
                    reduction = "UMAP", 
                    label = F,
                    label.size = 4, 
                    label_repel = T, 
                    label_insitu = T,
                    label_point_size = 1, 
                    label_point_color =NA ,
                    label_segment_color = NA,
                    theme_use = ggplot2::theme_classic, 
                    theme_args = list(base_size = 16))
umap
dev.off()
pdf('RNA_snn_res.0.5_sample_umap.pdf',width = 9,height = 6)
sample_umap <- CellDimPlot(scRNA, 
                           group.by = "group", 
                           reduction = "UMAP", 
                           label = F,
                           label.size = 4, 
                           label_repel = T, 
                           label_insitu = T,
                           label_point_size = 1, 
                           label_point_color =NA ,
                           label_segment_color = NA,
                           theme_use = ggplot2::theme_classic, 
                           theme_args = list(base_size = 16))
sample_umap
dev.off()
pdf('RNA_snn_res.0.5_umap_sample_umap.pdf',width = 12,height = 4)
umap+sample_umap
dev.off()

cell_markers <- list()
cell_markers$B_plasma <- c("CD79A","JCHAIN")
cell_markers$T_cell <- c("CD3D","CD3E",'CD8A')
cell_markers$Epithelial_cell <- c("KRT18","EPCAM","CD24","KRT19")
cell_markers$Endothelial_cell <- c("PECAM1","CLDN5")
cell_markers$Cycle_cell <- c("MKI67","TOP2A")
cell_markers$Fibroblast <- c("DCN","OGN")
cell_markers$Monocyte <- c("CD14","C1QA")
cell_markers$SMC <- c("ACTA2","MYH11","TAGLN")

print(cell_markers)
p <- DotPlot(scRNA, 
             features = cell_markers, 
             assay='RNA',
             group.by = sel.clust,
             cols = "RdYlBu") + 
  ggtitle(paste0(sel.clust)) + 
  xlab("") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
p[["theme"]][["strip.text"]]$angle <- 90
p[["theme"]][["strip.text"]]$hjust <- 0
pdf(paste0(sel.clust,"_","Markers_dotplot8.pdf"), width=18, height = 6,bg="white")
p+umap
dev.off()


celltype=data.frame(ClusterID=0:10,
                    celltype= 0:10)



celltype[celltype$ClusterID %in% c(7,9),2]='B_plasma'
celltype[celltype$ClusterID %in% c( 0),2]='T_cell'
celltype[celltype$ClusterID %in% c(2,10),2]='Epithelial_cell'
celltype[celltype$ClusterID %in% c( 4 ),2]='Endothelial_cell'
celltype[celltype$ClusterID %in% c( 6 ),2]='Cycle_cell'
celltype[celltype$ClusterID %in% c( 1,5),2]='Fibroblast'
celltype[celltype$ClusterID %in% c( 3 ),2]='Monocyte'
celltype[celltype$ClusterID %in% c( 8),2]='SMC'

table(scRNA@meta.data$RNA_snn_res.0.5)
table(celltype$celltype)

scRNA@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  scRNA@meta.data[which(scRNA@meta.data$RNA_snn_res.0.5 == celltype$ClusterID[i]),
                  'celltype'] <- celltype$celltype[i]}
table(scRNA@meta.data$celltype)


th=theme(axis.text.x = element_text(angle = 45, 
                                    vjust = 0.5, hjust=0.5)) 
pdf('umap_by_celltype-END.pdf',width = 9,height = 6)

celltype_umap <- CellDimPlot(scRNA, 
                             group.by = "celltype", 
                             reduction = "UMAP", 
                             label = F,#label = T
                             label.size = 4, 
                             label_repel = T, 
                             label_insitu = T,
                             label_point_size = 1, 
                             label_point_color =NA ,
                             label_segment_color = NA,
                             theme_use = ggplot2::theme_classic, 
                             theme_args = list(base_size = 16))

celltype_umap
dev.off()
saveRDS(scRNA, "sce_celltype.rds")

setwd('../')
phe=sce.all.int@meta.data
save(phe,file = 'phe.Rdata')

sce.all$sample <- sce.all$group
tb=table(sce.all$sample, sce.all$celltype)
head(tb)
balloonplot(tb)
#
bar_data <- as.data.frame(tb)

bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
col =c("#3176B7","#F78000","#3FA116","#CE2820","#9265C1",
       "#885649","#DD76C5","#BBBE00")#,"#41BED1"
col <- my36colors
colnames(bar_per)

p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=col)+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5))
p1

p2 = ggplot(bar_per, aes(x = Freq, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Total cell number')+
  scale_fill_manual(values=col)+
  theme_classic()+
  theme(plot.title = element_text(size=12,hjust=0.5))

pdf(filename="prop1.pdf",width = 6,height = 6)
p1
dev.off()
pdf(filename="prop2.pdf",width = 6,height = 6)
p2
dev.off()
pdf(filename="prop3.pdf",width = 12,height = 6)
p1+p2
dev.off()
setwd('../')
#
sce.all=readRDS( "../3-Celltype/sce_celltype.rds")
pdf('Nebulosa_marker.pdf',width = 15,height = 9)
p2 <- plot_density(sce.all, 
                   coo,
                   size = 0.3,
                   ncol = 3)
p2
dev.off()
#cellchat-----
rm(list=ls())
suppressMessages(library(SingleR))
suppressMessages(library(ggsci))
suppressMessages(library(dplyr))
suppressMessages(library(future))
suppressMessages(library(Seurat))
suppressMessages(library(clustree))
suppressMessages(library(cowplot))
suppressMessages(library(data.table))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))
suppressMessages(library(stringr))
suppressMessages(library(qs))
suppressMessages(library(Matrix))
suppressMessages(library(GEOquery))
suppressMessages(library(magrittr))
suppressMessages(library(limma))
suppressMessages(library(harmony))
suppressMessages(library(tidyverse))
suppressMessages(library(reshape2))
suppressMessages(library(S4Vectors))
suppressMessages(library(tibble))
suppressMessages(library(SingleCellExperiment))
suppressMessages(library(DESeq2))
suppressMessages(library(ggrepel))
suppressMessages(library(COSG))
suppressMessages(library(SCP))
suppressMessages(library(Nebulosa))
suppressMessages(library(fs))
suppressMessages(library(celldex))
suppressMessages(library(gplots))
suppressMessages(library(ggthemes))
suppressMessages(library(tinyarray))
suppressMessages(library(gridExtra))
suppressMessages(library(VennDetail))
suppressMessages(library(VennDiagram))
suppressMessages(library(scatterplot3d))
suppressMessages(library(singleseqgset))
suppressMessages(library(devtools))
suppressMessages(library(grid))
suppressMessages(library(ggnewscale))
suppressMessages(library(ggstatsplot))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(FactoMineR))
suppressMessages(library(factoextra))
suppressMessages(library(pheatmap))
suppressMessages(library(genefilter))
suppressMessages(library(SummarizedExperiment))
suppressMessages(library(TCGAbiolinks))
suppressMessages(library(edgeR))
suppressMessages(library(ggplotify))
suppressMessages(library(tidyr))
suppressMessages(library(AnnoProbe))
suppressMessages(library(GEOquery)) 
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(clusterProfiler))
suppressMessages(library(enrichplot))
suppressMessages(library(UpSetR))
suppressMessages(library(WGCNA))
suppressMessages(library(ggpubr))
suppressMessages(library(RColorBrewer))
suppressMessages(library(GSVA))
suppressMessages(library(presto))
suppressMessages(library(DoubletFinder))
suppressMessages(library(decontX))
suppressMessages(library(CellChat))
suppressMessages(library(infercnv))
suppressMessages(library(infercnvNGCHM))
suppressMessages(library(rjags))
suppressMessages(library(rstatix))
scRNA1 <- subset(scRNA,scRNA$celltype=="Epithelial_cells")
table(scRNA1$orig.ident)
scRNA1_GSM4143668_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM4143668_CANC")
df_SNRPE_1 <- FetchData(object =scRNA1_GSM4143668_CANC, vars = c( "SNRPE"))

scRNA1_GSM4143670_CANC<- subset(scRNA1,scRNA1$orig.ident=="GSM4143670_CANC")
df_SNRPE_2 <- FetchData(object =scRNA1_GSM4143670_CANC, vars = c( "SNRPE"))

scRNA1_GSM4143672_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM4143672_CANC")
df_SNRPE_3 <- FetchData(object =scRNA1_GSM4143672_CANC, vars = c( "SNRPE"))

scRNA1_GSM5276933_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM5276933_CANC")
df_SNRPE_4 <- FetchData(object =scRNA1_GSM5276933_CANC, vars = c( "SNRPE"))

scRNA1_GSM5276934_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM5276934_CANC")
df_SNRPE_5 <- FetchData(object =scRNA1_GSM5276934_CANC, vars = c( "SNRPE"))

scRNA1_GSM5276935_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM5276935_CANC")
df_SNRPE_6 <- FetchData(object =scRNA1_GSM5276935_CANC, vars = c( "SNRPE"))

scRNA1_GSM5276936_CANC <- subset(scRNA1,scRNA1$orig.ident=="GSM5276936_CANC")
df_SNRPE_7 <- FetchData(object =scRNA1_GSM5276936_CANC, vars = c( "SNRPE"))

scRNA1_GSM5276937_CANC<- subset(scRNA1,scRNA1$orig.ident=="GSM5276937_CANC")
df_SNRPE_8 <- FetchData(object =scRNA1_GSM5276937_CANC, vars = c( "SNRPE"))

data_mean_SNRPE <- data.frame(mean(df_SNRPE_1$SNRPE),
                              mean(df_SNRPE_2$SNRPE),
                              mean(df_SNRPE_3$SNRPE),
                              mean(df_SNRPE_4$SNRPE),
                              mean(df_SNRPE_5$SNRPE),
                              mean(df_SNRPE_6$SNRPE),
                              mean(df_SNRPE_7$SNRPE),
                              mean(df_SNRPE_8$SNRPE))
data_mean_SNRPE <- t(data_mean_SNRPE)
data_mean_SNRPE <- as.data.frame(data_mean_SNRPE)
data_mean_SNRPE$group <- ifelse(data_mean_SNRPE$V1 > median(data_mean_SNRPE$V1), "high","low")
View(data_mean_SNRPE)
#1:GSM4143668_CANC 
#2:GSM4143670_CANC
#3:GSM4143672_CANC 
#4:GSM5276933_CANC 
#5:GSM5276934_CANC
#6:GSM5276935_CANC 
#7:GSM5276936_CANC 
#8:GSM5276937_CANC
scRNA$SNRPE <- ifelse(scRNA$orig.ident %in% c("GSM4143672_CANC",
                                              'GSM5276933_CANC',
                                              'GSM5276935_CANC',
                                              'GSM5276936_CANC'), "high","low")
sce$SNRPE <- ifelse(sce$orig.ident %in% c("GSM4143672_CANC",
                                          'GSM5276933_CANC',
                                          'GSM5276935_CANC',
                                          'GSM5276936_CANC'), "high","low")
table(scRNA$SNRPE)
table(sce$SNRPE)
save(scRNA,file = "SNRPE-analysis.rdata")
save(sce,file = "SNRPE-analysis-1.rdata")
library(TheBestColors)
color <- pal_igv(palette = c('default'))(18)
color <- pal_ucscgb(palette = c('default'))(26)
source('scRNA_scripts/mycolors.R')
color <- my36colors
color <- Best100(21)
color <- c("#7CB29F","#EB9759","#B088BA","#D1332F",
           "#FEF18A","#F2D6C2","#93A6AD","#C49C94")
color <- c("#C6DB77", "#B1CCE4", "#B088BA", "#F5CEA2","#D1332F",
           "#93A6AD", "#FEF18A", "#F2CCE3", "#7CB29F","#EB9759" )
color <- c("#1F77B4","#FF7F0E" ,"#2CA02C", "#9467BD", "#8C564B" ,"#E377C2","#BCBD22" ,
           "#D62728","#AEC7E8","#FFBB78","#98DF8A" ,"#FF9896" ,"#C5B0D5","#C49C94" ,
           "#F7B6D2" ,"#DBDB8D" )
CellStatPlot(scRNA,
             stat.by ="celltype",
             group.by ="SNRPE",
             label = TRUE,
             plot_type ="trend",
             palcolor = color
) 

scRNA_high <- scRNA[,scRNA$SNRPE%in% c("high")]
scRNA_low <-scRNA[,scRNA$SNRPE%in% c("low")]

sce.all<-scRNA_high 
sce.all$sample <- sce.all$SNRPE
tb=table(sce.all$sample, sce.all$celltype)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
#write.csv(bar_per,file = "celltype_by_group_percent.csv")
colnames(bar_per)
table(bar_per$Var2)
bar_per$Var2 <- factor(bar_per$Var2,
                       levels = c('Epithelial_cells','B_cells','CD4_Tcm','Th1','Treg',
                                  'CD8_Tcm','CD8_Tem','CD8_Tex',
                                  'Angio_TAMs','Inflam_TAMs','LA_TAMs','RTM_TAMs',
                                  'Prolif_TAMs','NK','Endothelial_cells','Fibroblasts','Cycle_cell'))
pdf(file="SNRPE-high.pdf",width = 3,height = 4.5)
ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme_few()+
  theme(
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"), 
    legend.position = "right",
    legend.title = element_text(size=16), 
    legend.text = element_text(size=16),
    axis.title.x=element_text(size=20),
    axis.title.y=element_text(size=20),
    axis.text.y = element_text(color = "black",size=16), 
    axis.text.x = element_text(color = "black",size=16),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA),
    plot.title = element_text(size = 12, hjust = 0.5)
  ) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=color)+
  geom_label(aes(x = percent, y = Var1,label = scales::percent(percent),fill = Var2),color = "white",size = 1,label.size = 0,show.legend = F,position = position_fill(vjust = 0.5))
dev.off()

sce.all<-scRNA_low 
sce.all$sample <- sce.all$SNRPE
tb=table(sce.all$sample, sce.all$celltype)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
#write.csv(bar_per,file = "celltype_by_group_percent.csv")
colnames(bar_per)
bar_per$Var2 <- factor(bar_per$Var2,
                       levels = c('Epithelial_cells','B_cells','CD4_Tcm','Th1','Treg',
                                  'CD8_Tcm','CD8_Tem','CD8_Tex',
                                  'Angio_TAMs','Inflam_TAMs','LA_TAMs','RTM_TAMs',
                                  'Prolif_TAMs','NK','Endothelial_cells','Fibroblasts','Cycle_cell'))
pdf(file="SNRPE-low.pdf",width = 3,height = 4.5)
ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=color)+
  geom_label(aes(x = percent, y = Var1,label = scales::percent(percent),fill = Var2),color = "white",size = 1,label.size = 0,show.legend = F,position = position_fill(vjust = 0.5))+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5))
dev.off()


rm(list = ls())

scRNA_high <- scRNA[,scRNA$SNRPE%in% c("high")]
scRNA_low <-scRNA[,scRNA$SNRPE%in% c("low")]
# check
DimPlot(scRNA_high)|DimPlot(scRNA_low)


data.input <- GetAssayData(scRNA_high, slot = 'data') # normalized data matrix
meta <- scRNA_high@meta.data[,c("orig.ident","celltype")]
colnames(meta) <-  c("group","labels")
table(meta$labels)
#meta$labels <- gsub(" cells", "", meta$labels)
#meta$labels <- sub("\\(.*\\)", "", meta$labels)
#table(meta$labels)

identical(rownames(meta),colnames(data.input))

celltype_order <- c("Epithelial_cells",'CD8_Tcm','CD8_Tem','CD8_Tex',
                    'CD4_Tcm','Treg','Th1','B_cells','Angio_TAMs',
                    'LA_TAMs','Inflam_TAMs','IFN_TAMs','RTM_TAMs','NK',
                    'Cycle_cell','SMC','Endothelial_cells',"Fibroblasts")

celltype_order <-  c('Epithelial_cells','B_cells','CD4_Tcm','Th1','Treg',
                     'CD8_Tcm','CD8_Tem','CD8_Tex','Angio_TAMs','Inflam_TAMs',
                     'LA_TAMs','RTM_TAMs','Prolif_TAMs','NK','Endothelial_cells',
                     'Fibroblasts','Cycle_cell')

celltype_order <- c("Epithelial_cells",'CD8_Tcm','CD8_Tem','CD8_Temra_Teff','CD8_Tex',
                    'CD4_Naive_T','Treg','Th1','B_cells','Macrophage','NK',
                    'Cycle_cell','Fibroblasts_SMC','Endothelial_cells')

meta$labels <- factor(meta$labels ,levels = celltype_order)
table(meta$labels)

ordered_indices <- order(meta$labels)
meta <- meta[ordered_indices, ]
data.input <- data.input[, ordered_indices]
identical(rownames(meta),colnames(data.input))


cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
CellChatDB <- CellChatDB.human  

CellChatDB.use <- subsetDB(CellChatDB)  # default:non_protein = FALSE
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 1) # do parallel
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, adj = PPI.human)
cellchat <- computeCommunProb(cellchat, type = "triMean",raw.use = FALSE) 
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
df.net_high <- subsetCommunication(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat_high <- netAnalysis_computeCentrality(
  cellchat, 
  slot.name = "netP") 
#
data.input <- GetAssayData(scRNA_low, slot = 'data') # normalized data matrix
meta <- scRNA_low@meta.data[,c("orig.ident","celltype")]
colnames(meta) <-  c("group","labels")
table(meta$labels)


identical(rownames(meta),colnames(data.input))

celltype_order <- c("Epithelial_cells",'CD8_Tcm','CD8_Tem','CD8_Tex',
                    'CD4_Tcm','Treg','Th1','B_cells','Angio_TAMs',
                    'LA_TAMs','Inflam_TAMs','IFN_TAMs','RTM_TAMs','NK',
                    'Cycle_cell','SMC','Endothelial_cells',"Fibroblasts")

celltype_order <-  c('Epithelial_cells','B_cells','CD4_Tcm','Th1','Treg',
                     'CD8_Tcm','CD8_Tem','CD8_Tex','Angio_TAMs','Inflam_TAMs',
                     'LA_TAMs','RTM_TAMs','Prolif_TAMs','NK','Endothelial_cells',
                     'Fibroblasts','Cycle_cell')
celltype_order <- c("Epithelial_cells",'CD8_Tcm','CD8_Tem','CD8_Tex',
                    'Treg','Th1','B_cells','TAM','NK_cells',
                    'Cycle_cell','SMC','Endothelial_cells',"Fibroblasts")
meta$labels <- factor(meta$labels ,levels = celltype_order)
table(meta$labels)

ordered_indices <- order(meta$labels)

meta <- meta[ordered_indices, ]
data.input <- data.input[, ordered_indices]
identical(rownames(meta),colnames(data.input))


cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
# human
cellchatDB <- CellChatDB.human  

CellChatDB.use <- subsetDB(CellChatDB)

cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole databa
future::plan("multisession", workers = 1) # do parallel
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, adj = PPI.human)
cellchat <- computeCommunProb(cellchat, type = "triMean",raw.use = FALSE) 
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
df.net_low <- subsetCommunication(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat_low <- netAnalysis_computeCentrality(
  cellchat, 
  slot.name = "netP") 


object.list <- list(low=cellchat_low,high=cellchat_high)

cellchat <- mergeCellChat(object.list, 
                          add.names = names(object.list))
cellchat
save(object.list,cellchat_high,cellchat_low,cellchat,file = "SNRPE-cellchat.rdata")


#circle plot
strwidth = function(x) {0.3}
pdf(file = "circle plot-Number.pdf",width = 5,height = 5)
netVisual_diffInteraction(cellchat, weight.scale = T)
dev.off()
pdf(file = "circle plot-Strength.pdf",width = 5,height = 5)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
dev.off()
#heatmap1
gg3 <- netVisual_heatmap(cellchat)
gg4 <- netVisual_heatmap(cellchat, measure = "weight")
pdf(file = "heatmap.pdf",width = 8,height = 4)
gg3 + gg4
dev.off()
#heatmap2
extract_diff_data <- function(obj_list, target_cell, direction = "outgoing") {
  net1 <- obj_list[[1]]@net
  net2 <- obj_list[[2]]@net
  all_cells <- union(rownames(net1$count), rownames(net2$count))
  align_matrix <- function(mat, all_names) {
    new_mat <- matrix(0, nrow = length(all_names), ncol = length(all_names))
    dimnames(new_mat) <- list(all_names, all_names)
    common_rows <- intersect(rownames(mat), all_names)
    common_cols <- intersect(colnames(mat), all_names)
    new_mat[common_rows, common_cols] <- mat[common_rows, common_cols]
    return(new_mat)
  }
  count1 <- align_matrix(net1$count, all_cells)
  count2 <- align_matrix(net2$count, all_cells)
  weight1 <- align_matrix(net1$weight, all_cells)
  weight2 <- align_matrix(net2$weight, all_cells)
  
  diff_count <- count2 - count1
  diff_weight <- weight2 - weight1
  if (!target_cell %in% all_cells) {
    stop("NONE")
  }
  
  if (direction == "outgoing") {
    
    vec_count <- diff_count[target_cell, ]
    vec_weight <- diff_weight[target_cell, ]
  } else {
    vec_count <- diff_count[, target_cell]
    vec_weight <- diff_weight[, target_cell]
  }
  
  df <- data.frame(
    Target = names(vec_count),
    Diff_Number_Val = as.numeric(vec_count),   
    Diff_Strength_Val = as.numeric(vec_weight) 
  )
  
  df$Diff_Number_Abs <- abs(df$Diff_Number_Val)
  df$Diff_Strength_Abs <- abs(df$Diff_Strength_Val)
  
  
  df <- df[df$Diff_Number_Abs > 0 | df$Diff_Strength_Abs > 0, ]
  
  return(df)
}
target_cell_name <- "Epithelial_cells" 
inter_direction <- "outgoing"     

plot_data <- extract_diff_data(object.list, target_cell_name, inter_direction)
table(plot_data$Target)
plot_data <- plot_data[plot_data$Target %in% c('B_cells','CD4_Naive_T','CD8_Tcm',
                                               'CD8_Tem','CD8_Temra_Teff','CD8_Tex',
                                               'Th1','Treg',"Macrophage",'NK'),]

max_val <- max(c(plot_data$Diff_Number_Abs, plot_data$Diff_Strength_Abs), na.rm = TRUE)
y_axis_spacer <- paste0(rep("0", nchar(round(max_val)) + 1), collapse = "")
cell_types <- levels(factor(plot_data$Target))

color <- c("#1F77B4","#FF7F0E" ,"#2CA02C","#D62728", "#9467BD", "#8C564B" ,"#E377C2","#BCBD22" ,"#17BECF",
           "#AEC7E8","#FFBB78","#98DF8A" ,"#FF9896" ,"#C5B0D5","#C49C94" ,"#F7B6D2" ,"#DBDB8D" ,"#9EDAE5")
rainbow_colors <- color[1:length(cell_types)]
names(rainbow_colors) <- cell_types
limit_num <- max(abs(plot_data$Diff_Number_Val)) * 1.05
limit_str <- max(abs(plot_data$Diff_Strength_Val)) * 1.05

common_x_scale <- scale_x_discrete(expand = expansion(mult = c(0.1, 0)))

common_margin <- theme(plot.margin = margin(t = 0, b = 0)) 

theme_bar <- theme_minimal() + common_margin +
  theme(
    axis.title = element_blank(), 
    axis.text.x = element_blank(),
    axis.line.y = element_line(color = "black", linewidth = 0.5), 
    axis.ticks.y = element_line(color = "black", linewidth = 0.5),
    axis.text.y = element_text(size = 8, color = "black", hjust = 1), 
    panel.grid = element_blank()
  )

theme_heat <- theme_minimal() + common_margin +
  theme(
    axis.title = element_blank(), 
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(), 
    axis.line = element_blank(),
    
    
    axis.text.y = element_text(size = 8, color = "transparent", hjust = 1),
    axis.ticks.y = element_blank(), 
    panel.grid = element_blank()
  )

theme_strip <- theme_void() + common_margin +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 10),
    axis.text.y = element_text(size = 8, color = "transparent", hjust = 1)
  )


p_bar_top <- ggplot(plot_data, aes(x = Target, y = Diff_Number_Abs, fill = Target)) +
  geom_bar(stat = "identity", width = 0.8, show.legend = FALSE) + 
  scale_fill_manual(values = rainbow_colors) +
  common_x_scale + 
  scale_y_continuous(expand = c(0, 0), breaks = scales::pretty_breaks(n=3)) +
  theme_bar

p_heat_num <- ggplot(plot_data, aes(x = Target, y = "1", fill = Diff_Number_Val)) +
  geom_tile() +
  scale_fill_gradient2(low = "#313695", mid = "white", high = "#A50026", 
                       midpoint = 0, limits = c(-limit_num, limit_num)) +
  common_x_scale + 
  
  scale_y_discrete(expand = c(0, 0), labels = y_axis_spacer) +
  labs(fill = "Diff\nNumber") + 
  theme_heat +
  theme(legend.position = "right") 


p_heat_str <- ggplot(plot_data, aes(x = Target, y = "1", fill = Diff_Strength_Val)) +
  geom_tile() +
  scale_fill_gradient2(low = "#313695", mid = "white", high = "#A50026", 
                       midpoint = 0, limits = c(-limit_str, limit_str)) +
  common_x_scale + 
  
  scale_y_discrete(expand = c(0, 0), labels = y_axis_spacer) +
  labs(fill = "Diff\nStrength") + 
  theme_heat +
  theme(legend.position = "right")


p_bar_btm <- ggplot(plot_data, aes(x = Target, y = -Diff_Strength_Abs, fill = Target)) +
  geom_bar(stat = "identity", width = 0.8, show.legend = FALSE) + 
  scale_fill_manual(values = rainbow_colors) +
  common_x_scale + 
  scale_y_continuous(expand = c(0, 0), labels = abs, breaks = scales::pretty_breaks(n=3)) + 
  theme_bar

p_strip <- ggplot(plot_data, aes(x = Target, y = 1, fill = Target)) +
  geom_tile(show.legend = FALSE) + 
  scale_fill_manual(values = rainbow_colors) +
  common_x_scale + 
  scale_y_continuous(expand = c(0, 0), breaks = 1, labels = y_axis_spacer) + 
  theme_strip

spacer_v <- ggplot() + theme_void()

line_orange <- ggplot() + 
  geom_rect(aes(xmin=0, xmax=1, ymin=0, ymax=1), fill = "#EE9B00") + 
  theme_void() + common_margin +
  scale_x_continuous(expand=c(0,0)) + scale_y_continuous(expand=c(0,0))
line_white <- ggplot() + theme_void() + common_margin
h_ratios <- c(2, 0.1, 1, 0.2, 1, 0.1, 2, 0.4)

col_left <- 
  line_white  / line_white  / 
  line_orange / line_white  / line_orange / 
  line_white  / line_white  / line_white
col_left <- col_left + plot_layout(heights = h_ratios)

col_right <- 
  p_bar_top   / spacer_v    /
  p_heat_num  / spacer_v    / p_heat_str  / 
  spacer_v    / p_bar_btm   / p_strip
col_right <- col_right + plot_layout(heights = h_ratios)
final_plot <- (col_left | spacer_v | col_right) + 
  plot_layout(widths = unit(c(0.2, 0.2, 1), c("cm", "cm", "null")),
              guides = "collect") & 
  theme(legend.position = "right")

print(final_plot)


#
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], 
                                               title = names(object.list)[i], 
                                               weight.MinMax = weight.MinMax)
}
pdf(file = "Cell populations exhibiting significant changes in received or incoming signals.pdf",height = 4,width = 8)
patchwork::wrap_plots(plots = gg)
dev.off()
#
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "Epithelial_cells",
                                            color.use = c("#808080",'#00468BFF',"#E64B35FF"),
                                            label.size = 6,
                                            font.size = 14,
                                            font.size.title = 14
                                            #,signaling.exclude = "MIF"
)

gg2 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "CD8_Tem",
                                            color.use = c("#808080",'#00468BFF',"#E64B35FF"),
                                            label.size = 6,
                                            font.size = 14,
                                            font.size.title = 14
                                            #,signaling.exclude = c("MIF")
)
gg3 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "CD8_Tex",
                                            color.use = c("#808080",'#00468BFF',"#E64B35FF"),
                                            label.size = 6,
                                            font.size = 14,
                                            font.size.title = 14
                                            #,signaling.exclude = c("MIF")
)

pdf(file = "Signaling changes in specific cell populations.pdf",height = 4.5,width = 18)
patchwork::wrap_plots(plots = list(gg1,gg2,gg3))
dev.off()

#rankNet
cell_types <- rownames(cellchat@net[[1]]$count)
group_info <- data.frame(
  ID = 1:length(cell_types),
  CellType = cell_types)
print(group_info)

my_color_map <- c("low"  = "#6682B6",  
                  "high" = "#DFA697")  
gg5 <- rankNet(cellchat, 
               mode = "comparison", 
               measure = "weight", 
               sources.use = 1, 
               targets.use = 5, 
               stacked = T, 
               do.stat = TRUE,
               color.use = my_color_map) 
plot_data <- gg5$data


plot_data$name <- droplevels(plot_data$name)
plot_data$group <- droplevels(plot_data$group) 
real_groups <- levels(plot_data$group)

if(!all(real_groups %in% names(my_color_map))) {
  stop("Wrong", paste(real_groups, collapse=", "))
}

color_calc <- plot_data %>%
  select(name, group, contribution) %>%
  pivot_wider(names_from = group, values_from = contribution, values_fill = 0)

col_name_1 <- real_groups[1]
col_name_2 <- real_groups[2]

color_calc$final_color <- apply(color_calc, 1, function(row) {
  val1 <- as.numeric(row[col_name_1])
  val2 <- as.numeric(row[col_name_2])
  if (val1 >= val2) {
    return(my_color_map[col_name_1])
  } else {
    return(my_color_map[col_name_2])
  }
})

y_levels <- levels(plot_data$name) 
order_df <- data.frame(name = y_levels)
final_df <- left_join(order_df, color_calc, by = "name")

final_df$final_color[is.na(final_df$final_color)] <- "black"
text_colors_vector <- final_df$final_color
pdf(file = "Epi-CD8_Tex.pdf",height = 8,width = 5)
gg5 + theme(
  axis.text.y = element_text(size = 12, color = text_colors_vector),
  axis.text.x = element_text(size = 12),
  axis.title = element_text(size = 14, face = "bold"),
  legend.text = element_text(size = 12),
  legend.title = element_text(size = 12)
)
dev.off()

#
pos.dataset = "high"
features.name = paste0(pos.dataset, ".merged")
cellchat <- identifyOverExpressedGenes(cellchat, 
                                       group.dataset = "datasets", 
                                       pos.dataset = pos.dataset, 
                                       features.name = features.name, 
                                       only.pos = FALSE, 
                                       thresh.pc = 0, 
                                       thresh.fc = 0,
                                       thresh.p = 1, 
                                       group.DE.combined = FALSE) 

net <- netMappingDEG(cellchat, 
                     features.name = features.name, 
                     variable.all = TRUE)
net.up <- subsetCommunication(cellchat, 
                              net = net, 
                              datasets = "high",
                              ligand.logFC = 0.2, 
                              receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, 
                                net = net, 
                                datasets = "low",
                                ligand.logFC = -0.2, 
                                receptor.logFC = NULL)
write.csv(net.up,file = "net.up.csv")
write.csv(net.down,file = "net.down.csv")
gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)


# Chord diagram
mat_tumor <- cellchat@net[[2]]$weight 
cell_name <- "CD8_Tex" 
strength_out <- sum(mat_tumor[cell_name, ]) 
strength_in <- sum(mat_tumor[, cell_name])

print(paste("Out:", strength_out))
print(paste("In:", strength_in))

strwidth <- function(x) {0.3}
#par(mfrow = c(1,2), xpd=TRUE)
#circos.clear()
#circos.par(gap.degree = 2, cell.padding = c(0, 0, 0, 0)) 
pdf(file = "Up-regulated signaling.pdf",width = 7,height = 7)
netVisual_chord_gene(object.list[[2]], 
                     sources.use = 1, 
                     targets.use = c(3,5),
                     slot.name = 'net', 
                     net = net.up, 
                     lab.cex = 0.8, 
                     small.gap = 3.5,
                     title.name = paste0("Up-regulated signaling in ", 
                                         names(object.list)[2]))
dev.off()
pdf(file = "Down-regulated signaling.pdf",width = 7,height = 7)
netVisual_chord_gene(object.list[[1]], 
                     sources.use = 1, 
                     targets.use = c(3,5), 
                     slot.name = 'net', 
                     net = net.down, 
                     lab.cex = 0.8, 
                     small.gap = 3.5, 
                     title.name = paste0("Down-regulated signaling in ", 
                                         names(object.list)[2]))
dev.off()

# wordcloud
library(wordcloud)
#par(mfrow = c(1,2), xpd=TRUE)
pdf(file = "wordcloud-Down-regulated.pdf",width = 5,height = 5)
computeEnrichmentScore(net.down, 
                       measure = c("signaling"),
                       species = 'human', 
                       variable.both = TRUE) #measure = c("ligand", "signaling", "LR-pair"),
dev.off()
pdf(file = "wordcloud-Up-regulated.pdf",width = 5,height = 5)
computeEnrichmentScore(net.up, 
                       measure = c("signaling"),
                       species = 'human', 
                       variable.both = TRUE)
dev.off()
#
cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c( "low","high")) # set factor level
p <- plotGeneExpression(cellchat, 
                        signaling = "MHC-I", 
                        split.by = "datasets", 
                        type = "violin",   #violin,dot,bar
                        color.use = c("#374E55FF","#DF8F44FF")
                        #,colors.ggplot = T
)
final_plot <- p + plot_layout(guides = "collect") & 
  theme(legend.position = "right",             
        legend.justification = "center",      
        legend.title = element_text(size=12), 
        legend.text = element_text(size=10))   
pdf(file = "MHC-I-SNRPE.pdf",width = 9,height = 6)
final_plot
dev.off()

#scmetabolism-----

sc.metabolism.SeuratV5 <- function (obj, method = "VISION", imputation = F, ncores = 2, 
                                    metabolism.type = "KEGG") {
  countexp <- GetAssayData(obj, layer = 'counts')
  countexp <- data.frame(as.matrix(countexp))
  
  signatures_KEGG_metab <- system.file("data", "KEGG_metabolism_nc.gmt", 
                                       package = "scMetabolism")
  signatures_REACTOME_metab <- system.file("data", "REACTOME_metabolism.gmt", 
                                           package = "scMetabolism")
  
  if (metabolism.type == "KEGG") {
    gmtFile <- signatures_KEGG_metab
    cat("Your choice is: KEGG\n")
  }
  if (metabolism.type == "REACTOME") {
    gmtFile <- signatures_REACTOME_metab
    cat("Your choice is: REACTOME\n")
  }
  
  if (imputation == F) {
    countexp2 <- countexp
  }
  if (imputation == T) {
    cat("Start imputation...\n")
    cat("Citation: George C. Linderman, Jun Zhao, Yuval Kluger. Zero-preserving imputation of scRNA-seq data using low-rank approximation. bioRxiv. doi: https://doi.org/10.1101/397588 \n")
    result.completed <- alra(as.matrix(countexp))
    countexp2 <- result.completed[[3]]
    row.names(countexp2) <- row.names(countexp)
  }
  
  cat("Start quantify the metabolism activity...\n")
  
  if (method == "VISION") {
    library(VISION)
    n.umi <- colSums(countexp2)
    scaled_counts <- t(t(countexp2)/n.umi) * median(n.umi)
    vis <- Vision(scaled_counts, signatures = gmtFile)
    options(mc.cores = ncores)
    vis <- analyze(vis)
    signature_exp <- data.frame(t(vis@SigScores))
  }
  if (method == "AUCell") {
    library(AUCell)
    library(GSEABase)
    cells_rankings <- AUCell_buildRankings(as.matrix(countexp2), 
                                           nCores = ncores, plotStats = F)
    geneSets <- getGmt(gmtFile)
    cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
    signature_exp <- data.frame(getAUC(cells_AUC))
  }
  if (method == "ssGSEA") {
    library(GSVA)
    library(GSEABase)
    geneSets <- getGmt(gmtFile)
    gsva_es <- gsva(as.matrix(countexp2), geneSets, method = c("ssgsea"), 
                    kcdf = c("Poisson"), parallel.sz = ncores)
    signature_exp <- data.frame(gsva_es)
  }
  
  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/   \n\n")
  
  obj@assays$METABOLISM$score <- signature_exp
  obj
}
Idents(scRNA) <- "celltype"
table(Idents(scRNA))
scRNA1 <- subset(scRNA,scRNA$celltype=="CD8_Tem")
scRNA_high <- scRNA1[,scRNA1$SNRPE%in% c("high")]
scRNA_low <-scRNA1[,scRNA1$SNRPE%in% c("low")]
table(Idents(scRNA_high))
metabolism_high <- sc.metabolism.SeuratV5(obj = scRNA_high,
                                          method = "AUCell",
                                          imputation = F, 
                                          ncores = 4, 
                                          metabolism.type = "KEGG")


metabolism_low <- sc.metabolism.SeuratV5(obj = scRNA_low,
                                         method = "AUCell",
                                         imputation = F, 
                                         ncores = 4, 
                                         metabolism.type = "KEGG")

high_met <- metabolism_high@assays$METABOLISM$score
low_met <- metabolism_low@assays$METABOLISM$score

save(high_met,low_met,file = "SNRPE-CD8_Tem-METABOLISM.rdata")
save(metabolism_high,metabolism_low,file = "SNRPE-CD8_Tem-METABOLISM.rdata")
head(rownames(high_met)) 
#
high_met <- t(high_met)
low_met <- t(low_met)
high_met <- as.data.frame(high_met)
low_met <- as.data.frame(low_met)
high_met$Group <- rep("High",length(nrow(high_met)))
low_met$Group <- rep("Low",length(nrow(low_met)))
identical(colnames(high_met),colnames(low_met))
metabolism.df <- rbind(high_met,low_met)
metabolism.df$ID <- rownames(metabolism.df)
metabolism_long <- metabolism.df%>% 
  select(ID,Group,everything()) %>% 
  pivot_longer(- c(1:2),names_to = "cell_type",values_to = "Score") 

table(metabolism_long$Group)

metabolism_long$Group <- factor(metabolism_long$Group,levels = c('High','Low'))
table(metabolism_long$Group)
metabolism_wilcox <- metabolism_long %>% 
  group_by(cell_type) %>%  
  wilcox_test(Score ~ Group, detailed = T) 

table(metabolism_long$Group)

metabolism_wilcox_up <- metabolism_wilcox[metabolism_wilcox$estimate>0 &metabolism_wilcox$p<0.05, ]
metabolism_wilcox_down <- metabolism_wilcox[metabolism_wilcox$estimate<0 &metabolism_wilcox$p<0.05, ]
metabolism_wilcox_change <- metabolism_wilcox[metabolism_wilcox$p<0.05, ]



metabolism.df <- rbind(high_met,low_met)
plot_data <- metabolism.df %>%
  group_by(Group) %>%
  summarise(across(everything(), mean)) %>%
  pivot_longer(cols = -Group, names_to = "Pathway", values_to = "Score")

diff_data <- plot_data %>%
  pivot_wider(names_from = Group, values_from = Score) 
diff_data <- as.data.frame(diff_data)
rownames(diff_data) <- diff_data $Pathway
diff_data <- diff_data[match(metabolism_wilcox$cell_type,rownames(diff_data)),]
identical(metabolism_wilcox$cell_type,rownames(diff_data))
diff_data$Diff <- metabolism_wilcox$estimate

diff_data <- diff_data %>%
  filter(Pathway %in% metabolism_wilcox_change$cell_type) %>%
  arrange(desc(Diff))

top_pathways <- head(diff_data$Pathway, 10) 
bottom_pathways <- tail(diff_data$Pathway, 10) 
target_pathways <- c(top_pathways, bottom_pathways)


order_levels <- diff_data %>% 
  filter(Pathway %in% target_pathways) %>%
  arrange(Diff) %>% 
  pull(Pathway)
order_levels_up <- diff_data %>% 
  filter(Pathway %in% top_pathways) %>%
  arrange(Diff) %>% 
  pull(Pathway)
order_levels_down <- diff_data %>% 
  filter(Pathway %in% bottom_pathways) %>%
  arrange(Diff) %>% 
  pull(Pathway)
plot_data$HR <- ifelse(plot_data$Pathway %in% metabolism_wilcox_up$cell_type,1,
                       ifelse(plot_data$Pathway %in% metabolism_wilcox_down$cell_type,-1,0))
pathway <- order_levels
plot_data1 <- plot_data[plot_data$Pathway %in% pathway,]
plot_data1$Score1 <- ifelse(plot_data1$HR>0,plot_data1$Score,-plot_data1$Score)
pathway_order <- plot_data1 %>%
  group_by(Pathway) %>%
  summarise(
    mean_score = mean(Score1),  
    direction = ifelse(mean(Score1) > 0, "Up", "Down")
  ) %>%
  arrange(direction, mean_score)
plot_data1$Pathway <- factor(plot_data1$Pathway, levels = pathway_order$Pathway)
table(plot_data1$Group)
plot_data1$Group <- factor(plot_data1$Group,levels = c('Low','High'))


pdf(file = "CD8_Tex-METABOLISM.pdf",width = 12,height = 10)
ggplot(plot_data1,aes(Pathway,Score1,fill=Group))+
  #geom_bar(stat = "identity", position = "dodge")+
  #geom_col()+
  geom_col(aes(fill=Group),position = position_dodge(0.9),width = 0.9)+
  theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border = element_blank(),
        legend.position = "top",
        legend.title = element_text(size=18), 
        legend.text = element_text(size=18),
        axis.title.x=element_text(size=18,face = "bold"),
        axis.title.y=element_text(size=18,face = "bold"),
        axis.text = element_text(color="black",size=18),
        axis.line.x = element_line(color='black'),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank())+
  coord_flip(clip = "off")+
  scale_fill_manual(values = c("#68B0CC","#F0988C"))+ #"#D93636","#4F76B8";"#68B0CC","#F0988C";"#1084A4","#8D4873"
  geom_segment(aes(y=0, yend=0,x=0,xend=20.5))+  
  geom_text(data = plot_data1[which(plot_data1$HR>0),],aes(x=Pathway, y=-0.0005, 
                                                           #label =Pathway,
                                                           label = str_wrap(Pathway, width = 30),
                                                           lineheight = 0.8),hjust=1, size=6)+#lineheight<1
  geom_text(data = plot_data1[which(plot_data1$HR<0),],aes(x=Pathway, y=0.0005, 
                                                           #label =Pathway,
                                                           label = str_wrap(Pathway, width = 30),
                                                           lineheight = 0.8),hjust=0, size=6)+
  annotate("text", x = 15, y = 0.07, label = "UP", size = 8, fontface = "bold", color="#F0988C") +  
  annotate("text", x = 5, y =-0.07, label = "DOWN", size =8, fontface = "bold", color="#68B0CC") 
# +scale_y_continuous(limits = c(-max(abs(plot_data1$Score1))*1.5, max(abs(plot_data1$Score1))*1.5))

dev.off()
#
high_met <- t(high_met)
low_met <- t(low_met)
high_met <- as.data.frame(high_met)
low_met <- as.data.frame(low_met)
high_met$Group <- rep("High",length(nrow(high_met)))
low_met$Group <- rep("Low",length(nrow(low_met)))
identical(colnames(high_met),colnames(low_met))
metabolism.df <- rbind(high_met,low_met)
plot_data <- metabolism.df %>%
  group_by(Group) %>%
  summarise(across(everything(), mean)) %>%
  pivot_longer(cols = -Group, names_to = "Pathway", values_to = "Score")

diff_data <- plot_data %>%
  pivot_wider(names_from = Group, values_from = Score) %>%
  mutate(Diff = High - Low) %>% 
  mutate(Category = ifelse(Diff > 0, "UP", "DOWN")) %>% 
  arrange(desc(Diff)) 

top_pathways <- head(diff_data$Pathway, 10) 
bottom_pathways <- tail(diff_data$Pathway, 10)
target_pathways <- c(top_pathways, bottom_pathways)


order_levels <- diff_data %>% 
  filter(Pathway %in% target_pathways) %>%
  arrange(Diff) %>%
  pull(Pathway)
order_levels_up <- diff_data %>% 
  filter(Pathway %in% top_pathways) %>%
  arrange(Diff) %>% 
  pull(Pathway)
order_levels_down <- diff_data %>% 
  filter(Pathway %in% bottom_pathways) %>%
  arrange(Diff) %>% 
  pull(Pathway)

data_up <- plot_data %>% 
  filter(Pathway %in% diff_data$Pathway[diff_data$Category == "UP"]) %>% 
  filter(Pathway %in% order_levels)
data_down <- plot_data %>% 
  filter(Pathway %in% diff_data$Pathway[diff_data$Category == "DOWN"]) %>% 
  filter(Pathway %in% order_levels)

my_colors <- c("High" = "#FF9896", "Low" = "#4F76B8")


order_up <- diff_data %>%  filter(Pathway %in% order_levels_up )%>%
  filter(Category == "UP") %>% arrange(High) %>% pull(Pathway) 

data_up$Pathway <- factor(data_up$Pathway, levels = order_up)

max_score_up <- max(data_up$Score) * 1.05 

p_up <- ggplot(data_up, aes(x = Pathway, y = Score, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  coord_flip() +
  scale_x_discrete(position = "bottom",labels = function(x) str_wrap(x, width = 30)) +
  scale_fill_manual(values = my_colors) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "top",
    legend.title = element_text(size=18), 
    legend.text = element_text(size=18),
    axis.title.x=element_text(size=18,face = "bold"),
    axis.title.y=element_text(size=18,face = "bold"),
    axis.text.x = element_text(size = 18,color = "black"),
    axis.text.y = element_text(size = 18, color = "black",  hjust = 1), 
    axis.ticks.x = element_blank(),
    panel.border = element_rect(color = "orange", fill = NA, linewidth = 1.5), 
    plot.margin = unit(c(5, 5, 0, 5), "pt") 
  ) +
  
  annotate("text", x = 1, y = max_score_up, label = "UP", color = "orange", 
           size = 8,  fontface = "bold",hjust = 1, vjust = 0) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) 

order_down <- diff_data %>%  filter(Pathway %in% order_levels_down )%>% filter(Category == "DOWN") %>% arrange(desc(Low)) %>% pull(Pathway)
data_down$Pathway <- factor(data_down$Pathway, levels = order_down)

max_score_down <- max(data_down$Score) * 1.05

p_down <- ggplot(data_down, aes(x = Pathway, y = Score, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_y_reverse(expand = expansion(mult = c(0.1, 0))) + 
  coord_flip() +
  scale_x_discrete(position = "top",labels = function(x) str_wrap(x, width = 30)) +
  scale_fill_manual(values = my_colors) +
  labs(x = "", y = "KEGG Pathway Score") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    legend.title = element_text(size=18), 
    legend.text = element_text(size=18),
    axis.title.x=element_text(size=18,face = "bold"),
    axis.title.y=element_text(size=18,face = "bold"),
    axis.text.y = element_text(size = 18, color = "black",  hjust = 0),
    axis.text.x = element_text(size = 18,color = "black"),
    panel.border = element_rect(color = "#4F76B8", fill = NA, linewidth = 1.5),
    plot.margin = unit(c(0, 5, 5, 5), "pt") 
  ) +
  annotate("text", x = length(order_levels_down), y = max_score_down, label = "DOWN", 
           color = "#4F76B8", size = 8, fontface = "bold",hjust = 0, vjust = 1)


pdf("Metabolism_up.pdf",width = 8, height = 6 )
p_up
dev.off()
pdf("Metabolism_down.pdf",width = 8, height = 6 )
p_down
dev.off()