library(Seurat)
library(knitr)
opts_chunk$set(error=FALSE, message=FALSE, warning=FALSE, cache=TRUE)
library(dplyr)
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)
library(SingleR)
library(celldex)
library(scrapper)

#loading the data 
sample_id <- "Old_3"
sample_dir <- file.path("samples", sample_id)

pbmc.data <- Read10X(data.dir = sample_dir)
metadata <- read.delim(
  file.path(sample_dir, "metadata.tsv"),
  row.names = "Index",
  check.names = FALSE
)
stopifnot(
  identical(colnames(pbmc.data), rownames(metadata)),
  all(metadata$orig.ident_new == sample_id)
)

# The original tutorial uses the object name pbmc.
pbmc <- CreateSeuratObject(
  counts = pbmc.data,
  project = sample_id,
  meta.data = metadata
)
pbmc

#checking the data
length(rownames(pbmc))
length(colnames(pbmc))
dim(pbmc)
rownames(pbmc)[1:5]
colnames(pbmc)[1:5]
head(pbmc@meta.data, 7)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size=0.1)
FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size = 1)

#add collumn for mitochondrial percentage
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
#check for ribosomal genes
grep("^RP[LS]",rownames(pbmc),value = TRUE)
#add collumn for ribosonal percentage
pbmc[["percent.ribo"]] <- PercentageFeatureSet(pbmc, pattern = "^RP[LS]")

#graphically show features for analysing data
plots <- VlnPlot(pbmc,features = c("nFeature_RNA", "nCount_RNA","percent.mt"),pt.size = 0.1,combine = FALSE)
plots[[1]] <- plots[[1]] +
  labs(title = "RNA features", x = NULL) +
  scale_x_discrete(labels = c("Thy04" = "young"))+
  NoLegend()
plots[[2]] <- plots[[2]] +
  labs(title = "RNA counts", x = NULL) +
  scale_x_discrete(labels = c("Thy04" = "young"))+
  NoLegend()
plots[[3]] <- plots[[3]] +
  labs(title = "Percentage mitochondrial", x = NULL) +
  scale_x_discrete(labels = c("Thy04" = "young"))+
  NoLegend()

f_c <- wrap_plots(plots, ncol = 3)
ggsave("features-counts.png", plot = f_c, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 6, dpi = 600)


as_tibble(
  pbmc[[]], # Metadata extraction
  rownames="Cell.Barcode"
) -> qc.metrics
qc.metrics

#quality control checks of data
QC1 <- qc.metrics %>%
  arrange(percent.mt) %>%
  ggplot(aes(nCount_RNA,nFeature_RNA,colour=percent.mt)) + 
  geom_point() + 
  scale_color_gradientn(colors=c("black","blue","green2","red","yellow")) +
  geom_hline(yintercept = 550) +
  geom_hline(yintercept = 1200) 
QC2 <- qc.metrics %>%
  arrange(percent.mt) %>%
  ggplot(aes(nCount_RNA,nFeature_RNA,colour=percent.mt)) + 
  geom_point(size=0.7) + 
  scale_color_gradientn(colors=c("black","blue","green2","red","yellow")) +
  geom_hline(yintercept = 550) +
  geom_hline(yintercept = 1200) +
  scale_x_log10() + scale_y_log10() +
  xlab("nCount_RNA (log10)") +
  ylab("nFeature_RNA (log10)")
QC3 <- qc.metrics %>%
  ggplot(aes(percent.mt)) + 
  geom_histogram(binwidth = 0.5, fill="yellow", colour="black")
QCs <- (QC1|QC2|QC3)+plot_annotation(tag_levels = "A")
ggsave("QCs_young.png", plot = QCs, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 5)

#pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt <20)

#data normalization
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc@assays$RNA@layers$data

#average expression for each gene, check top average expressed genes
apply(pbmc@assays$RNA@layers$data,1,mean) -> gene.expression
names(gene.expression) <- rownames(pbmc)
sort(gene.expression, decreasing = TRUE) -> gene.expression
head(gene.expression, n=50)

#select highly variable genes, display first few lines, show top 10 variable features
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
HVFInfo(pbmc)[1:10,]
top10 <- head(VariableFeatures(pbmc), 10)
top10

#variance plotted against mean to see if large enough difference
plot1 <- VariableFeaturePlot(pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
ggsave("varience-mean_young.png", plot = plot2, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 5)


#scale data and store
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)
pbmc@assays[["RNA"]]@layers[["scale.data"]][1:10, 1:10]

#run principal component analysis using determined variable features, aiming to reduce size of data set
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc), npcs = 50, reduction.name = "pca", reduction.key = "PC_", seed.use = 42)

#view results in several ways:
#written out variables collapsed into each PC
print(pbmc[["pca"]], dims = 1:6, nfeatures = 5)
#visualise the loadings on a graph to see degree to which each affects
plot1 <- VizDimLoadings(pbmc, dims = 1:6, reduction = "pca") & theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 10)) & scale_x_continuous(limits = c(-0.1, 0.1), breaks = seq(-0.1, 0.1, 0.05))
#visualise clusters formed between different PCs by altering dims
plot2 <- DimPlot(pbmc, dims=c(1,2), reduction = "pca") + NoLegend()
#visualise in a heat map effects of different variables
plot3 <- DimHeatmap(pbmc, dims = 1:6, reduction = "pca", fast = FALSE) & theme(axis.text.y = element_text(size = 5))
#visualise how many PCs are likely to be needed to represent data
plot4 <- ElbowPlot(pbmc, ndims = 200, reduction = "pca")
final_plot <- wrap_plots(
  A = wrap_elements(full = plot1),
  B = plot2,
  C = wrap_elements(full = plot3),
  D = plot4,
  design = "AC\nBD",
  heights = c(2, 1)
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
final_plot
ggsave("PCs_young.png", plot = final_plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#UMAP (Uniform Manifold Approximation and Projection) non-linear dimensional reduction. top 20 dimensions used based on previous visualisation
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 30, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.5, seed.use = 42, reduction.name = "umap")
pbmc
plot <- DimPlot(pbmc, reduction = "umap") + NoLegend()
plot
#tSNE run
RunTSNE(
  pbmc,
  reduction = "pca",
  dims=1:20,
  seed.use = 42, 
  perplexity=200,
  reduction.name = "tsne",
  reduction.key = "tSNE_"
) -> pbmc

plot1 <- DimPlot(pbmc, reduction = "tsne", pt.size = 1) + NoLegend()
combi <- wrap_plots(
  A = wrap_elements(full = plot),
  B = plot1,
  design = "AB"
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"), element_point(colour = 'red' ) )
ggsave("UMAPplot_young.png", plot = combi, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#other combinations of n.neighbours and n.components
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 30, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.3, seed.use = 42, reduction.name = "umap")
pbmc
plot1 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 500, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.3, seed.use = 42, reduction.name = "umap")
pbmc
plot2 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 250, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.3, seed.use = 42, reduction.name = "umap")
pbmc
plot3 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 30, n.components = 20, metric = "cosine", 
                learning.rate = 1, min.dist = 0.3, seed.use = 42, reduction.name = "umap")
pbmc
plot4 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 30, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.03, seed.use = 42, reduction.name = "umap")
pbmc
plot5 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
pbmc <- RunUMAP(pbmc, dims = 1:20, reduction = "pca", slot = "data", 
                n.neighbors = 30, n.components = 2, metric = "cosine", 
                learning.rate = 1, min.dist = 0.9, seed.use = 42, reduction.name = "umap")
pbmc
plot6 <- DimPlot(pbmc, reduction = "umap") + NoLegend()
plots <- wrap_plots(
  A = wrap_elements(full = plot1),
  B = plot2,
  C = wrap_elements(full = plot3),
  D = plot4,
  E = wrap_elements(full = plot5),
  F = plot6,
  design = "ABC\nDEF"
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
plots
ggsave("UMAPplots_young.png", plot = plots, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 6)

#testing tSNE perplexities
RunTSNE(
  pbmc,
  reduction = "pca",
  dims=1:20,
  seed.use = 42, 
  perplexity=200,
  reduction.name = "tsne",
  reduction.key = "tSNE_"
) -> pbmc
plot1 <- DimPlot(pbmc, reduction = "tsne", pt.size = 1) + NoLegend()
RunTSNE(
  pbmc,
  reduction = "pca",
  dims=1:20,
  seed.use = 42, 
  perplexity=500,
  reduction.name = "tsne",
  reduction.key = "tSNE_"
) -> pbmc
plot2 <- DimPlot(pbmc, reduction = "tsne", pt.size = 1) + NoLegend()
RunTSNE(
  pbmc,
  reduction = "pca",
  dims=1:20,
  seed.use = 42, 
  perplexity=100,
  reduction.name = "tsne",
  reduction.key = "tSNE_"
) -> pbmc
plot3 <- DimPlot(pbmc, reduction = "tsne", pt.size = 1) + NoLegend()
RunTSNE(
  pbmc,
  reduction = "pca",
  dims=1:20,
  seed.use = 42, 
  perplexity=20,
  reduction.name = "tsne",
  reduction.key = "tSNE_"
) -> pbmc
plot4 <- DimPlot(pbmc, reduction = "tsne", pt.size = 1) + NoLegend()
plots <- wrap_plots(
  A = wrap_elements(full = plot1),
  B = plot2,
  C = wrap_elements(full = plot3),
  D = plot4,
  design = "AB\nCD"
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
plots
ggsave("tSNEplots_young.png", plot = plots, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#finding the neighbours to label clusters
pbmc <- FindNeighbors(pbmc, reduction = "pca", dims = 1:20, k.param = 20)
pbmc@graphs$RNA_snn[1:20,1:20]
pbmc <- FindClusters(pbmc, resolution = 0.5)
head(pbmc$seurat_clusters, n=10)
DimPlot(pbmc, reduction="pca", label = TRUE) + ggtitle("PC1 vs PC2 with Clusters")

#finding PCs that resolve clusters well, 
plot1 <- DimPlot(pbmc, reduction="pca", dims=c(1,2), label=TRUE) + ggtitle("PC1 vs PC2 with Clusters") + NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot2 <- DimPlot(pbmc, reduction="pca", dims=c(1,3), label=TRUE) + ggtitle("PC1 vs PC3 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot3 <- DimPlot(pbmc, reduction="pca", dims=c(1,4), label=TRUE) + ggtitle("PC1 vs PC4 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot4 <- DimPlot(pbmc, reduction="pca", dims=c(1,5), label=TRUE) + ggtitle("PC1 vs PC5 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot5 <- DimPlot(pbmc, reduction="pca", dims=c(1,6), label=TRUE) + ggtitle("PC1 vs PC6 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot6 <- DimPlot(pbmc, reduction="pca", dims=c(1,7), label=TRUE) + ggtitle("PC1 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot7 <- DimPlot(pbmc, reduction="pca", dims=c(2,3), label=TRUE) + ggtitle("PC2 vs PC3 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot8 <- DimPlot(pbmc, reduction="pca", dims=c(2,4), label=TRUE) + ggtitle("PC2 vs PC4 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot9 <- DimPlot(pbmc, reduction="pca", dims=c(2,5), label=TRUE) + ggtitle("PC2 vs PC5 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot10 <- DimPlot(pbmc, reduction="pca", dims=c(2,6), label=TRUE) + ggtitle("PC2 vs PC6 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot11 <- DimPlot(pbmc, reduction="pca", dims=c(2,7), label=TRUE) + ggtitle("PC2 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot12 <- DimPlot(pbmc, reduction="pca", dims=c(3,4), label=TRUE) + ggtitle("PC3 vs PC4 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot13 <- DimPlot(pbmc, reduction="pca", dims=c(3,5), label=TRUE) + ggtitle("PC3 vs PC5 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot14 <- DimPlot(pbmc, reduction="pca", dims=c(3,6), label=TRUE) + ggtitle("PC3 vs PC6 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot15 <- DimPlot(pbmc, reduction="pca", dims=c(3,7), label=TRUE) + ggtitle("PC3 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot16 <- DimPlot(pbmc, reduction="pca", dims=c(4,5), label=TRUE) + ggtitle("PC4 vs PC5 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot17 <- DimPlot(pbmc, reduction="pca", dims=c(4,6), label=TRUE) + ggtitle("PC4 vs PC6 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot18 <- DimPlot(pbmc, reduction="pca", dims=c(4,7), label=TRUE) + ggtitle("PC4 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot19 <- DimPlot(pbmc, reduction="pca", dims=c(5,6), label=TRUE) + ggtitle("PC5 vs PC6 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot20 <- DimPlot(pbmc, reduction="pca", dims=c(5,7), label=TRUE) + ggtitle("PC5 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
plot21 <- DimPlot(pbmc, reduction="pca", dims=c(6,7), label=TRUE) + ggtitle("PC6 vs PC7 with Clusters")+ NoLegend() + theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
clusters <- (plot1|plot2|plot3|plot4)/(plot5|plot6|plot7|plot8)/(plot9|plot10|plot11|plot12)/(plot13|plot14|plot15|plot16)/(plot17|plot18|plot19|plot20|plot21)
ggsave("UMAPclusters_young.png", plot = clusters, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

plot<- DimPlot(pbmc, reduction="tsne", pt.size = 1, label = TRUE, label.size = 7)+NoLegend()|DimPlot(pbmc, reduction="umap", pt.size = 1, label = TRUE, label.size = 7)+NoLegend()
ggsave("labelledtSNEandUMAP_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#visualize properties of the clusters. TG used as example thyroid gene
cRNA <- VlnPlot(pbmc,features="nCount_RNA",alpha=0.1)+NoLegend()+theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
fRNA <- VlnPlot(pbmc,features="nFeature_RNA",alpha=0.1)+NoLegend()+theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
mtRNA <- VlnPlot(pbmc,features="percent.mt")+NoLegend()+theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))
TGRNA <- VlnPlot(pbmc,features="TG")+NoLegend()+theme(axis.text.y = element_text(size = 5),axis.text.x = element_text(size = 8), axis.title.x = element_text(size = 5), axis.title.y = element_text(size = 5), title = element_text(size = 5))

clusprop <- wrap_plots(
  A = wrap_elements(full = cRNA),
  B = fRNA,
  C = wrap_elements(full = mtRNA),
  D = TGRNA,
  design = "AB\nCD",
  heights = c(1,1.5)
) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))
ggsave("clusterproperties_young.png", plot = clusprop, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 10)

#find markers to label clusters by
FindMarkers(pbmc, slot = "data", ident.1 = 0, min.pct = 0.25, test.use = "wilcox")

VlnPlot(pbmc,features="NKX2-1")
cluster5.markers <- FindMarkers(pbmc, ident.1 = 5, ident.2 = c(0, 3))
head(cluster5.markers, n = 5)       

#finding all markers
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, test.use = "wilcox", slot = "data")
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 3) %>%
  ungroup() %>%
  print(n = 51)
headmarkers <-pbmc
write_csv(pbmc.markers, "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young/pbmcmarker.csv")

#visualise marker genes for clusters
plot<-VlnPlot(pbmc, features = c("PAX8", "GPRC5A","MAFF","FLT1","RGS5", "PTPRC","THBD","IFI27","CD24","TYROBP","DCN","NKG7","CCL21", "ACKR1","SEMA3G","FCN1"))+ plot_annotation(tag_levels = "A")
ggsave("markervln_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)
plot<-VlnPlot(pbmc, features = c("PAX8", "B2M","HLA-DRA","HLA-A","DNAJB1", "TG","TRIB1","CD55"))+ plot_annotation(tag_levels = "A")
ggsave("ptcvln_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)
plot<-FeaturePlot(pbmc, features = c("PAX8", "GPRC5A","MAFF","FLT1","RGS5", "PTPRC","THBD","IFI27","CD24","TYROBP","DCN","NKG7","CCL21", "ACKR1","SEMA3G","FCN1"))+ plot_annotation(tag_levels = "A")
ggsave("markerfeature_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)
plot<-FeaturePlot(pbmc, features = c("PAX8", "B2M","HLA-DRA","HLA-A","DNAJB1", "TG","TRIB1","CD55"))+ plot_annotation(tag_levels = "A")
ggsave("ptcfeature_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)
pbmc.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10
plot<-DoHeatmap(pbmc, features = top10$gene) + NoLegend()
ggsave("markerheatmap_young.png", plot = plot, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#manually labelled UMAP
new.cluster.ids <- c("Thyroid glandular","epithelial (1)","epithelial (2)","adipocytes (1)","vascular endothelial (1)","fibroblasts (1)","monocytes (1)","vascular endothelial (2)","adipocytes (2)","epithelial (3)","monocytes (2)","fibroblasts (2)","NK cells","lymphatic endothelial cells","vascular endothelial (3)","vascular endothelial (4)","monocytes (3)")
names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)
plot_umap_manual <- DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()
ggsave("manualUMAP_young.png", plot = plot_umap_manual, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 10, height = 12)

#automatically labelled UMAP
ref <- BlueprintEncodeData()
ref
pred <- SingleR(
  test = GetAssayData(pbmc, assay = "RNA", layer = "counts"),
  clusters = Idents(pbmc),
  ref = ref,
  labels = ref$label.main
)
pred
new.cluster.ids <- pred$labels
names(new.cluster.ids) <- levels(pbmc)
pbmc_with_annotation <- RenameIdents(pbmc, new.cluster.ids)
plot_umap_SingleR_BlueprintEncodeData_label_main <- DimPlot(pbmc_with_annotation, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

plot_umap_SingleR_BlueprintEncodeData_label_main

plot_umap_SingleR_BlueprintEncodeData_label_main_ggplot2 <- DimPlot(pbmc_with_annotation, reduction = "umap", label = TRUE, label.size = 4.5) + xlab("UMAP_1") + ylab("UMAP_2") +
  theme(axis.title = element_text(size = 18), legend.text = element_text(size = 18)) + guides(colour = guide_legend(override.aes = list(size = 10))) + NoLegend()

#generate plot containing both UMAPs
plot_umap_SingleR_BlueprintEncodeData_label_main_ggplot2
plotb <- plot_umap_manual + plot_umap_SingleR_BlueprintEncodeData_label_main
ggsave("labelledUMAPs_young.png", plot = plotb, path = "C:/Users/amymi/OneDrive - University of Bath/Documents/capstone/Young", width = 13, height = 8)
