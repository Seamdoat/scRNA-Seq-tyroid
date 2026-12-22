library(Seurat)
library(knitr)
opts_chunk$set(error=FALSE, message=FALSE, warning=FALSE, cache=TRUE)
library(dplyr)
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggplot2)

#loading the data 
sample_id <- "Young_1"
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

as_tibble(
  pbmc[[]], # Metadata extraction
  rownames="Cell.Barcode"
) -> qc.metrics
qc.metrics

#quality control checks of data
qc.metrics %>%
  arrange(percent.mt) %>%
  ggplot(aes(nCount_RNA,nFeature_RNA,colour=percent.mt)) + 
  geom_point() + 
  scale_color_gradientn(colors=c("black","blue","green2","red","yellow")) +
  ggtitle("Example of plotting QC metrics") +
  geom_hline(yintercept = 550) +
  geom_hline(yintercept = 1200) 
qc.metrics %>%
  arrange(percent.mt) %>%
  ggplot(aes(nCount_RNA,nFeature_RNA,colour=percent.mt)) + 
  geom_point(size=0.7) + 
  scale_color_gradientn(colors=c("black","blue","green2","red","yellow")) +
  ggtitle("Example of plotting QC metrics") +
  geom_hline(yintercept = 550) +
  geom_hline(yintercept = 1200) +
  scale_x_log10() + scale_y_log10() +
  xlab("nCount_RNA (log10)") +
  ylab("nFeature_RNA (log10)")
qc.metrics %>%
  ggplot(aes(percent.mt)) + 
  geom_histogram(binwidth = 0.5, fill="yellow", colour="black") +
  ggtitle("Distribution of Percentage Mitochondrion")

#data normalisation
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc@assays$RNA@layers$data

#average expression for each gene, check top average expressed genes
apply(pbmc@assays$RNA@layers$data,1,mean) -> gene.expression
names(gene.expression) <- rownames(pbmc)
sort(gene.expression, decreasing = TRUE) -> gene.expression
head(gene.expression, n=50)

#select highly vairable genes, display first few lines, show top 10 varaible features
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
HVFInfo(pbmc)[1:10,]
top10 <- head(VariableFeatures(pbmc), 10)
top10

