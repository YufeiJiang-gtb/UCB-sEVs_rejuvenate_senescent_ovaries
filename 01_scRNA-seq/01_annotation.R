library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
library(SingleR)
library(SummarizedExperiment)
library(harmony)
library(tidyverse)

seu.list <- list()
for (d in dir('data')) {
    path <- paste0('data/', d, '/filtered_feature_bc_matrix')
    data <- Read10X(path)
    scobj <- CreateSeuratObject(data, project = sub('_.*', '', d), min.cells = 3, min.features = 200)
    scobj[["percent.mt"]] <- PercentageFeatureSet(scobj, pattern = "^mt-")
    seu.list[[sub('_.*', '', d)]] <- scobj
} 
scatter_plots <- lapply(seu.list, function(seu){
    p1 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt")
    p2 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
    return(p1 + p2)})
for (p in scatter_plots) print(p)
for (i in 1:length(seu.list)) {
    seu.list[[i]] <- subset(seu.list[[i]], subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & nCount_RNA < 40000 & percent.mt < 30)
} 
seu.list <- lapply(seu.list, NormalizeData)

# harmony
sub_seurat <- Reduce(merge, seu.list) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(npcs = 50)
ElbowPlot(sub_seurat, ndims = 50)
sub_seurat <- IntegrateLayers(
  object = sub_seurat, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = TRUE)
sub_seurat <- JoinLayers(sub_seurat, assay = "RNA")
sub_seurat <- RunUMAP(sub_seurat, reduction = "harmony", dims = 1:20)
sub_seurat <- FindNeighbors(sub_seurat, reduction = "harmony", dims=1:20)
sub_seurat <- FindClusters(sub_seurat)

saveRDS(sub_seurat, 'sub_seurat.rds')

################################## annotation #########################################
sub_seurat <- readRDS('sub_seurat.rds')
ovary_ref <- readRDS('GSE232309_age.combined.RDS')
to_sumexp <- function(seu) {
    expr_data <- GetAssayData(seu, assay = 'RNA', layer = 'data')
    meta <- seu@meta.data
    sumexp <- SummarizedExperiment(assays = list(logcounts = expr_data), colData = meta)
    return(sumexp)
} 
int_se <- to_sumexp(sub_seurat)
ref_se <- to_sumexp(ovary_ref)
pred_ovary <- SingleR(test = int_se, ref = ref_se, assay.type.test=1, labels = ref_se$cluster.names)
sub_seurat$pred_ovary <- pred_ovary$pruned.labels
ovary_comp <- table(sub_seurat$seurat_clusters, sub_seurat$pred_ovary)

immgen_se <- readRDS('anno/immgen_se.rds')
pred_imm <- SingleR(test = int_se, ref = immgen_se, assay.type.test=1, labels = immgen_se$label.main)
sub_seurat$immgen_labels <- pred_imm$labels
table(sub_seurat$seurat_clusters, sub_seurat$immgen_labels)

saveRDS(sub_seurat, 'sub_seurat.rds')
saveRDS(pred_ovary, 'anno/pred_ovary.rds')
saveRDS(pred_imm, 'anno/pred_imm.rds')

sub.markers <- FindAllMarkers(sub_seurat, min.pct = 0.25, only.pos = TRUE, verbose = FALSE)
sub_seurat@meta.data <- sub_seurat@meta.data %>% mutate(cell_type=case_when(
  seurat_clusters %in% c(0,2,7) ~ 'Inhba-high Gran',
  seurat_clusters %in% c(1,12,20,25) ~ 'Fibro',
  seurat_clusters %in% c(3,6,22,23) ~ 'T',
  seurat_clusters %in% c(4) ~ 'B',
  seurat_clusters %in% c(5) ~ 'ILT',
  seurat_clusters %in% c(8) ~ 'Macro',
  seurat_clusters %in% c(9) ~ 'NK',
  seurat_clusters %in% c(10) ~ 'Theca',
  seurat_clusters %in% c(11) ~ 'Amh-high Gran',
  seurat_clusters %in% c(13,14) ~ 'Endo',
  seurat_clusters %in% c(15) ~ 'Luteal',
  seurat_clusters %in% c(16,19) ~ 'Epi',
  seurat_clusters %in% c(17) ~ 'DC',
  seurat_clusters %in% c(18) ~ 'Ery',
  seurat_clusters %in% c(21) ~ 'Neutro',
  seurat_clusters %in% c(24) ~ 'Mast'
))
sub_seurat$cell_type <- factor(sub_seurat$cell_type, levels=c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery'))
Idents(sub_seurat) <- 'cell_type'
saveRDS(sub_seurat, 'sub_seurat.rds')

cols <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D", "#9778AA","#0DA68D","#F75C51","#B7E3DB", "#BE6FEA")
names(cols) <- c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery')
umap_df <- as.data.frame(sub_seurat@reductions$umap@cell.embeddings)
umap_df$cell_type <- sub_seurat$cell_type
label_df <- aggregate(cbind(UMAP_1, UMAP_2) ~ cell_type, data = umap_df, FUN = median)
ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = cell_type)) +
  geom_point(size = 0.01) + scale_color_manual(values=cols) +
  geom_text(data = label_df, aes(label = cell_type), color = 'black', fontface = 'bold', size = 4) +
  labs(title = 'Major cell types in the ovary', x = 'UMAP_1', y = 'UMAP_2') + 
  theme_minimal() + theme(plot.title = element_text(hjust = 0.5, size = 16)) + theme(legend.text = element_text(size = 12, )) + theme(legend.title = element_blank()) +
  theme(
    panel.background = element_blank(),  # 确保背景为空白
    panel.grid.major = element_blank(),  # 移除主要网格线
    panel.grid.minor = element_blank(),  # 移除次要网格线
    axis.line = element_line(color = "black"),  # 显示坐标轴线
    axis.ticks = element_line(color = "black"),  # 显示坐标轴刻度
    axis.text = element_text(color = "black"),  # 显示坐标轴文本
    legend.position = "right"  # 设置图例位置
  ) + guides(color = guide_legend(override.aes = list(size = 4))) 
ggsave('figs/anno/umap1.pdf', width=6, height=5)

marker_list <- c('Amh','Kitl', 'Inhba','Bmpr2', 'Cemip','Ptgfr', 'Srd5a1','Aldh1a1', 'Krt18','Epcam', 'Col1a2','Dcn', 'Flt1','Pecam1', 'Trbc2','Cd3d', 'Cd79a','Ighm', 'Trdc','Cxcr6', 'Nkg7','Klrk1', 'Csf1r','C1qb', 'Cd74','Lsp1', 'S100a8','Clec4d', 'Ms4a2','Cma1', 'Hba-a2','Alas2')
dotplot_data <- DotPlot(sub_seurat, features = marker_list, group.by = "cell_type")$data
ggplot(dotplot_data, aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(paste0('figs/anno/markers.pdf'), width = 6, height = 6)

sub_seurat@meta.data <- sub_seurat@meta.data %>% mutate(group=case_when(orig.ident=='Y' ~ 'PBS->Young', orig.ident=='O' ~ 'PBS->Aged', TRUE ~ 'Umbilical sEV->Aged')) 
sub_seurat$group <- factor(sub_seurat$group, levels=c('PBS->Young','PBS->Aged','Umbilical sEV->Aged'))
saveRDS(sub_seurat, 'sub_seurat.rds')
cols <- c('royalblue1', "darkgray", "indianred1")
DimPlot(sub_seurat, split.by='group', group.by='group', cols=cols, pt.size=0.01) + labs(title='')
ggsave('figs/anno/umap_group.pdf', height=4.5, width=9)

celltype_num <- as.data.frame(table(sub_seurat$cell_type))
colnames(celltype_num) <- c('celltype', 'number')
celltype_num <- celltype_num[order(-celltype_num$number), ]
celltype_num$celltype <- factor(as.character(celltype_num$celltype), levels=as.character(celltype_num$celltype))
cols <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D", "#9778AA","#0DA68D","#F75C51","#B7E3DB", "#BE6FEA")
names(cols) <- c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery')
ggplot(celltype_num, aes(x=number, y=celltype, fill=celltype)) + geom_col(width=0.8) + scale_fill_manual(values=cols) +
  theme_classic() + labs(x='Cell number', y='') + theme(legend.position='none') + scale_x_continuous(breaks=seq(0,7000,1000))
ggsave('figs/anno/celltype_num.pdf', width=4, height=3)