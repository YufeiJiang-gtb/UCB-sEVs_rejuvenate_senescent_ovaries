library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler)
sub_seurat <- readRDS('sub_seurat.rds')

celltypeDEG <- data.frame()
Idents(sub_seurat) <- 'group'
for (ct in unique(sub_seurat$cell_type)) {
  print(ct)
  sub <- subset(sub_seurat, cell_type==ct)
  print('Y vs. O')
  df <- FindMarkers(sub, ident.1 = 'PBS->Young', ident.2 = 'PBS->Aged', log)
  df <- df %>% rownames_to_column('gene') %>% mutate(celltype=ct, pair='Y/A')
  celltypeDEG <- rbind(celltypeDEG, df)
  print('U vs. O')
  df <- FindMarkers(sub, ident.1 = 'Umbilical sEV->Aged', ident.2 = 'PBS->Aged')
  df <- df %>% rownames_to_column('gene') %>% mutate(celltype=ct, pair='U/A')
  celltypeDEG <- rbind(celltypeDEG, df) 
  write.csv(celltypeDEG, 'DEG/celltypeDEG.csv', row.names=F)
}

celltypeDEG <- read.csv('DEG/celltypeDEG.csv')
rescuedDEG <- data.frame()
for (ct in unique(celltypeDEG$celltype)) {
  YAup <- (celltypeDEG %>% filter(celltype==ct & pair=='Y/A' & avg_log2FC>0.1 & p_val_adj<0.05))$gene
  UAup <- (celltypeDEG %>% filter(celltype==ct & pair=='U/A' & avg_log2FC>0.1 & p_val_adj<0.05))$gene
  YAdown <- (celltypeDEG %>% filter(celltype==ct & pair=='Y/A' & avg_log2FC<(-0.1) & p_val_adj<0.05))$gene
  UAdown <- (celltypeDEG %>% filter(celltype==ct & pair=='U/A' & avg_log2FC<(-0.1) & p_val_adj<0.05))$gene
  up <- intersect(YAup, UAup)
  down <- intersect(YAdown, UAdown)
  UP <- data.frame(celltype=rep(ct, length(up)), direction=rep('up', length(up)), gene=up)
  DOWN <- data.frame(celltype=rep(ct, length(down)), direction=rep('down', length(down)), gene=down)
  rescuedDEG<- rbind(rescuedDEG, UP, DOWN)
  print(paste0(ct, ':', ' up', length(up), ' down', length(down)))
}

# GO
GO <- data.frame()
for (ct in unique(rescuedDEG$celltype)){
  up <- (rescuedDEG %>% filter(celltype==ct & direction=='up'))$gene
  down <- (rescuedDEG %>% filter(celltype==ct & direction=='down'))$gene
  if (length(up)>0) {
    up_entr <- mapIds(org.Mm.eg.db, keys = up, column = "ENTREZID", keytype = "SYMBOL")
    GO_up <- enrichGO(unlist(up_entr[!is.na(up_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    GO_up <- as.data.frame(GO_up) %>% mutate(celltype = ct, direction='up')
  } else {GO_up <- data.frame()}
  if (length(down)>0) {
    down_entr <- mapIds(org.Mm.eg.db, keys = down, column = "ENTREZID", keytype = "SYMBOL")
    GO_down <- enrichGO(unlist(down_entr[!is.na(down_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    GO_down <- as.data.frame(GO_down) %>% mutate(celltype = ct, direction='down')
  } else {GO_down <- data.frame()}
  GO <- rbind(GO, GO_up, GO_down)
}
GO <- GO %>% mutate(direction1=ifelse(direction=='up', 'Y>A & U>A', 'Y<A & U<A'))
write.csv(GO, 'DEG/GO.csv', row.names=F)
GO <- read.csv('DEG/GO.csv')

# 颗粒细胞的GO
Igran_up <- (rescuedDEG %>% filter(celltype=='Inhba-high Gran' & direction=='up'))$gene
Igran_down <- (rescuedDEG %>% filter(celltype=='Inhba-high Gran' & direction=='down'))$gene
up_entr <- mapIds(org.Mm.eg.db, keys = Igran_up, column = "ENTREZID", keytype = "SYMBOL")
GO_up <- enrichGO(unlist(up_entr[!is.na(up_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = T)
GO_up <- as.data.frame(GO_up) %>% mutate(celltype = 'Granulosa', direction='up')
down_entr <- mapIds(org.Mm.eg.db, keys = Gran_down, column = "ENTREZID", keytype = "SYMBOL")
GO_down <- enrichGO(unlist(down_entr[!is.na(down_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GO_down <- as.data.frame(GO_down) %>% mutate(celltype = 'Granulosa', direction='down')
GranGO <- rbind(GO_up, GO_down)
write.csv(GranGO, 'DEG/GranGO.csv', row.names=F)
GranGO <- read.csv('DEG/GranGO.csv')

# 免疫细胞GO(先看关注的种类)
immune_cells <- c('B','ILT','DC','Mast')
up_genes <- unique((rescuedDEG %>% filter(celltype %in% immune_cells & direction=='up'))$gene)
up_entr <- mapIds(org.Mm.eg.db, keys = up_genes, column = "ENTREZID", keytype = "SYMBOL")
GO_up <- enrichGO(unlist(up_entr[!is.na(up_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GO_up <- as.data.frame(GO_up) %>% mutate(celltype = 'immune', direction='up')
down_genes <- unique((rescuedDEG %>% filter(celltype %in% immune_cells & direction=='down'))$gene)
down_entr <- mapIds(org.Mm.eg.db, keys = down_genes, column = "ENTREZID", keytype = "SYMBOL")
GO_down <- enrichGO(unlist(down_entr[!is.na(down_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GO_down <- as.data.frame(GO_down) %>% mutate(celltype = 'immune', direction='down')
ImmuneGO <- rbind(GO_up, GO_down)
go_by_cluster <- rbind(GranGO, ImmuneGO)

# Endo + Ery
up_genes <- unique((rescuedDEG %>% filter(celltype %in% c('Endo','Ery') & direction=='up'))$gene)
up_entr <- mapIds(org.Mm.eg.db, keys = up_genes, column = "ENTREZID", keytype = "SYMBOL")
GO_up <- enrichGO(unlist(up_entr[!is.na(up_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GO_up <- as.data.frame(GO_up) %>% mutate(celltype = 'Endo+Ery', direction='up')
down_genes <- unique((rescuedDEG %>% filter(celltype %in% c('Endo','Ery') & direction=='down'))$gene)
down_entr <- mapIds(org.Mm.eg.db, keys = down_genes, column = "ENTREZID", keytype = "SYMBOL")
GO_down <- enrichGO(unlist(down_entr[!is.na(down_entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GO_down <- as.data.frame(GO_down) %>% mutate(celltype = 'Endo+Ery', direction='down')
EEGO <- rbind(GO_up, GO_down)
go_by_cluster <- rbind(go_by_cluster, EEGO)

gosub <- GO %>% filter(celltype %in% c('Fibro')) %>% select(-direction1)
go_by_cluster <- rbind(go_by_cluster, gosub)
write.csv(go_by_cluster, 'DEG/go_by_cluster.csv', row.names=F)
go_by_cluster <- read.csv('DEG/go_by_cluster.csv')

# 去掉同一细胞类型中双向的条目
go_filtered <- data.frame()
for (ct in unique(go_by_cluster$celltype)) {
  subgo <- go_by_cluster %>% filter(p.adjust<0.05 & celltype==ct)
  dup <- subgo %>% group_by(Description) %>% summarise(count=n(), .groups='drop')
  dup_terms <- dup$Description[dup$count==2]
  subgo <- subgo %>% filter(!(Description %in% dup_terms))
  go_filtered <- rbind(go_filtered, subgo)
} 
write.csv(go_filtered, 'DEG/go_filtered_4clusters.csv', row.names=F)

go_filtered <- read.csv('DEG/go_filtered_4clusters.csv')
library(RColorBrewer)
Gran_up <- unique(c('chromatin remodeling','RNA splicing','histone modification','RNA catabolic process','positive regulation of translation','regulation of mRNA stability','protein polyubiquitination','DNA-templated transcription initiation','regulation of RNA splicing','mitochondrial gene expression'))
Gran_down <-  unique(c('fatty acid catabolic process','glutathione metabolic process','intrinsic apoptotic signaling pathway','positive regulation of apoptotic signaling pathway','response to endoplasmic reticulum stress','steroid biosynthetic process','response to oxidative stress','steroid metabolic process'))
Fib_up <- unique(c('hydrogen peroxide catabolic process','regulation of actin filament-based movement','regulation of gap junction assembly','cell adhesion molecule production','regulation of endocrine process','positive regulation of mRNA processing','peptide transport','cellular response to glucose stimulus','regulation of peptide hormone secretion','positive regulation of mRNA processing','negative regulation of MAPK cascade'))
Fib_down <- unique(c('connective tissue development','glycoprotein metabolic process','chemotaxis','regulation of apoptotic signaling pathway','extracellular matrix organization','wound healing','regulation of cellular response to growth factor stimulus','protein localization to cell periphery'))

lollipop_plot <- function(terms_up, terms_down, GOdf, cell_type, celltype_name) {
  sub <- subset(GOdf, ((Description %in% terms_up & direction=='up') | (Description %in% terms_down & direction=='down')) & celltype==cell_type)
  sub$logp <- -log10(sub$pvalue)
  sub <- sub %>% mutate(generatio = Count / as.numeric(str_split(GeneRatio, '/')[[1]][2]))
  sub <- sub %>% mutate(p_to_plot=ifelse(direction=='up', -logp, logp))
  sub <- sub %>% arrange(p_to_plot)
  sub$Description <- factor(sub$Description, levels=unique(sub$Description))
  ggplot() + 
    geom_segment(
      data = sub,
      aes(x=0, xend=p_to_plot, y=Description, yend=Description),
      color = "#E0D1B4", linewidth = 1
    ) +
    geom_point(data=sub, mapping=aes(x=p_to_plot, y=Description, color=logp, size=Count)) + scale_color_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) +
    #scale_x_continuous(limits=c(-11.5, 5.1)) +
    labs(x = "-log10(p.adjust)", y = "", title = paste0("Enriched GO terms of rescued DEGs from ", celltype_name), color='-log10(p.adjust)', size='Gene count') +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5))
}

lollipop_plot(Gran_up, Gran_down, go_filtered, 'Granulosa', 'Inhba-high Gran')
ggsave('DEG/GOfigs_4clusters/Gran.pdf', width=8, height=5)
lollipop_plot(Fib_up, Fib_down, go_filtered, 'Fibro', 'Fibro')
ggsave('DEG/GOfigs_4clusters/Fibro.pdf',width=8, height=5)

#### 4个簇的随机抓取
down_genes <- unique((rescuedDEG %>% filter(celltype %in% c('Inhba-high Gran') & direction=='down'))$gene)
down_genes <- data.frame(down_genes=down_genes)
write.csv(down_genes, 'miRNA/4clusters_up_down/Gran_down.csv', row.names=F)

down_genes <- unique((rescuedDEG %>% filter(celltype %in% c('Fibro') & direction=='down'))$gene)
down_genes <- data.frame(down_genes=down_genes)
write.csv(down_genes, 'miRNA/4clusters_up_down/Fibro_down.csv', row.names=F)

down_genes <- unique((rescuedDEG %>% filter(celltype %in% c('ILT','T') & direction=='down'))$gene)
down_genes <- data.frame(down_genes=down_genes)
write.csv(down_genes, 'miRNA/4clusters_up_down/T_down.csv', row.names=F)