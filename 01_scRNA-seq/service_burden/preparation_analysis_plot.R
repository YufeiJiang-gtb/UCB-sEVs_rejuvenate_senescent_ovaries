library(Seurat)
library(SCopeLoomR)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(patchwork)

sub_seurat <- readRDS('sub_seurat.rds')
meta <- sub_seurat@meta.data[, c('orig.ident','group','cell_type')]
write.csv(meta, 'miRNA/mirsun/meta.csv', quote=F)
expr_mat <- LayerData(sub_seurat, assay= "RNA", layer = 'counts')
build_loom('miRNA/mirsun/sub_seurat.loom', dgem = expr_mat)

#############################################################
celltypedf <- read.csv('H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/00_MAIN_tissue_projection_summary.csv') %>%
  mutate(score = axial_rejuvenation_RA * Q_recovery_cos_AgedToIntervention_vs_AgedToYoung) 
celltypedf <- celltypedf %>% arrange(desc(axial_rejuvenation_RA))
celltypedf$tissue <- factor(celltypedf$tissue, levels=celltypedf$tissue)
cols <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D", "#9778AA","#0DA68D","#F75C51","#B7E3DB", "#BE6FEA")
names(cols) <- c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery')
ggplot(celltypedf, aes(x=tissue, y=axial_rejuvenation_RA, fill=tissue)) + geom_col(width=0.8) + scale_fill_manual(values=cols) + geom_hline(yintercept = 0, color = "black", linewidth = 0.6, linetype='dashed') +
  labs(x='', y='Axial rejuvenation rate') + scale_y_continuous(breaks=seq(-0.5,1.25,0.25), limits=c(-0.6,1.30)) +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + theme(legend.position = "none")
ggsave('H4/celltype/figs/recovery_ratio.pdf', height=3, width=3.5)

celltypedf <- celltypedf %>% arrange(desc(Q_recovery_cos_AgedToIntervention_vs_AgedToYoung))
celltypedf$tissue <- factor(celltypedf$tissue, levels=celltypedf$tissue)
cols <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D", "#9778AA","#0DA68D","#F75C51","#B7E3DB", "#BE6FEA")
names(cols) <- c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery')
ggplot(celltypedf, aes(x=tissue, y=Q_recovery_cos_AgedToIntervention_vs_AgedToYoung, fill=tissue)) + geom_col(width=0.8) + scale_fill_manual(values=cols) + geom_hline(yintercept = 0, color = "black", linewidth = 0.6, linetype='dashed') +
  labs(x='', y='Cosθ') + scale_y_continuous(breaks=seq(-0.25,1,0.25), limits=c(-0.25,1)) + 
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + theme(legend.position = "none")
ggsave('H4/celltype/figs/recovery_ratio_cosine.pdf', height=3, width=3.5)

celltypedf <- celltypedf %>% arrange(desc(score))
celltypedf$tissue <- factor(celltypedf$tissue, levels=celltypedf$tissue)
cols <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D", "#9778AA","#0DA68D","#F75C51","#B7E3DB", "#BE6FEA")
names(cols) <- c('Amh-high Gran','Inhba-high Gran','Luteal','Theca','Epi','Fibro','Endo','T','B','ILT','NK','Macro','DC','Neutro','Mast','Ery')
celltypedf1 <- celltypedf %>% filter(!(tissue %in% c('ILT','Theca','T')))
ggplot(celltypedf1, aes(x=tissue, y=score, fill=tissue)) + geom_col(width=0.8) + scale_fill_manual(values=cols) +
  labs(x='', y='Axial rejuvenation rate * Cosθ') + scale_y_continuous(expand=expansion(mult=c(0,0))) +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + theme(legend.position = "none")
ggsave('H4/celltype/figs/recovery_ratio_score.pdf', height=2.5, width=3.5)

# 9.2
library(RColorBrewer)
service_recover <- read.csv('H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/Inhba-high_Gran/gene_rescue_service_genes_FULL.csv') %>% filter(reversed_by_intervention=='True')
Ovary <- readRDS('../sub_seurat.rds')
service_genes <- service_recover$gene
seurat <- subset(Ovary, cell_type=='Inhba-high Gran')
meta_data <- seurat@meta.data
expr_data <- as.matrix(GetAssayData(seurat, layer = "data")[service_genes, ])
plot_df <- as.data.frame(t(expr_data))
plot_df$cell <- rownames(plot_df)
plot_df$group <- meta_data$group
# 转换为长格式
plot_long <- plot_df %>% pivot_longer(cols = all_of(service_genes), names_to = "gene", values_to = "expression")
plot_long$gene <- factor(plot_long$gene, levels=rev(unique(plot_long$gene)))
plot_long_avg <- plot_long %>% group_by(group,gene) %>% summarise(expression=mean(expression), .groups='drop')
plot_long_avg_scaled <- plot_long_avg %>% group_by(gene) %>% mutate(expression = scale(expression)[, 1]) %>% ungroup()
ggplot(plot_long_avg_scaled, aes(x = group, y = gene, fill = expression)) +
  geom_tile() + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) +  
  labs(x='',y='Rescued typical functional genes',title='Inhba+ Gran',fill='Scaled\nexpression') +
  theme_minimal() + theme(axis.ticks=element_blank(), axis.ticks.y=element_blank(), axis.text.x=element_text(angle=45, vjust=1, hjust=1), panel.grid = element_blank(), # 去掉网格线（可选）
    panel.border = element_blank())
ggsave('H4/celltype/figs/Gran_service_genes_heatmap.pdf', width=2.8, height=3.5)

service_recover <- read.csv('H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/Fibro/gene_rescue_service_genes_FULL.csv') %>% filter(reversed_by_intervention=='True')
service_genes <- c('Tagln','Myh11','Adamts5','Adamts1','Col18a1','Timp3','Fn1','Pdgfrb','Serpine2','Col4a2')
seurat <- subset(Ovary, cell_type=='Fibro')
meta_data <- seurat@meta.data
expr_data <- as.matrix(GetAssayData(seurat, layer = "data")[service_genes, ])
plot_df <- as.data.frame(t(expr_data))
plot_df$cell <- rownames(plot_df)
plot_df$group <- meta_data$group
# 转换为长格式
plot_long <- plot_df %>% pivot_longer(cols = all_of(service_genes), names_to = "gene", values_to = "expression")
plot_long$gene <- factor(plot_long$gene, levels=rev(unique(plot_long$gene)))
plot_long_avg <- plot_long %>% group_by(group,gene) %>% summarise(expression=mean(expression), .groups='drop')
plot_long_avg_scaled <- plot_long_avg %>% group_by(gene) %>% mutate(expression = scale(expression)[, 1]) %>% ungroup()
ggplot(plot_long_avg_scaled, aes(x = group, y = gene, fill = expression)) +
  geom_tile() + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) +  
  labs(x='',y='Rescued typical functional genes',title='Fibro',fill='Scaled\nexpression') +
  theme_minimal() + theme(axis.ticks=element_blank(), axis.ticks.y=element_blank(), axis.text.x=element_text(angle=45, vjust=1, hjust=1), panel.grid = element_blank(), # 去掉网格线（可选）
    panel.border = element_blank())
ggsave('H4/celltype/figs/Fibro_service_genes_heatmap.pdf', width=2.8, height=3.5)

# burden genes
service_genes <- c('Trp53','Prdx1','Txn1','Mdm2','Sod1','Sqstm1','Cdkn1a','Akt1','Eef1e1','Insr')
seurat <- subset(Ovary, cell_type=='Inhba-high Gran')
meta_data <- seurat@meta.data
expr_data <- as.matrix(GetAssayData(seurat, layer = "data")[service_genes, ])
plot_df <- as.data.frame(t(expr_data))
plot_df$cell <- rownames(plot_df)
plot_df$group <- meta_data$group
# 转换为长格式
plot_long <- plot_df %>% pivot_longer(cols = all_of(service_genes), names_to = "gene", values_to = "expression")
plot_long$gene <- factor(plot_long$gene, levels=rev(unique(plot_long$gene)))
plot_long_avg <- plot_long %>% group_by(group,gene) %>% summarise(expression=mean(expression), .groups='drop')
plot_long_avg_scaled <- plot_long_avg %>% group_by(gene) %>% mutate(expression = scale(expression)[, 1]) %>% ungroup()
ggplot(plot_long_avg_scaled, aes(x = group, y = gene, fill = expression)) +
  geom_tile() + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) +  
  labs(x='',y='Part of reversed burden genes\n(related to GO terms)',title='Inhba+ Gran',fill='Scaled\nexpression') +
  theme_minimal() + theme(axis.ticks=element_blank(), axis.ticks.y=element_blank(), axis.text.x=element_text(angle=45, vjust=1, hjust=1), panel.grid = element_blank(), # 去掉网格线（可选）
    panel.border = element_blank())
ggsave('H4/celltype/figs/Gran_burden_genes_heatmap.pdf', width=2.8, height=3.5)

service_genes <- c('Egr1','Mif','Nfkb1','Prdx1','Foxo1','Txn1','Sod1','Icam1','Ccl2','Nfkbia')
seurat <- subset(Ovary, cell_type=='Fibro')
meta_data <- seurat@meta.data
expr_data <- as.matrix(GetAssayData(seurat, layer = "data")[service_genes, ])
plot_df <- as.data.frame(t(expr_data))
plot_df$cell <- rownames(plot_df)
plot_df$group <- meta_data$group
# 转换为长格式
plot_long <- plot_df %>% pivot_longer(cols = all_of(service_genes), names_to = "gene", values_to = "expression")
plot_long$gene <- factor(plot_long$gene, levels=rev(unique(plot_long$gene)))
plot_long_avg <- plot_long %>% group_by(group,gene) %>% summarise(expression=mean(expression), .groups='drop')
plot_long_avg_scaled <- plot_long_avg %>% group_by(gene) %>% mutate(expression = scale(expression)[, 1]) %>% ungroup()
ggplot(plot_long_avg_scaled, aes(x = group, y = gene, fill = expression)) +
  geom_tile() + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) +  
  labs(x='',y='Part of reversed burden genes\n(related to GO terms)',title='Fibro',fill='Scaled\nexpression') +
  theme_minimal() + theme(axis.ticks=element_blank(), axis.ticks.y=element_blank(), axis.text.x=element_text(angle=45, vjust=1, hjust=1), panel.grid = element_blank(), # 去掉网格线（可选）
    panel.border = element_blank())
ggsave('H4/celltype/figs/Fibro_burden_genes_heatmap.pdf', width=2.8, height=3.5)

# 比较service/burden中被rescue和没被rescue的比例
ct <- 'Fibro'
diff_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/2celltype_diff_table/', ct, '.csv'))
service_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/',ct,'/gene_rescue_service_genes_FULL.csv'))
burden_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/',ct,'/gene_rescue_burden_genes_FULL.csv'))
a <- nrow(service_table %>% filter(reversed_by_intervention=='True'))
b <- nrow(service_table %>% filter(reversed_by_intervention=='False'))
c <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged>0)) - a
d <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged<=0)) - b
fisher.test(matrix(c(a,b,c,d), nrow=2)) #3.04e-08
a <- nrow(burden_table %>% filter(reversed_by_intervention=='True'))
b <- nrow(burden_table %>% filter(reversed_by_intervention=='False'))
c <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged<0)) - a
d <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged>=0)) - b
fisher.test(matrix(c(a,b,c,d), nrow=2)) #0.0007418

ct <- 'Inhba-high_Gran'
diff_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/2celltype_diff_table/', ct, '.csv'))
service_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/',ct,'/gene_rescue_service_genes_FULL.csv'))
burden_table <- read.csv(paste0('~/single_cell/qdx/miRNA/H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed/',ct,'/gene_rescue_burden_genes_FULL.csv'))
a <- nrow(service_table %>% filter(reversed_by_intervention=='True'))
b <- nrow(service_table %>% filter(reversed_by_intervention=='False'))
c <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged>0)) - a
d <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged<=0)) - b
fisher.test(matrix(c(a,b,c,d), nrow=2)) #0.04352
a <- nrow(burden_table %>% filter(reversed_by_intervention=='True'))
b <- nrow(burden_table %>% filter(reversed_by_intervention=='False'))
c <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged<0)) - a
d <- nrow(diff_table %>% filter(intervention_delta_Intervention_minus_Aged>=0)) - b
fisher.test(matrix(c(a,b,c,d), nrow=2)) #0.007231