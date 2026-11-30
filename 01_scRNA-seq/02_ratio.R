library(Seurat)
library(tidyverse)
library(ggplot2)
library(dplyr)

sub_seurat <- readRDS('sub_seurat.rds')
UsEV <- subset(sub_seurat, orig.ident == "9_17E")
Aged <- subset(sub_seurat, orig.ident == "O")
Young <- subset(sub_seurat, orig.ident == "Y")
Idents(UsEV) <- 'cell_type'
Idents(Aged) <- 'cell_type'
Idents(Young) <- 'cell_type'

cell_ratio <- data.frame(Young = table(Idents(Young)) / ncol(Young),
                        Aged = table(Idents(Aged)) / ncol(Aged), 
                        UsEV = table(Idents(UsEV)) / ncol(UsEV)) %>% select(1,2,4,6)
colnames(cell_ratio) <- c('celltype',"Young", 'Aged', 'UsEV')
cell_ratio <- cell_ratio %>% mutate(AYFC=log2(Young/Aged), UAFC=log2(UsEV/Aged))
cell_ratio <- cell_ratio %>% mutate(Young_scaled=Young/(Young+Aged+UsEV), Aged_scaled=Aged/(Young+Aged+UsEV), UsEV_scaled=UsEV/(Young+Aged+UsEV))
# cell_ratio <- cell_ratio %>% arrange(desc(Young_scaled+UsEV_scaled))
long <- cell_ratio %>% pivot_longer(c(Young_scaled,Aged_scaled,UsEV_scaled), names_to='group', values_to='prop_scaled')
long <- long %>% pivot_longer(c(Young,Aged,UsEV), names_to='group1', values_to='prop')
long <- long %>% filter((group=='Young_scaled' & group1=='Young') | (group=='Aged_scaled' & group1=='Aged') | ((group=='UsEV_scaled' & group1=='UsEV')))
long$label <- paste0(round(long$prop*100, 1), '%')

group_col <- list('Young' = "royalblue1", 'Aged' = "darkgray", 'UsEV' = "indianred1")
long$celltype <- factor(long$celltype, levels = rev(c('Luteal','Amh-high Gran','Inhba-high Gran','Endo','Ery', 'DC','Fibro','B','ILT','Mast', 'Theca','Neutro','NK','Macro','Epi','T')))
long$group1 <- factor(long$group1, levels=c('UsEV','Aged','Young'))
ggplot(long, aes(x=prop_scaled, y=celltype)) + geom_col(width=0.7, aes(fill=group1)) + scale_fill_manual(values=group_col) +
  geom_text(aes(x=1-prop_scaled, label=label)) + labs(x='Scaled percentage',y='', fill='Group') + theme_classic() 
ggsave('figs/ratio/ratio_bar.pdf', height=4.5, width=4)


sub_seurat <- readRDS('sub_seurat.rds')

metaAY <- sub_seurat@meta.data %>% filter(group %in% c("PBS->Young", "PBS->Aged")) %>% mutate(group=as.character(group))
metaEA <- sub_seurat@meta.data %>% filter(group %in% c("Umbilical sEV->Aged", "PBS->Aged")) %>% mutate(group=as.character(group))
tab <- table(metaAY$group, metaAY$cell_type)
fisher_test_results <- data.frame()
for (ct in c('Luteal','Amh-high Gran','Inhba-high Gran','Endo','Ery','DC','Fibro','B','ILT','Mast','Theca','Neutro','NK','Macro','Epi','T')) {
  sub_tab <- cbind(tab[, ct], rowSums(tab) - tab[, ct])
  p <- fisher.test(sub_tab)$p.value
  fisher_test_results <- rbind(fisher_test_results, data.frame(celltype=ct, pair='AY', pvalue=p))
}
tab <- table(metaEA$group, metaEA$cell_type)
for (ct in c('Luteal','Amh-high Gran','Inhba-high Gran','Endo','Ery','DC','Fibro','B','ILT','Mast','Theca','Neutro','NK','Macro','Epi','T')) {
  sub_tab <- cbind(tab[, ct], rowSums(tab) - tab[, ct])
  p <- fisher.test(sub_tab)$p.value
  fisher_test_results <- rbind(fisher_test_results, data.frame(celltype=ct, pair='EA', pvalue=p))
}
fisher_test_results$padj <- p.adjust(fisher_test_results$pvalue, method='BH')
write.csv(fisher_test_results, 'fisher_test_results.csv', row.names=F)

meta <- sub_seurat@meta.data
prop <- prop.table(table(meta$cell_type, meta$group), margin=2)
prop_long <- as.data.frame(prop) 
colnames(prop_long) <- c('celltype','group','prop')
prop_long <- prop_long %>% filter(celltype %in% c('Luteal','Amh-high Gran','Inhba-high Gran','Endo','Ery','DC','Fibro','B','ILT','Mast','Theca','Neutro','NK','Macro','Epi','T'))
prop_long$celltype <- factor(prop_long$celltype, levels=c('Luteal','Amh-high Gran','Inhba-high Gran','Endo','Ery','DC','Fibro','B','ILT','Mast','Theca','Neutro','NK','Macro','Epi','T'))
ggplot(prop_long, aes(x=celltype, y=prop, fill=group)) + geom_col(position = position_dodge(width = 0.9), width = 0.8) + scale_fill_manual(values=c("PBS->Young"="royalblue1","PBS->Aged"="darkgray","Umbilical sEV->Aged"="indianred1")) +
  labs(x='', y='Proportion', fill='Group') + theme_classic() + theme(axis.text.x=element_text(angle=45, hjust=1, vjust=1))
ggsave('prop_test_bar.pdf', height=2, width=10)

# 生成细胞数量、比例表格
meta <- sub_seurat@meta.data
groups <- c('PBS->Young', 'PBS->Aged', 'Umbilical sEV->Aged')
count_tab <- table(meta$cell_type, meta$group)
count_df  <- as.data.frame.matrix(count_tab)
count_df <- count_df[, groups]
colnames(count_df) <- paste0(colnames(count_df), '_number')
prop_df <- sweep(count_df, 2, colSums(count_df), "/")
colnames(prop_df) <- paste0(groups, '_proportion')
celltype_number_proportion <- cbind(count_df, prop_df)
write.csv(celltype_number_proportion, 'celltype_number_proportion.csv')