library(monocle)
source('monocle/fix_monocle_plot.R')
library(dplyr)
library(viridis)

gene.expr<- read.csv("monocle/Diffanalysis(fc1.5&p0.05)_Clusterannoatation1.csv")
row.names(gene.expr) <- gene.expr$Protein.ISOID
ageing_gene_expr <-gene.expr[,28:43]
meta_data <- data.frame(colnames(ageing_gene_expr))
colnames(meta_data) <- c("sample")

meta_data$class <- sub("_.*", "", meta_data$sample)  
rownames(meta_data) <- meta_data$sample
meta_data$class<- replace(meta_data$class, meta_data$class == "Old", "PBS->Middle")
meta_data$class<- replace(meta_data$class, meta_data$class == "Exosome", "Umbilical sEV->Aged")
meta_data$class<- replace(meta_data$class, meta_data$class == "Young", "PBS->Young")

pd <- new("AnnotatedDataFrame", data=meta_data)
gene_ann <- data.frame(gene_short_name = gene.expr$SYMBOL, row.names = row.names(ageing_gene_expr))
fd <- new("AnnotatedDataFrame", data=gene_ann)
cds <- newCellDataSet(as.matrix(ageing_gene_expr), phenoData = pd, featureData =fd, expressionFamily = gaussianff())

ordering_genes <- (gene.expr %>% filter(Diff=='YES'))$Protein.ISOID
cds <- setOrderingFilter(cds, ordering_genes)
# 3. 降维与轨迹推断
cds <- reduceDimension(cds, 
                       max_components = 2,
                       reduction_method = "DDRTree",
                       norm_method = "none")  # 已归一化，不再处理

plot_cell_trajectory(cds, color_by = "State")
cds <- orderCells(cds, root_state = 1)
plot_cell_trajectory(cds, color_by = "Pseudotime") + scale_colour_viridis()
ggsave('monocle/figs/pseudotime.pdf', height=2.5, width=3)
plot_cell_trajectory(cds, color_by = "class") + scale_color_manual(values=c("Umbilical sEV->Aged"="indianred1","PBS->Young"="royalblue1","PBS->Middle"="darkgray"))
ggsave('monocle/figs/group_monocle.pdf', height=2.5, width=3)

pt_df <- data.frame(
  sample = rownames(pData(cds)),
  pseudotime = pData(cds)$Pseudotime, group=pData(cds)$class
)
pt_df$group <- factor(pt_df$group, levels=c('PBS->Young','PBS->Middle','Umbilical sEV->Aged'))
write.csv(pt_df, 'monocle/pt_df.csv', row.names=F)
pt_df <- pt_df %>% arrange(pseudotime)
pt_df$sample <- factor(pt_df$sample, levels=pt_df$sample)
ggplot(pt_df, aes(x=sample, y=pseudotime, fill=group)) + geom_col(width=0.8) + scale_fill_manual(values=c("PBS->Young"="royalblue1","PBS->Middle"="darkgray","Umbilical sEV->Aged"="indianred1")) +
  labs(x='', y='Pseudotime', fill='Group') + theme_classic() + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank())
ggsave('monocle/figs/pseudotime_bar.pdf', height=2, width=5)

saveRDS(cds, 'monocle/cds.rds')

# conda activate Seurat
library(ggpubr)
pt_df <- read.csv('monocle/pt_df.csv')
pt_df$group <- factor(pt_df$group, levels=c('PBS->Young','PBS->Middle','Umbilical sEV->Aged'))
ggplot(pt_df, aes(x = group, y = pseudotime, fill = group)) +
  # 柱状图：均值
  stat_summary(fun = mean, geom = "bar", width = 0.7) +
  # 误差棒：均值 ± 标准误 (SEM)
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, linewidth = 0.4) +
  # 数据点：抖动显示
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.5, color = "black") +
  scale_fill_manual(values = c("PBS->Young"="royalblue1","PBS->Middle"="darkgray","Umbilical sEV->Aged"="indianred1")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Pseudotime") + theme_classic() + theme(legend.position = "none") + theme(axis.text.x=element_text(angle=45, vjust=1, hjust=1))
ggsave('monocle/figs/error_bar.pdf', width=2, height=3)

# 1. 单因素方差分析
fit <- aov(pseudotime ~ group, data = pt_df)
summary(fit)
#             Df Sum Sq Mean Sq F value   Pr(>F)    
# group        2 273.51   136.8   91.41 2.21e-08 ***
# Residuals   13  19.45     1.5
# 2. Tukey 多重比较（p adj 列已校正）
tukey_res <- TukeyHSD(fit)
#                                      diff       lwr       upr     p adj
# PBS->Middle-PBS->Young          10.347889  8.305315 12.390463 0.0000000
# Umbilical sEV->Aged-PBS->Young   6.419061  4.463445  8.374676 0.0000026
# Umbilical sEV->Aged-PBS->Middle -3.928828 -5.884444 -1.973213 0.0003907