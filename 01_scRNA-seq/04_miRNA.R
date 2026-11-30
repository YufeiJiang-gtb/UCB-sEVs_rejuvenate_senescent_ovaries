library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(AnnotationDbi)
library(org.Mm.eg.db)
########################################### 随机抓取
targetdf <- read.csv('miRNA/targetdf.csv')

counts <- read.csv('miRNA/4clusters_up_down/Gran_down_count.csv')
# 准备数据
dens <- density(counts$X0 *100)
df_dens <- data.frame(x = dens$x, y = dens$y)
# 2. 生成高密度渐变网格（核心步骤）
n_gradient <- 500  # 渐变层数，越大越平滑
df_grad <- df_dens %>%
  slice(rep(1:n(), each = n_gradient)) %>%
  group_by(x) %>%
  mutate(
    y_pos = seq(0, y[1], length.out = n_gradient),
    fill_val = y[1]  # 按密度值上色
  ) %>%
  ungroup()
# 3. 绘图：真正高度方向渐变 + viridis + 图例
ggplot(df_grad, aes(x=x)) +
  # 渐变填充层
  geom_tile(
    aes(y = y_pos, height = 1/n_gradient, fill = fill_val),
    width = diff(df_dens$x)[1],
    color = NA
  ) +
  # 黑色 KDE 轮廓线
  geom_line(data = df_dens, aes(y=y), linewidth=0.65, color="black") +
  scale_fill_gradientn(
    colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500),
    name = "Density" # 图例名称
  ) +
  # 样式
  labs(
    x = "% differentially expression genes",
    y = "Density", title='Downregulated Rescued DEGs from Inhba-high Granulosa'
  ) +
  theme_classic() +
  ylim(0, max(df_dens$y)*1.05) +
  geom_vline(xintercept = 26.76, color = "red", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = 26.76, y = max(df_dens$y)*0.9, label = "26.76%",
           color = "red", size = 3, fontface = "bold", hjust = -0.1) 
ggsave('miRNA/4clusters_up_down/kde_Gran_down.pdf', height=2, width=6)

# 饼图
pie_data <- data.frame(category=c('Target (26.76%)', 'Not Target (73.24%)'), percent=c(26.76, 73.24))
ggplot(pie_data, aes(x="", y=percent, fill=category)) +
  geom_bar(stat="identity", width=1, color=NA) + #绘制柱状图
  coord_polar("y", start=0) + #设置环形
  theme_void() + 
  scale_fill_manual(values = c("Target (26.76%)" = "#FD9796", "Not Target (73.24%)" = "grey70")) #每个种类设置特定的颜色
ggsave('miRNA/4clusters_up_down/Gran_down_pie.pdf', width=3, height=2)


counts <- read.csv('miRNA/4clusters_up_down/Fibro_down_count.csv')
# 准备数据
dens <- density(counts$X0 *100)
df_dens <- data.frame(x = dens$x, y = dens$y)
# 2. 生成高密度渐变网格（核心步骤）
n_gradient <- 500  # 渐变层数，越大越平滑
df_grad <- df_dens %>%
  slice(rep(1:n(), each = n_gradient)) %>%
  group_by(x) %>%
  mutate(
    y_pos = seq(0, y[1], length.out = n_gradient),
    fill_val = y[1]  # 按密度值上色
  ) %>%
  ungroup()
# 3. 绘图：真正高度方向渐变 + viridis + 图例
ggplot(df_grad, aes(x=x)) +
  # 渐变填充层
  geom_tile(
    aes(y = y_pos, height = 1/n_gradient, fill = fill_val),
    width = diff(df_dens$x)[1],
    color = NA
  ) +
  # 黑色 KDE 轮廓线
  geom_line(data = df_dens, aes(y=y), linewidth=0.65, color="black") +
  scale_fill_gradientn(
    colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500),
    name = "Density" # 图例名称
  ) +
  # 样式
  labs(
    x = "% differentially expression genes",
    y = "Density", title='Downregulated Rescued DEGs from Fibroblasts'
  ) +
  theme_classic() +
  ylim(0, max(df_dens$y)*1.05) +
  geom_vline(xintercept = 29.84, color = "red", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = 29.84, y = max(df_dens$y)*0.9, label = "29.84%",
           color = "red", size = 3, fontface = "bold", hjust = -0.1) 
ggsave('miRNA/4clusters_up_down/kde_Fibro_down.pdf', height=2, width=6)

# 饼图
pie_data <- data.frame(category=c('Target (29.84%)', 'Not Target (70.16%)'), percent=c(29.84, 70.16))
ggplot(pie_data, aes(x="", y=percent, fill=category)) +
  geom_bar(stat="identity", width=1, color=NA) + #绘制柱状图
  coord_polar("y", start=0) + #设置环形
  theme_void() + 
  scale_fill_manual(values = c("Target (29.84%)" = "#FD9796", "Not Target (70.16%)" = "grey70")) #每个种类设置特定的颜色
ggsave('miRNA/4clusters_up_down/Fibro_down_pie.pdf', width=3, height=2)


counts <- read.csv('miRNA/4clusters_up_down/T_down_count.csv')
# 准备数据
dens <- density(counts$X0 *100)
df_dens <- data.frame(x = dens$x, y = dens$y)
# 2. 生成高密度渐变网格（核心步骤）
n_gradient <- 500  # 渐变层数，越大越平滑
df_grad <- df_dens %>%
  slice(rep(1:n(), each = n_gradient)) %>%
  group_by(x) %>%
  mutate(
    y_pos = seq(0, y[1], length.out = n_gradient),
    fill_val = y[1]  # 按密度值上色
  ) %>%
  ungroup()
# 3. 绘图：真正高度方向渐变 + viridis + 图例
ggplot(df_grad, aes(x=x)) +
  # 渐变填充层
  geom_tile(
    aes(y = y_pos, height = 1/n_gradient, fill = fill_val),
    width = diff(df_dens$x)[1],
    color = NA
  ) +
  # 黑色 KDE 轮廓线
  geom_line(data = df_dens, aes(y=y), linewidth=0.65, color="black") +
  scale_fill_gradientn(
    colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500),
    name = "Density" # 图例名称
  ) +
  # 样式
  labs(
    x = "% differentially expression genes",
    y = "Density", title='Downregulated Rescued DEGs from T Cells (T/ILT)'
  ) +
  theme_classic() +
  ylim(0, max(df_dens$y)*1.05) +
  geom_vline(xintercept = 22.81, color = "red", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = 22.81, y = max(df_dens$y)*0.9, label = "22.81%",
           color = "red", size = 3, fontface = "bold", hjust = -0.1) 
ggsave('miRNA/4clusters_up_down/kde_T_down.pdf', height=2, width=6)

# 饼图
pie_data <- data.frame(category=c('Target (22.81%)', 'Not Target (77.19%)'), percent=c(22.81, 77.19))
ggplot(pie_data, aes(x="", y=percent, fill=category)) +
  geom_bar(stat="identity", width=1, color=NA) + #绘制柱状图
  coord_polar("y", start=0) + #设置环形
  theme_void() + 
  scale_fill_manual(values = c("Target (22.81%)" = "#FD9796", "Not Target (77.19%)" = "grey70")) #每个种类设置特定的颜色
ggsave('miRNA/4clusters_up_down/T_down_pie.pdf', width=3, height=2)

##########
library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(ggsankey)
targetdf <- read.csv('miRNA/targetdf.csv')
targets <- unique(targetdf$symbol) #5684
Gran_down <- read.csv('miRNA/4clusters_up_down/Gran_down.csv')$down_genes
Fibro_down <- read.csv('miRNA/4clusters_up_down/Fibro_down.csv')$down_genes
Gran_inter <- intersect(Gran_down, targets)
Fibro_inter <- intersect(Fibro_down, targets)

entr <- mapIds(org.Mm.eg.db, keys = Gran_inter, column = "ENTREZID", keytype = "SYMBOL")
GO <- enrichGO(unlist(entr[!is.na(entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
GranGO <- as.data.frame(GO) %>% mutate(celltype = 'Gran')
entr <- mapIds(org.Mm.eg.db, keys = Fibro_inter, column = "ENTREZID", keytype = "SYMBOL")
GO <- enrichGO(unlist(entr[!is.na(entr)], use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
FibroGO <- as.data.frame(GO) %>% mutate(celltype = 'Fibro')

Gran_mir_terms <- c("intrinsic apoptotic signaling pathway",'reproductive system development','response to endoplasmic reticulum stress','lipid homeostasis','steroid biosynthetic process',"steroid metabolic process","hormone transport","hormone secretion",'reactive oxygen species metabolic process','regulation of apoptotic signaling pathway')
Fibro_mir_terms <- c('cell-substrate adhesion','connective tissue development','chemotaxis','wound healing','extracellular matrix organization','regulation of cellular response to growth factor stimulus','regulation of apoptotic signaling pathway','defense response to virus',"glycoprotein metabolic process","protein localization to cell periphery")
subGranGO <- subset(GranGO, Description %in% Gran_mir_terms)
subFibroGO <- subset(FibroGO, Description %in% Fibro_mir_terms)

subGranGO$miRNA <- sapply(1:nrow(subGranGO), function(i) {
  genes <- strsplit(subGranGO$geneID[i], '/')[[1]]
  mirnas <- unique((targetdf %>% filter(symbol %in% genes))$miRNA)
  return(paste(mirnas, collapse='/'))
})
subFibroGO$miRNA <- sapply(1:nrow(subFibroGO), function(i) {
  genes <- strsplit(subFibroGO$geneID[i], '/')[[1]]
  mirnas <- unique((targetdf %>% filter(symbol %in% genes))$miRNA)
  return(paste(mirnas, collapse='/'))
})  
subGranGO$chosen_genes <- sapply(1:nrow(subGranGO), function(i) {
  genes <- strsplit(subGranGO$geneID[i], '/')[[1]]
  chosen <- intersect(genes, c('Bax','Acaca','Cdkn1c','Cdh11','Pappa','Tgfbr2','Pcbp2','Cdkn1a','Clu','Pdgfra','Thbs1','Fgf2'))
  return(paste(chosen, collapse='/'))
})
subFibroGO$chosen_genes <- sapply(1:nrow(subFibroGO), function(i) {
  genes <- strsplit(subFibroGO$geneID[i], '/')[[1]]
  chosen <- intersect(genes, c('Bax','Acaca','Cdkn1c','Cdh11','Pappa','Tgfbr2','Pcbp2','Cdkn1a','Clu','Pdgfra','Thbs1','Fgf2'))
  return(paste(chosen, collapse='/'))
})

write.csv(GranGO, 'miRNA/results/8.19/GranGO.csv', row.names=F)
write.csv(FibroGO, 'miRNA/results/8.19/FibroGO.csv', row.names=F)
write.csv(subGranGO, 'miRNA/results/8.19/subGranGO.csv', row.names=F)
write.csv(subFibroGO, 'miRNA/results/8.19/subFibroGO.csv', row.names=F)
targetdf <- read.csv('miRNA/targetdf.csv')
subGranGO <- read.csv('miRNA/results/8.19/subGranGO.csv')
subFibroGO <- read.csv('miRNA/results/8.19/subFibroGO.csv')

subGranGO$Description <- factor(subGranGO$Description, levels=rev(subGranGO$Description))
subGranGO <- subGranGO %>% mutate(logp=-log10(p.adjust))
ggplot(subGranGO, aes(x=Count, y=Description, fill=logp)) + geom_col(width=0.8) + scale_x_reverse() + expand_limits(x = 0, y = 0) +
  scale_y_discrete(position = "right") + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) + 
  labs(y='', fill='-log(p.adjust)', title='Enriched GO Terms of miRNA Target Genes (Inhba-high)') + theme_classic()
ggsave('miRNA/results/8.19/figs/GranGO_targets.pdf', height=4, width=6)

subFibroGO$Description <- factor(subFibroGO$Description, levels=rev(subFibroGO$Description))
subFibroGO <- subFibroGO %>% mutate(logp=-log10(p.adjust))
ggplot(subFibroGO, aes(x=Count, y=Description, fill=logp)) + geom_col(width=0.8) + scale_x_reverse() + expand_limits(x = 0, y = 0) +
  scale_y_discrete(position = "right") + scale_fill_gradientn(colors=colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(500)) + 
  labs(y='', fill='-log(p.adjust)', title='Enriched GO Terms of Downregulated-rescued miRNA Target Genes (Fibro)') + theme_classic()
ggsave('miRNA/results/8.19/figs/FibroGO_targets.pdf', height=4, width=6.5)

# sankey
targetdf <- targetdf %>% distinct()
write.csv(targetdf, 'miRNA/targetdf.csv', row.names=F)
edgedf1 <- subGranGO %>% select(Description,chosen_genes) %>% separate_rows(chosen_genes) %>% left_join(targetdf, by=c('chosen_genes'='symbol')) %>% mutate(miRNA=substring(miRNA,5))
edgedf1[is.na(edgedf1)] <- 'NA'
edgedf1$Description <- as.character(edgedf1$Description)
nodedf <- edgedf1 %>% make_long(Description, chosen_genes, miRNA)
nodedf$node <- factor(nodedf$node, levels=c(rev(unique(edgedf1$Description)), rev(c('', 'Clu','Bax','Cdkn1a','Cdkn1c','Acaca')), rev(c('NA','miR-493-5p','miR-134-5p','miR-127-5p','miR-490-3p'))))
nodedf$next_node <- factor(nodedf$next_node, levels=c('Acaca','Cdkn1c','Cdkn1a','Bax','Clu','','miR-490-3p','miR-127-5p','miR-134-5p','miR-493-5p','NA'))
ggplot(nodedf, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
  scale_fill_manual(values=c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#D0D6D3", "#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#D0D6D3","#9DDA46")) +
  geom_sankey(flow.alpha = 0.5, #条带不透明度
                  smooth = 7, #条带弯曲度
                  width = 0.33, #节点宽度
              ) + 
  geom_sankey_text(size = 3.2, color = 'black') +
  theme_void() +
  theme(legend.position = 'none') #隐藏图例
ggsave('miRNA/results/8.19/figs/GranGOsankey.pdf', width=5, height=3.5)

edgedf1 <- subFibroGO %>% select(Description,chosen_genes) %>% separate_rows(chosen_genes) %>% left_join(targetdf, by=c('chosen_genes'='symbol')) %>% mutate(miRNA=substring(miRNA,5))
edgedf1[is.na(edgedf1)] <- 'NA'
edgedf1$Description <- as.character(edgedf1$Description)
edgedf1 <- edgedf1 %>% filter(!(Description=='regulation of cellular response to growth factor stimulus' & chosen_genes=='Fgf2' & miRNA=='miR-490-3p')) %>% filter(!(Description=='wound healing' & chosen_genes=='Fgf2' & miRNA=='miR-490-3p')) %>% filter(!(Description=='chemotaxis' & chosen_genes=='Fgf2' & miRNA=='miR-493-5p')) %>% filter(!(Description=='connective tissue development' & chosen_genes=='Fgf2' & miRNA=='miR-493-5p'))
nodedf <- edgedf1 %>% make_long(Description, chosen_genes, miRNA)
nodedf$node <- factor(nodedf$node, levels=c(rev(unique(edgedf1$Description)), rev(c('', 'Thbs1','Cdkn1c','Fgf2','Pdgfra','Cdh11','Tgfbr2','Pcbp2')), rev(c('NA','miR-493-5p','miR-127-5p','miR-490-3p','miR-134-5p'))))
nodedf$next_node <- factor(nodedf$next_node, levels=c(rev(c('', 'Thbs1','Cdkn1c','Fgf2','Pdgfra','Cdh11','Tgfbr2','Pcbp2')), rev(c('NA','miR-493-5p','miR-127-5p','miR-490-3p','miR-134-5p'))))
ggplot(nodedf, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
  scale_fill_manual(values=c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#D0D6D3", "#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#D0D6D3","#9DDA46","#E48FB9","#CBC8F5")) +
  geom_sankey(flow.alpha = 0.5, #条带不透明度
                  smooth = 7, #条带弯曲度
                  width = 0.33, #节点宽度
              ) + 
  geom_sankey_text(size = 3.2, color = 'black') +
  theme_void() +
  theme(legend.position = 'none') #隐藏图例
ggsave('miRNA/results/8.19/figs/FibroGOsankey.pdf', width=5, height=3.5)