library(dplyr)
library(ComplexHeatmap)
library(ggplot2)
library(tidyverse)
library(RColorBrewer)
gene.expr<- read.csv("MS/Diffanalysis(fc1.5&p0.05)_Clusterannoatation1.csv")
gene.expr <- subset(gene.expr,gene.expr$Diff=="YES")
row.names(gene.expr) <- gene.expr$SYMBOL
ageing_gene_expr <-gene.expr[,28:43]
meta_data <- data.frame(colnames(ageing_gene_expr))
colnames(meta_data) <- c("sample")

meta_data$class <- sub("_.*", "", meta_data$sample)  
rownames(meta_data) <- meta_data$sample
meta_data$class<- replace(meta_data$class, meta_data$class == "Old", "PBS->Middle")
meta_data$class<- replace(meta_data$class, meta_data$class == "Exosome", "Umbilical sEV->Aged")
meta_data$class<- replace(meta_data$class, meta_data$class == "Young", "PBS->Young")
color_mapping2 <-  c("Umbilical sEV->Aged"="indianred1","PBS->Young"="royalblue1","PBS->Middle"="darkgray")

ha <- HeatmapAnnotation(df=meta_data[,"class",drop = FALSE], col = list(class=color_mapping2))
ha1 <- rowAnnotation(df=gene.expr[,"Cluster",drop = FALSE], col = list(Cluster=color_mapping2))
ageing_gene_expr <- t(scale(t(ageing_gene_expr)))
pdf('figs/MS/all_heatmap.pdf')
p <- Heatmap(as.matrix(ageing_gene_expr), name = "z_score",cluster_rows = T, 
             cluster_columns =  T,  column_names_gp = gpar(fontsize =6),
             use_raster = F,row_title_gp = gpar(fontsize = 1),
             show_row_names = F, show_column_names = F, 
             top_annotation = ha,
             show_row_dend = T, show_column_dend = T,
             column_split =setNames(meta_data$class, meta_data$sample) ,gap = unit(0, "mm"),
             row_split =setNames(gene.expr$Cluster, row.names(gene.expr)) ,row_gap = unit(1, "mm")
             ) 
#show_row_dend: 当设置为 FALSE 时，不会显示行树状图
plot(p)
dev.off()

gene.expr<- read.csv("MS/Diffanalysis(fc1.5&p0.05)_Clusterannoatation1.csv")
gene.expr =subset(gene.expr,gene.expr$Cluster=="C3")
gene.expr[is.na(gene.expr)] <- 0
row.names(gene.expr) <- gene.expr$SYMBOL
gene.expr <-gene.expr[,28:43]
meta_data <- data.frame(colnames(gene.expr))
colnames(meta_data) <- c("sample")

meta_data$class <- sub("_.*", "", meta_data$sample)  
rownames(meta_data) <- meta_data$sample
meta_data$class<- replace(meta_data$class, meta_data$class == "Old", "PBS->Middle")
meta_data$class<- replace(meta_data$class, meta_data$class == "Exosome", "Umbilical sEV->Aged")
meta_data$class<- replace(meta_data$class, meta_data$class == "Young", "PBS->Young")
color_mapping2 <-  c("Umbilical sEV->Aged"="indianred1","PBS->Young"="royalblue1","PBS->Middle"="darkgray")

ha <- HeatmapAnnotation(df=meta_data[,"class",drop = FALSE], col = list(class=color_mapping2))
gene.expr$Exosome_mean <- apply(dplyr::select(gene.expr,c("Exosome_R1.1","Exosome_R2.1","Exosome_R3.1","Exosome_R4.1","Exosome_R5.1","Exosome_R6.1")),1,mean)
gene.expr$Old_mean<- apply(select(gene.expr,c("Old_R1.1","Old_R2.1","Old_R3.1","Old_R4.1","Old_R5.1")),1,mean)
gene.expr$Young_mean<- apply(select(gene.expr,c("Young_R1.1","Young_R2.1","Young_R4.1","Young_R5.1","Young_R6.1")),1,mean)
ccc =gene.expr %>% filter(Young_mean>Old_mean)
ccc =ccc %>% filter(Exosome_mean>Old_mean)

ccc <- ccc[,1:16]
ageing_gene_expr <- t(scale(t(ccc)))
ha <- HeatmapAnnotation(df=meta_data[,"class",drop = FALSE], col = list(class=color_mapping2))

pdf("figs/MS/C3.pdf", height=10, width=9)
p <- Heatmap(as.matrix(ageing_gene_expr), name = "z_score",cluster_rows = T,
             cluster_columns =  T,  column_names_gp = gpar(fontsize =6),
             use_raster = F,row_title_gp = gpar(fontsize = 4),
             show_row_names =TRUE, show_column_names = FALSE, 
             top_annotation = ha,
             show_row_dend = T, show_column_dend = T,
             column_split =setNames(meta_data$class, meta_data$sample) ,gap = unit(0, "mm"),
          row_gap = unit(1, "mm")) 
#show_row_dend: 当设置为 FALSE 时，不会显示行树状图
plot(p)
dev.off()

mydeg<-row.names(ageing_gene_expr)
library(clusterProfiler)
library(org.Mm.eg.db)
ids=bitr(mydeg,'SYMBOL','ENTREZID','org.Mm.eg.db')
mydeg <- data.frame(mydeg)
sce.markers=merge(mydeg,ids,by.x='mydeg',by.y='SYMBOL')
go.all <- enrichGO(gene = sce.markers$ENTREZID,
                   OrgDb = org.Mm.eg.db,
                   ont = 'BP' ,
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)
go.all <- as.data.frame(go.all)
write.csv(go.all , file = 'MS/go.all.csv')
go.all <- read.csv('MS/go.all.csv')

subgo <- go.all[1:15, ]
subgo$generatio <- sapply(1:nrow(subgo), function(i) {
  fenzi <- as.numeric(str_split(subgo$GeneRatio[i], '/')[[1]][1])
  fenmu <- as.numeric(str_split(subgo$GeneRatio[i], '/')[[1]][2])
  return(fenzi/fenmu)
})
subgo <- subgo[order(-subgo$generatio), ]
subgo$Description <- factor(subgo$Description, levels=rev(subgo$Description))
ggplot() + 
    geom_segment(
      data = subgo,
      aes(x=0, xend=generatio, y=Description, yend=Description),
      color = "#E0D1B4", linewidth = 1
    ) +
    geom_point(data=subgo, mapping=aes(x=generatio, y=Description, color=p.adjust, size=Count)) + scale_color_gradientn(colors=colorRampPalette(brewer.pal(n = 7, name = "RdYlBu"))(500)) +
    scale_size_continuous(range = c(3, 8)) +
    labs(x = "GeneRatio", y = "", title = "Enriched GO terms") +
  theme_classic() + theme(plot.title = element_text(hjust = 0.5))
ggsave('figs/MS/go.pdf', width=8, height=5)    

# sankey
library(ggsankey)
sankeydf <- data.frame()
for (gene in c('Ddx46','Hnrnpk','Hnrnpu','Ddx5','Fus','Zcchc8')) {
  des <- as.character(subgo$Description[grepl(gene, subgo$geneID)])
  sankeydf <- rbind(sankeydf, data.frame(gene=rep(gene, length(des)), term=des))
}
other_terms <- setdiff(subgo$Description, sankeydf$term)
sankeydf <- rbind(sankeydf, data.frame(gene=rep('X', length(other_terms)), term=other_terms))
df <- sankeydf %>% make_long(gene, term)
Des <- as.character(subgo$Description)
df$node <- factor(df$node, levels = c(rev(Des), rev(unique(sankeydf$gene))))
df$next_node <- factor(df$next_node, levels = c(NA, rev(Des)))
col_choice = c("#FF0D84","#ABE9C7","#F69392","#82C822","#26FF0D","#8DA8EA","#A8F176","#BFC07D","#FDC469","#D0D6D3","#E48FB9","#B0C30C","#EF8522","#EADF00","#B980DF","#C75DF7","#16CDFE","#F60D0D","#38B180","#16FDAA","#FD35B4","#FFD4D8")
ggplot(df, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
  scale_fill_manual(values=col_choice) +
  geom_sankey(flow.alpha = 0.5, #条带不透明度
                  smooth = 7, #条带弯曲度
                  width = 0.18, #节点宽度
              ) + 
  geom_sankey_text(size = 3.2, color = 'black') +
  theme_void() +
  theme(legend.position = 'none') #隐藏图例
ggsave('figs/MS/sankey.pdf', width=6, height=4)
