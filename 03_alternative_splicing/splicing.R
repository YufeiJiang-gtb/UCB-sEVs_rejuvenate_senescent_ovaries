library(dplyr)
library(tidyverse)
library(ggplot2)

# morula
folders1 <- c('A_vs_B-diff','A_vs_C-diff','B_vs_C-diff')
all_data1 <- list()
for (folder in folders1) {
  file_list <- list.files(
    path = paste0("splicing/02.Diff_AS/", folder),
    pattern = "_gene\\.dpsi\\.add_info\\.xls$",
    full.names = TRUE
  )
  for (file in file_list) {
    temp_data <- read.table(
      file,
      header = TRUE,           # 第一行是列名
      sep = "\t",              # tab分隔
      stringsAsFactors = FALSE,
      quote = "",              # 避免引号问题
      comment.char = ""        # 避免#被当作注释
    )
    # 提取剪切类型
    file_name <- basename(file)  # 去掉路径，只保留文件名
    splicing_type <- sub("^(.*?)_gene\\.dpsi\\.add_info\\.xls$", "\\1", file_name)
    # 添加剪切类型列
    temp_data$splicing_type <- splicing_type
    temp_data$groups <- folder
    temp_data <- temp_data %>% select(-c(gene_id,alternative_transcripts,total_transcripts,go,kegg,pathway,cog,nr,pfam,tf,uniprot))
    all_data1[[file]] <- temp_data
  }
}
# 合并所有数据
merged_data1 <- bind_rows(all_data1) # 差异表格
rownames(merged_data1) <- NULL  # 重置行名

# Blasto
folders2 <- c('D_vs_E-diff','D_vs_F-diff','E_vs_F-diff')
all_data2 <- list()
for (folder in folders2) {
  file_list <- list.files(
    path = paste0("splicing/02.Diff_AS/", folder),
    pattern = "_gene\\.dpsi\\.add_info\\.xls$",
    full.names = TRUE
  )
  for (file in file_list) {
    temp_data <- read.table(
      file,
      header = TRUE,           # 第一行是列名
      sep = "\t",              # tab分隔
      stringsAsFactors = FALSE,
      quote = "",              # 避免引号问题
      comment.char = ""        # 避免#被当作注释
    )
    # 提取剪切类型
    file_name <- basename(file)  # 去掉路径，只保留文件名
    splicing_type <- sub("^(.*?)_gene\\.dpsi\\.add_info\\.xls$", "\\1", file_name)
    # 添加剪切类型列
    temp_data$splicing_type <- splicing_type
    temp_data$groups <- folder
    temp_data <- temp_data %>% select(-c(gene_id,alternative_transcripts,total_transcripts,go,kegg,pathway,cog,nr,pfam,tf,uniprot))
    all_data2[[file]] <- temp_data
  }
}
# 合并所有数据
merged_data2 <- bind_rows(all_data2) # 差异表格
rownames(merged_data2) <- NULL  # 重置行名

merged_data1 <- merged_data1 %>% mutate(Young_avg=(Morula_Young_1.PSI + Morula_Young_2.PSI)/2, Middle_avg=(Morula_Middle_1.PSI + Morula_Middle_2.PSI)/2, Uexo_avg=(Morula_Uexo_1.PSI + Morula_Uexo_2.PSI)/2)
AYup_events <- merged_data1$event_id[merged_data1$groups=='A_vs_B-diff' & merged_data1$dpsi>0 & merged_data1$diffAS.pvalue<0.05]
EAdown_events <- merged_data1$event_id[merged_data1$groups=='B_vs_C-diff' & merged_data1$dpsi<0 & merged_data1$diffAS.pvalue<0.05]
rescued_downs <- intersect(AYup_events, EAdown_events)
AYdown_events <- merged_data1$event_id[merged_data1$groups=='A_vs_B-diff' & merged_data1$dpsi<0 & merged_data1$diffAS.pvalue<0.05]
EAup_events <- merged_data1$event_id[merged_data1$groups=='B_vs_C-diff' & merged_data1$dpsi>0 & merged_data1$diffAS.pvalue<0.05]
rescued_ups <- intersect(AYdown_events, EAup_events)
length(c(rescued_ups, rescued_downs)) / length(c(AYup_events, AYdown_events)) # 0.3731343
rescuedf <- merged_data1 %>% filter(event_id %in% c(rescued_downs, rescued_ups) & groups=='A_vs_B-diff')

merged_data2 <- merged_data2 %>% mutate(Young_avg=(Blastocyst_Young_1.PSI + Blastocyst_Young_2.PSI)/2, Middle_avg=(Blastocyst_Middle_1.PSI + Blastocyst_Middle_2.PSI)/2, Uexo_avg=(Blastocyst_Uexo_1.PSI + Blastocyst_Uexo_2.PSI)/2)
AYup_events <- (merged_data2 %>% filter(groups=='D_vs_E-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
EAdown_events <- (merged_data2 %>% filter(groups=='E_vs_F-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
rescued_downs <- intersect(AYup_events, EAdown_events)
AYdown_events <- (merged_data2 %>% filter(groups=='D_vs_E-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
EAup_events <- (merged_data2 %>% filter(groups=='E_vs_F-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
rescued_ups <- intersect(AYdown_events, EAup_events)
length(c(rescued_ups, rescued_downs)) / length(c(AYup_events, AYdown_events)) # 0.3546512
rescuedf <- merged_data2 %>% filter(event_id %in% c(rescued_downs, rescued_ups) & groups=='D_vs_E-diff')

# 置换检验
merged_data1 <- merged_data1 %>% mutate(Young_avg=(Morula_Young_1.PSI + Morula_Young_2.PSI)/2, Middle_avg=(Morula_Middle_1.PSI + Morula_Middle_2.PSI)/2, Uexo_avg=(Morula_Uexo_1.PSI + Morula_Uexo_2.PSI)/2)
ratios1 <- c()
set.seed(42)
for (i in 1:5000) {
  subBC <- merged_data1 %>% filter(groups=='B_vs_C-diff')
  events <- sample(subBC$event_id)
  subBC <- subBC %>% mutate(event_id=events)
  merged_data1_perm <- rbind(subBC, merged_data1 %>% filter(groups=='A_vs_B-diff'))
  AYup_events <- (merged_data1_perm %>% filter(groups=='A_vs_B-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
  EAdown_events <- (merged_data1_perm %>% filter(groups=='B_vs_C-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
  rescued_downs <- intersect(AYup_events, EAdown_events)
  AYdown_events <- (merged_data1_perm %>% filter(groups=='A_vs_B-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
  EAup_events <- (merged_data1_perm %>% filter(groups=='B_vs_C-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
  rescued_ups <- intersect(AYdown_events, EAup_events)
  ratio <- length(c(rescued_ups, rescued_downs)) / length(c(AYup_events, AYdown_events))
  ratios1 <- c(ratios1, ratio)
}
merged_data2 <- merged_data2 %>% mutate(Young_avg=(Blastocyst_Young_1.PSI + Blastocyst_Young_2.PSI)/2, Middle_avg=(Blastocyst_Middle_1.PSI + Blastocyst_Middle_2.PSI)/2, Uexo_avg=(Blastocyst_Uexo_1.PSI + Blastocyst_Uexo_2.PSI)/2)
ratios2 <- c()
set.seed(42)
for (i in 1:5000) {
  subBC <- merged_data2 %>% filter(groups=='E_vs_F-diff')
  events <- sample(subBC$event_id)
  subBC <- subBC %>% mutate(event_id=events)
  merged_data2_perm <- rbind(subBC, merged_data2 %>% filter(groups=='D_vs_E-diff'))
  AYup_events <- (merged_data2_perm %>% filter(groups=='D_vs_E-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
  EAdown_events <- (merged_data2_perm %>% filter(groups=='E_vs_F-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
  rescued_downs <- intersect(AYup_events, EAdown_events)
  AYdown_events <- (merged_data2_perm %>% filter(groups=='D_vs_E-diff' & dpsi<0 & diffAS.pvalue<0.05))$event_id
  EAup_events <- (merged_data2_perm %>% filter(groups=='E_vs_F-diff' & dpsi>0 & diffAS.pvalue<0.05))$event_id
  rescued_ups <- intersect(AYdown_events, EAup_events)
  ratio <- length(c(rescued_ups, rescued_downs)) / length(c(AYup_events, AYdown_events))
  ratios2 <- c(ratios2, ratio)
}
saveRDS(ratios1, 'splicing/ratios1.rds')
saveRDS(ratios2, 'splicing/ratios2.rds')

# 6.28
ratios1 <- readRDS('splicing/ratios1.rds')
ratios2 <- readRDS('splicing/ratios2.rds')
ggplot(data.frame(ratios1=100*ratios1), aes(x=ratios1)) + geom_density(color="#E48FB9", fill="#E48FB9", alpha=0.5) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  labs(x='Ratio of rescued splicing events', y='Density', title='Permutation test result of Morula (all splicing types)') + theme_classic()
ggsave('figs/splicing/6.28/perm_morula.pdf', width=3, height=3)
ggplot(data.frame(ratios2=100*ratios2), aes(x=ratios2)) + geom_density(color="#715DED", fill="#715DED", alpha=0.5) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  labs(x='Ratio of rescued splicing events', y='Density', title='Permutation test result of Blastocyst (all splicing types)') + theme_classic()
ggsave('figs/splicing/6.28/perm_blastocyst.pdf', width=3, height=3)

# morula
propdf1 <- as.data.frame(table(rescuedf$splicing_type)) %>% mutate(rescue_type='Rescued')
colnames(propdf1) <- c('splicing_type', 'freq', 'rescue_type')
propdf2 <- as.data.frame(table((merged_data1 %>% filter(groups=='A_vs_B-diff'))$splicing_type))
colnames(propdf2) <- c('splicing_type', 'freq')
propdf3 <- left_join(propdf2, propdf1, by='splicing_type')
propdf3[is.na(propdf3)] <- 0
propdf3 <- propdf3 %>% mutate(freq=freq.x-freq.y, rescue_type='Unrescued') %>% select(c(splicing_type, freq, rescue_type))
propdf <- rbind(propdf1, propdf3)
propdf <- propdf[order(propdf$splicing_type), ]
ggplot(propdf, aes(x=splicing_type, y=freq, fill=rescue_type)) + geom_col(width=0.8) + scale_fill_manual(values=c('Rescued'="indianred1", 'Unrescued'="darkgray")) +
  labs(x='', y='Number', title='Morula', fill='') + theme_classic() + theme(plot.title = element_text(hjust = 0.5))
ggsave('figs/splicing/6.28/rescue_bar_morula.pdf', width=4, height=3)
# blastocyst
propdf1 <- as.data.frame(table(rescuedf$splicing_type)) %>% mutate(rescue_type='Rescued')
colnames(propdf1) <- c('splicing_type', 'freq', 'rescue_type')
propdf2 <- as.data.frame(table((merged_data2 %>% filter(groups=='D_vs_E-diff'))$splicing_type))
colnames(propdf2) <- c('splicing_type', 'freq')
propdf3 <- left_join(propdf2, propdf1, by='splicing_type')
propdf3[is.na(propdf3)] <- 0
propdf3 <- propdf3 %>% mutate(freq=freq.x-freq.y, rescue_type='Unrescued') %>% select(c(splicing_type, freq, rescue_type))
propdf <- rbind(propdf1, propdf3)
propdf <- propdf[order(propdf$splicing_type), ]
ggplot(propdf, aes(x=splicing_type, y=freq, fill=rescue_type)) + geom_col(width=0.8) + scale_fill_manual(values=c('Rescued'="indianred1", 'Unrescued'="darkgray")) +
  labs(x='', y='Number', title='Blastocyst', fill='') + theme_classic() + theme(plot.title = element_text(hjust = 0.5))
ggsave('figs/splicing/6.28/rescue_bar_blastocyst.pdf', width=4, height=3)
