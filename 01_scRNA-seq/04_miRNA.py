import random
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
import numpy as np

miRNA=pd.read_csv("miRNA/targetdf.csv")
with open('DEG/ncbi_dataset.tsv', 'r') as f:
    lines = f.readlines()
# 将每行文本按制表符分割成多个列
data = [line.strip().split('\t') for line in lines]
# 将数据转换为DataFrame格式
all_df = pd.DataFrame(data[1:],columns=data[0])

## Gran
target_df = pd.read_csv("miRNA/4clusters_up_down/Gran_down.csv")
target_gene = target_df['down_genes'].tolist()
target_gene=set(target_gene)
mi_gene=miRNA['symbol'].tolist()
mi_gene=set(mi_gene)
intersection =target_gene.intersection(mi_gene)
intersection_list = list(intersection)
target_gene= list(target_gene)
mi_gene= list(mi_gene)

all_gene = all_df['Symbol'].tolist() 
all_gene=list(set(all_gene) | set(target_gene))
# 初始化一个空列表，用于存储每次挑选的基因存在于目标基因列表中的个数
counts = []
# 重复10000次
random.seed(42)
for _ in range(10000):
    selected_genes = random.sample(all_gene, len(target_gene))
    # 统计这些基因在目标基因列表中的存在次数
    common_genes = len(set(selected_genes) & set(mi_gene))
    counts.append(common_genes/len(target_gene))
a=pd.DataFrame(counts)
a.to_csv("miRNA/4clusters_up_down/Gran_down_count.csv", index=False)

counts = pd.read_csv('miRNA/4clusters_up_down/Gran_down_count.csv')
N_total = len(all_gene)           # 总体基因总数
M_total = len(set(mi_gene).intersection(set(all_gene))) # miRNA靶基因总数（总体中的成功数）
n_sample = len(target_gene)        # 目标基因数（抽样数）
k_obs = len(intersection)          # 实际观察到的交集数（成功数）
table = np.array([
    [k_obs, n_sample - k_obs],
    [M_total - k_obs, (N_total - M_total) - (n_sample - k_obs)]
])
odds_ratio, p_value = fisher_exact(table, alternative='greater') 


## Fibro
target_df = pd.read_csv("miRNA/4clusters_up_down/Fibro_down.csv")
target_gene = target_df['down_genes'].tolist()
target_gene=set(target_gene)
mi_gene=miRNA['symbol'].tolist()
mi_gene=set(mi_gene)
intersection =target_gene.intersection(mi_gene)
intersection_list = list(intersection)
target_gene= list(target_gene)
mi_gene= list(mi_gene)

all_gene = all_df['Symbol'].tolist() 
all_gene=list(set(all_gene) | set(target_gene))
# 初始化一个空列表，用于存储每次挑选的基因存在于目标基因列表中的个数
counts = []
# 重复10000次
random.seed(42)
for _ in range(10000):
    selected_genes = random.sample(all_gene, len(target_gene))
    # 统计这些基因在目标基因列表中的存在次数
    common_genes = len(set(selected_genes) & set(mi_gene))
    counts.append(common_genes/len(target_gene))
a=pd.DataFrame(counts)
a.to_csv("miRNA/4clusters_up_down/Fibro_down_count.csv", index=False)

counts = pd.read_csv('miRNA/4clusters_up_down/Fibro_down_count.csv')
N_total = len(all_gene)           # 总体基因总数
M_total = len(set(mi_gene).intersection(set(all_gene))) # miRNA靶基因总数（总体中的成功数）
n_sample = len(target_gene)        # 目标基因数（抽样数）
k_obs = len(intersection)          # 实际观察到的交集数（成功数）
table = np.array([
    [k_obs, n_sample - k_obs],
    [M_total - k_obs, (N_total - M_total) - (n_sample - k_obs)]
])
odds_ratio, p_value = fisher_exact(table, alternative='greater') 


## T
target_df = pd.read_csv("miRNA/4clusters_up_down/T_down.csv")
target_gene = target_df['down_genes'].tolist()
target_gene=set(target_gene)
mi_gene=miRNA['symbol'].tolist()
mi_gene=set(mi_gene)
intersection =target_gene.intersection(mi_gene)
intersection_list = list(intersection)
target_gene= list(target_gene)
mi_gene= list(mi_gene)

all_gene = all_df['Symbol'].tolist() 
all_gene=list(set(all_gene) | set(target_gene))
# 初始化一个空列表，用于存储每次挑选的基因存在于目标基因列表中的个数
counts = []
# 重复10000次
random.seed(42)
for _ in range(10000):
    selected_genes = random.sample(all_gene, len(target_gene))
    # 统计这些基因在目标基因列表中的存在次数
    common_genes = len(set(selected_genes) & set(mi_gene))
    counts.append(common_genes/len(target_gene))
a=pd.DataFrame(counts)
a.to_csv("miRNA/4clusters_up_down/T_down_count.csv", index=False)

counts = pd.read_csv('miRNA/4clusters_up_down/T_down_count.csv')
N_total = len(all_gene)           # 总体基因总数
M_total = len(set(mi_gene).intersection(set(all_gene))) # miRNA靶基因总数（总体中的成功数）
n_sample = len(target_gene)        # 目标基因数（抽样数）
k_obs = len(intersection)          # 实际观察到的交集数（成功数）
table = np.array([
    [k_obs, n_sample - k_obs],
    [M_total - k_obs, (N_total - M_total) - (n_sample - k_obs)]
])
odds_ratio, p_value = fisher_exact(table, alternative='greater') 