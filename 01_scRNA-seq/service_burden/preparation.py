import scanpy as sc
import pandas as pd
adata = sc.read_loom('miRNA/mirsun/sub_seurat.loom')
sc.pp.filter_cells(adata, min_genes=0)  
sc.pp.filter_genes(adata, min_cells=0)
adata.var["mt"] = adata.var_names.str.startswith("mt-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
meta = pd.read_csv('miRNA/mirsun/meta.csv', index_col=0)
(meta.index == adata.obs.index).all()
adata.obs[['orig.ident','group','cell_type']] = meta[['orig.ident','group','cell_type']]
adata.write('miRNA/mirsun/sub_seurat.h5ad')

import scanpy as sc
from collections import Counter
import pandas as pd
Ovary = sc.read_h5ad('mirsun/sub_seurat.h5ad')
Counter(Ovary.obs['cell_type'])
for ct in list(set(Ovary.obs['cell_type'])):
    if ct not in ['Ery','Neutro','Mast']:
        adata = Ovary[Ovary.obs['cell_type']==ct, :]
        adata.obs['tissue'] = [ct]*len(adata.obs.index)
        adata.write(f'H4/celltype/h5ad/{ct}.h5ad')

# 10.14
from service_burden import safe_mean_sparse
def get_diff_table(celltype):
    adata = sc.read_h5ad('h5ad/'+celltype+'.h5ad')
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    genes = list(adata.var_names)
    idx = [adata.var_names.get_loc(g) for g in genes]
    rows = []
    for cond in ['PBS->Young', 'PBS->Aged', 'Umbilical sEV->Aged']:
        mask = adata.obs["group"].values == cond
        if mask.sum() == 0:
            continue
        m = safe_mean_sparse(adata.X[mask][:, idx])
        rows.append(pd.Series(m, index=genes, name=cond))
    means = pd.DataFrame(rows)
    rows = []
    for g in genes:
        y = means.loc["PBS->Young", g]
        a = means.loc["PBS->Aged", g]
        i = means.loc["Umbilical sEV->Aged", g]
        aging_delta = a - y
        intervention_delta = i - a
        rescue = -intervention_delta / (aging_delta + 1e-12)
        rows.append({
            "gene": g,
            "mean_Young": y,
            "mean_Aged": a,
            "mean_Intervention": i,
            "aging_delta_Aged_minus_Young": aging_delta,
            "intervention_delta_Intervention_minus_Aged": intervention_delta,
            "rescue_fraction": rescue,
            "reversed_by_intervention": rescue > 0,
            "over_reversed": rescue > 1,
        })
    df = pd.DataFrame(rows).sort_values("rescue_fraction", ascending=False)
    df.to_csv('2celltype_diff_table/'+celltype+'.csv', index=False)
get_diff_table('Fibro')
get_diff_table('Inhba-high Gran')