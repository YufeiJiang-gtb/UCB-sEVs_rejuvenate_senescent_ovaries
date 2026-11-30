# -*- coding: utf-8 -*-
"""
Clean multi-tissue H4-transposed generalized emergence projection pipeline
=========================================================================

Purpose
-------
Use the generalized life-emergence geometry inferred from molecular/cellular
levels as a fixed readout template for tissue-level aging/intervention data.

This script:
1. Reads all .h5ad files in one folder, e.g. Liver.h5ad, Fat.h5ad, etc.
2. Builds metacells per tissue.
3. Constructs a tissue latent field.
4. Tests several possible axial definitions:
   - HAGR burden/service axis
   - Young-to-Aged centroid axis
   - hybrid axis
5. Selects the best axis using an explicit phi-energy allocation diagnostic.
6. Projects Young / Old / sEV into axial-lateral coordinates.
7. Outputs only compact files and publication-style emergence maps.

Core readout
------------
A = axial burden coordinate
L = residual lateral reorganization
E_A = A^2/(A^2+L^2)
E_L = L^2/(A^2+L^2)

Axis quality diagnostic
-----------------------
The expected generalized energy grammar is:
    axial energy ~ phi^-2 = 0.382
    lateral energy ~ phi^-1 = 0.618

If an axis does not produce this allocation approximately in the Young+Aged
reference field, it is flagged as weak/borderline/fail. This does not prove the
biology is wrong, but it tells us the axial definition may not be the right
order parameter and should be reconsidered.

Run
---
python clean_tissue_H4_emergence_projection.py
"""

import os
import csv
import glob
import json
import math
import re
import warnings
from typing import Dict, List, Tuple, Optional, Any

import numpy as np
import pandas as pd

from scipy import sparse
from scipy.stats import fisher_exact
import scanpy as sc
import anndata as ad

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

import matplotlib.pyplot as plt
import matplotlib
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['axes.unicode_minus'] = False


# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

# Folder containing many h5ad files, e.g. Liver.h5ad, Fat.h5ad.
H5AD_INPUT_DIR = "H4/celltype/h5ad"
H5AD_FILE_GLOB = "*.h5ad"

OUT_DIR = "H4/celltype/tissue_H4_emergence_projection_public_ranked_domain_axis_seed"

# Local aging gene files.
CELLAGE_CSV = "H4/cellAge1.csv"
GENAGE_MODEL_CSV = "H4/genage_models.csv"

# Public pathway resources used to SUPPORT / expand the legacy tissue-service seeds.
# Main idea:
#   Start from the old good service seeds, then find public pathways with maximum
#   overlap with each seed-domain. This gives a defensible public-source registry
#   without letting huge public libraries dominate the geometry.
MSIGDB_C2_GMT_FILES = [
    "H4/m2.cp.v2026.1.Mm.symbols.gmt",
]
GO_BP_GMT_FILES = [
    # Optional. Add if available.
    # r"E:\毕业论文延续-8\Physiological_level\m5.go.bp.v2026.1.Mm.symbols.gmt",
    # r"E:\毕业论文延续-8\Physiological_level\c5.go.bp.v2026.1.Hs.symbols.gmt",
]

# Service-axis support strategy.
SERVICE_SUPPORT_MODE = "seed_only_public_registry"
# options:
#   "seed_only_public_registry"   -> exact old service seeds, only add public support tables.
#   "seed_plus_public_overlap"    -> old seeds + small public-overlap expansion per domain.
#   "seed_plus_public_consensus"  -> old seeds + genes recurrent across multiple tissue/domain-relevant public terms.
#   "public_consensus_only"       -> NO seed genes; genes recurrent across tissue/domain-relevant public terms only.

# Public support term selection.
MAX_PUBLIC_TERMS_PER_DOMAIN = None  # None = keep all domain-keyword-matched public terms
MIN_PUBLIC_TERM_SEED_OVERLAP = 1
REQUIRE_DOMAIN_KEYWORD_FOR_PUBLIC_TERMS = True

# Consensus expansion rule.
# The clean version uses domain-enrichment statistics; these limits control output size.
MIN_PUBLIC_CONSENSUS_SPECIFICITY = 0.08  # kept for backwards-compatible tables
MAX_GLOBAL_PUBLIC_TERM_FREQUENCY = 10**9  # not used as a hand-tuned gene filter in the clean rule
MAX_EXTRA_PUBLIC_GENES_PER_DOMAIN = None  # None = no per-domain gene cap
MAX_DOMAIN_TOTAL_GENES = None  # None = no total selected-domain-gene cap

# Clean version: no manual gene blacklist is used.
# Generic genes are filtered by public-library frequency and domain-enrichment statistics,
# not by hand-picked gene names.
GENERIC_EXPANSION_GENE_BLACKLIST = set()

# Clean public-only gene-selection rule.
# The final version is rank-based, not cutoff-based:
#   1) choose domain-relevant public terms;
#   2) compute a continuous domain-specificity score for each gene;
#   3) take the same number of top-ranked genes per service domain.
# This avoids arbitrary gene-level thresholds such as q<=0.25 or ratio>=3.
GENE_SELECTION_STRATEGY = "rank_top_domain_genes"

# Number of top-ranked public-domain genes retained per service domain.
# This is a balancing/cap parameter, not a biological threshold.
DOMAIN_TOP_N_GENES = None  # None = keep all ranked candidate genes with positive rank_score

# Score formula parameters. These are transformations, not filters:
# score = log2(1 + domain_enrichment_ratio) * sqrt(local_domain_term_fraction)
#         * [-log10(Fisher q-value)] * (1 - global_public_term_fraction)
RANK_EPS = 1e-12

# Kept only for backwards compatibility in tables; not used as hard filters.
DOMAIN_GENE_ENRICHMENT_Q = None
MIN_DOMAIN_GENE_ENRICHMENT_RATIO = None
MAX_GLOBAL_PUBLIC_TERM_FRACTION = None
MIN_DOMAIN_TERM_FRACTION = None
MIN_PUBLIC_CONSENSUS_TERMS = None

# Use True if you want the most conservative outward-service axis.
# Use False if you want to preserve the previous broad-service behavior more closely.
DROP_INTERNAL_ADAPTIVE_DOMAINS_FROM_AXIS = False

# Public term blacklist: these are better reserved for lateral phase annotation.
AXIS_PUBLIC_TERM_EXCLUDE_KEYWORDS = [
    "interferon", "cytokine", "chemokine", "inflammatory", "inflammation",
    "immune", "complement", "t cell", "b cell", "monocyte", "macrophage",
    "apoptosis", "senescence", "dna repair", "autophagy", "lysosome",
    "proteasome", "unfolded protein", "oxidative stress", "reactive oxygen",
    "mitochondrial translation",
]


# AnnData metadata columns.
TISSUE_COL = "tissue"
CONDITION_COL = "group"
SAMPLE_COL = "orig.ident"
CELLTYPE_COL = "cell_type"
GENE_SYMBOL_COL = None  # None means adata.var_names are already gene symbols.

# Conditions.
YOUNG_LABELS = ["Young", "young", "Y", 'PBS->Young']
AGED_LABELS = ["Aged", "aged", "Old", "old", "A", 'PBS->Aged','O']
INTERVENTION_LABELS = ["sEV", "EV", "young_sEV", "young-sEV", "Intervention", "Treatment", "treated",'Umbilical sEV->Aged','9_17E']

# If None, run all tissues found. Or set e.g. ["Liver", "Fat", "Hippocampus"].
TISSUES_TO_RUN = ['Amh-high Gran', 'Macro', 'NK', 'Epi', 'Fibro', 'B', 'T', 'ILT', 'Inhba-high Gran', 'Endo','Theca']
TISSUE_PLOT_ORDER = ['Inhba-high Gran','Fibro','Endo','Macro','Epi','B','Amh-high Gran','NK','Theca','ILT','T']

# Put all outputs directly under OUT_DIR instead of OUT_DIR/_MINIMAL_REPORT.
DIRECT_OUTPUT_NO_MINIMAL_SUBFOLDER = True

# For public_consensus_only, this controls how many public terms are required
# before a domain is allowed to contribute genes to the axial service universe.
MIN_PUBLIC_SUPPORT_TERMS_PER_DOMAIN = 2

# If a domain has too few consensus genes, allow a conservative fallback to genes
# that appear in one highly specific public term. This is still public-only, not seed-based.
ALLOW_SINGLE_TERM_IF_DOMAIN_TOO_SMALL = True
MIN_GENES_PER_PUBLIC_DOMAIN = 3

# Hippocampus public-only needs extra caution because SynGO contains many tiny leaf terms.
# These settings avoid a hippocampal service axis dominated by 3-gene leaf terms
# such as dense-core vesicle / dopaminergic neurogenesis / generic CREB-MAPK adapters.
STRICT_HIPPOCAMPUS_PUBLIC_ONLY = True
HIPPO_PUBLIC_ONLY_KEEP_DOMAINS = {
    "synaptic_transmission_output",
    "postsynaptic_receptor_signaling",
    "plasticity_immediate_early_output",
    "neuronal_projection_structure",
    "myelination_axon_support",
}
HIPPO_PUBLIC_TERM_MIN_SIZE = 5
HIPPO_PUBLIC_TERM_MAX_SIZE = 260
HIPPO_ALLOW_SINGLE_TERM_FALLBACK = False
HIPPO_PUBLIC_TERM_EXCLUDE_KEYWORDS = [
    "dopaminergic neurogenesis", "dense core vesicle", "lumen",
    "gastrin", "creb3", "p75ntr", "sema3a",
    "component of neuronal", "integral component",
    "axonal transport", "anterograde axonal transport",
]
# Clean version: no manual hippocampus gene blacklist.
# Hippocampus uses term-level filters plus the same public domain-enrichment statistics.
HIPPO_GENERIC_GENE_BLACKLIST = set()

# Single-cell preprocessing.
DATA_ALREADY_LOG1P = False
NORMALIZE_TARGET_SUM = 1e4
MIN_GENES_PER_CELL = 100
MIN_CELLS_PER_GENE = 10
MAX_PCT_MT = 30  # set None to disable mt filtering.

# Metacell construction.
RANDOM_SEED = 42
METACELL_TARGET_SIZE = 30
MIN_GROUP_CELLS = 20
MIN_METACELLS_PER_TISSUE = 15

# Feature selection.
N_HVG = 2500
N_TOP_DE = 1500
MAX_FIELD_GENES = 5000
LOGFC_THRESHOLD_BURDEN = 0.05
LOGFC_THRESHOLD_SERVICE_LOSS = -0.05
MIN_BURDEN_GENES = 20
MAX_BURDEN_GENES = 400
MIN_SERVICE_GENES = 10
MAX_SERVICE_GENES = 400

# Latent field.
LATENT_DIM = 8
LATERAL_PCS = 3

# Axis quality.
PHI_ENERGY_TOL = 0.12
PHI_ENERGY_BORDERLINE_TOL = 0.20
MIN_AXIS_COHEN_D = 0.35

# Plot.
MAKE_PLOTS = True
DPI = 260
POINT_SIZE = 30
POINT_ALPHA = 0.35
CENTROID_SIZE = 130
ARROW_LW = 1.8
SHARED_AXES_OVERVIEW = False

COND_ORDER = ["Young", "Aged", "Intervention"]
COND_DISPLAY = {"Young": "PBS->Young", "Aged": "PBS->Aged", "Intervention": "Umbilical sEV->Aged"}
COND_COLORS = {"Young": "#4876FF", "Aged": "#A9A9A9", "Intervention": "#FF6A6A"}


# =============================================================================
# 1. FIXED GENERALIZED EMERGENCE GEOMETRY TEMPLATE
# =============================================================================

PHI = (1.0 + math.sqrt(5.0)) / 2.0
PHI_INV = 1.0 / PHI
PHI_INV2 = PHI_INV ** 2

H4_SHELL_CENTERS = np.array([0.0, PHI_INV / 2.0, 0.5, PHI / 2.0], dtype=float)
H4_SHELL_LABELS = ["0", "phi_inv_over_2", "one_half", "phi_over_2"]

TEMPLATE = {
    "template_name": "H4_transposed_generalized_life_emergence_geometry",
    "phi": PHI,
    "phi_inverse": PHI_INV,
    "phi_inverse_square": PHI_INV2,
    "expected_energy_allocation": {
        "axial_energy_target": PHI_INV2,
        "lateral_energy_target": PHI_INV,
        "interpretation": "A good axial order parameter should often yield EA≈phi^-2 and EL≈phi^-1 in the Young+Aged reference field."
    },
    "H4_shell_centers": dict(zip(H4_SHELL_LABELS, H4_SHELL_CENTERS.tolist())),
    "complex_plane": "z = A + iL = rho exp(-i theta)",
    "axial_energy": "E_A = A^2 / (A^2 + L^2)",
    "lateral_energy": "E_L = L^2 / (A^2 + L^2)",
    "operators": ["covariance_mode_C", "axial_lateral_energy", "transition_like_Q_optional"],
}


# =============================================================================
# 2. GENERAL UTILITIES
# =============================================================================

def mkdir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def cap_list(items, cap):
    """Return all items when cap is None; otherwise return the first cap items."""
    items = list(items)
    if cap is None:
        return items
    return items[:int(cap)]


def save_json(obj: Any, path: str) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def clean_symbol(x: Any) -> Optional[str]:
    if pd.isna(x):
        return None
    s = str(x).strip()
    if s == "" or s.lower() in {"nan", "none", "na"}:
        return None
    return s


def canonical_gene(s: str) -> str:
    return str(s).strip().lower()


def zscore_vector(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    sd = np.nanstd(x)
    if not np.isfinite(sd) or sd < 1e-12:
        return np.zeros_like(x)
    return (x - np.nanmean(x)) / sd


def safe_mean_sparse(X) -> np.ndarray:
    m = X.mean(axis=0)
    if hasattr(m, "A1"):
        return m.A1
    return np.asarray(m).ravel()


def safe_var_sparse(X) -> np.ndarray:
    if sparse.issparse(X):
        mean = safe_mean_sparse(X)
        mean2 = safe_mean_sparse(X.power(2))
        return np.maximum(mean2 - mean ** 2, 0)
    arr = np.asarray(X)
    return np.nanvar(arr, axis=0)


def normalize_vec(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v)
    if not np.isfinite(n) or n < 1e-12:
        return np.zeros_like(v)
    return v / n


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    den = np.linalg.norm(a) * np.linalg.norm(b)
    if den < 1e-12:
        return np.nan
    return float(np.dot(a, b) / den)


def cohen_d(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2 or len(y) < 2:
        return np.nan
    vx = np.nanvar(x, ddof=1)
    vy = np.nanvar(y, ddof=1)
    pooled = math.sqrt(((len(x) - 1) * vx + (len(y) - 1) * vy) / max(len(x) + len(y) - 2, 1))
    if pooled < 1e-12:
        return np.nan
    return float((np.nanmean(y) - np.nanmean(x)) / pooled)


def robust_limits(x, y, qlow=0.01, qhigh=0.99, pad=0.08):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) == 0 or len(y) == 0:
        return (-1, 1), (-1, 1)
    x0, x1 = np.quantile(x, [qlow, qhigh])
    y0, y1 = np.quantile(y, [qlow, qhigh])
    if abs(x1 - x0) < 1e-9:
        x0 -= 1
        x1 += 1
    if abs(y1 - y0) < 1e-9:
        y0 -= 1
        y1 += 1
    return (x0 - (x1 - x0) * pad, x1 + (x1 - x0) * pad), (y0 - (y1 - y0) * pad, y1 + (y1 - y0) * pad)


def detect_col(df: pd.DataFrame, candidates: List[str], contains: Optional[List[str]] = None) -> Optional[str]:
    cols = list(df.columns)
    lower_map = {str(c).lower().strip(): c for c in cols}
    for cand in candidates:
        key = cand.lower().strip()
        if key in lower_map:
            return lower_map[key]
    if contains:
        for c in cols:
            low = str(c).lower()
            if all(term.lower() in low for term in contains):
                return c
    return None


# =============================================================================
# 3. ROBUST CSV READING + AGING GENESETS
# =============================================================================

def _read_text_with_encoding(path: str) -> Tuple[str, str]:
    encodings = ["utf-8-sig", "utf-8", "gbk", "latin1"]
    last_err = None
    for enc in encodings:
        try:
            with open(path, "r", encoding=enc, errors="replace") as f:
                return f.read(), enc
        except Exception as e:
            last_err = e
    raise RuntimeError(f"Could not read {path}: {last_err}")


def _guess_separator(text: str) -> str:
    first = text[:5000]
    counts = {",": first.count(","), "\t": first.count("\t"), ";": first.count(";")}
    return max(counts, key=counts.get)


def read_csv_robust(path: str) -> pd.DataFrame:
    text, enc = _read_text_with_encoding(path)
    sep = _guess_separator(text)

    # Try normal pandas first.
    for engine in ["c", "python"]:
        try:
            return pd.read_csv(path, sep=sep, encoding=enc, engine=engine, on_bad_lines="skip")
        except Exception:
            pass

    # Try quote-minimal.
    try:
        return pd.read_csv(
            path,
            sep=sep,
            encoding=enc,
            engine="python",
            quoting=csv.QUOTE_NONE,
            on_bad_lines="skip",
        )
    except Exception:
        pass

    # Last resort: manual split.
    lines = [ln for ln in text.splitlines() if ln.strip()]
    header = lines[0].split(sep)
    rows = []
    for ln in lines[1:]:
        parts = ln.split(sep)
        if len(parts) < len(header):
            parts += [""] * (len(header) - len(parts))
        rows.append(parts[:len(header)])
    return pd.DataFrame(rows, columns=header)


def map_to_adata_genes(genes: List[str], gene_map: Dict[str, str]) -> List[str]:
    out = []
    for g in genes:
        cg = canonical_gene(g)
        if cg in gene_map:
            out.append(gene_map[cg])
    return sorted(set(out))


def make_unique_gene_mapping(var_names: List[str]) -> Dict[str, str]:
    mapping = {}
    for g in var_names:
        cg = canonical_gene(g)
        if cg not in mapping:
            mapping[cg] = g
    return mapping


def load_cellage_mouse_genes(path: str) -> List[str]:
    if not os.path.exists(path):
        return []
    df = read_csv_robust(path)
    if len(df) == 0:
        return []

    symbol_col = detect_col(df, ["gene_name", "symbol", "gene symbol", "gene", "hgncid"], contains=["gene"])
    organism_col = detect_col(df, ["organism", "species"])
    if symbol_col is None:
        return []

    if organism_col is not None:
        org = df[organism_col].astype(str).str.lower()
        df = df[org.str.contains("mouse|mus musculus", regex=True, na=False)]

    genes = [clean_symbol(x) for x in df[symbol_col].tolist()]
    return sorted(set([g for g in genes if g]))


def load_genage_model_mouse_genes(path: str) -> List[str]:
    if not os.path.exists(path):
        return []
    df = read_csv_robust(path)
    if len(df) == 0:
        return []

    symbol_col = detect_col(df, ["symbol", "gene symbol", "gene", "gene name"], contains=["symbol"])
    organism_col = detect_col(df, ["organism", "species"])
    longevity_col = "longevity influence"

    if symbol_col is None:
        return []

    if organism_col is not None:
        org = df[organism_col].astype(str).str.lower()
        df = df[org.str.contains("mouse|mus musculus", regex=True, na=False)]
    
    df = df.loc[df[longevity_col]=='Anti-Longevity', :]
    genes = [clean_symbol(x) for x in df[symbol_col].tolist()]
    return sorted(set([g for g in genes if g]))


def fallback_mouse_aging_genes() -> List[str]:
    # Small transparent fallback set, used only if local database overlap is weak.
    return sorted(set([
        "Cdkn1a", "Cdkn2a", "Cdkn2b", "Trp53", "Mdm2", "Gadd45a", "Gadd45b",
        "Il1b", "Il6", "Tnf", "Ccl2", "Cxcl1", "Cxcl2", "Nfkb1", "Nfkbia",
        "Sod1", "Sod2", "Cat", "Gpx1", "Prdx1", "Txn1",
        "Mmp2", "Mmp3", "Mmp9", "Col1a1", "Col1a2", "Col3a1", "Fn1",
        "Tgfb1", "Serpine1", "Igfbp3", "Igfbp5", "Gdf15",
        "Bax", "Bcl2", "Casp3", "Casp8",
        "Atg5", "Atg7", "Becn1", "Map1lc3b", "Sqstm1",
        "Ppargc1a", "Sirt1", "Sirt3", "Foxo1", "Foxo3",
        "Lcn2", "Vcam1", "Icam1", "Fos", "Jun", "Egr1",
    ]))


def load_local_aging_genes(gene_map: Dict[str, str], out_dir: str) -> List[str]:
    raw = []
    raw += load_cellage_mouse_genes(CELLAGE_CSV)
    raw += load_genage_model_mouse_genes(GENAGE_MODEL_CSV)
    raw += fallback_mouse_aging_genes()

    mapped = map_to_adata_genes(raw, gene_map)
    pd.DataFrame({"aging_gene_mapped": mapped}).to_csv(os.path.join(out_dir, "LOCAL_mouse_aging_genes_mapped.csv"), index=False)
    return mapped



# =============================================================================
# 4. PUBLIC-SUPPORTED LEGACY TISSUE SERVICE GENE UNIVERSE
# =============================================================================

# These are the old successful service seeds, now grouped into interpretable
# physiological domains. Public databases are used to support/expand these seeds.
LEGACY_SERVICE_SEED_DOMAINS = {
    # =========================================================================
    # 1. 颗粒细胞亚型 (Granulosa cells)
    # =========================================================================
    "amh-high gran": {
        "amh_secretion": [
            "Amh", "Inhba", "Inhbb", "Fst"
        ],
        "estrogen_biosynthesis": [
            "Cyp19a1", "Hsd3b1", "Hsd17b1", "Star", "Cyp11a1"
        ],
        "follicle_growth_factor": [
            "Igf1", "Igf2", "Bmp15", "Gdf9", "Kitl"
        ],
        "fsh_response": [
            "Fshr", "Lhcgr", "Cyp19a1", "Ptgs2", "Inha"
        ],
        "oocyte_niche_support": [
            "Bmp6", "Bmp7", "Wnt2", "Wnt4", "Ctgf"
        ],
        'steroid_hormone_biosynthesis' : [
  "Star",        # 胆固醇转运 → 线粒体（限速步骤）
  "Cyp11a1",     # 胆固醇侧链裂解酶（激素合成第一步）
  "Hsd3b1",      # 3β-羟基类固醇脱氢酶
  "Hsd17b7",     # 17β-羟基类固醇脱氢酶7
  "Hsd17b12",    # 17β-羟基类固醇脱氢酶12
  "Cyp51",       # 甾醇14α-脱甲基酶（胆固醇合成）
  "Dhcr7",       # 7-脱氢胆固醇还原酶
  "Sqle",        # 角鲨烯环氧化酶
  "Fdps",        # 法尼基二磷酸合成酶
  "Lss"          # 羊毛甾醇合成酶
        ],
        'follicle_development_oocyte_support' : [
  "Amh",         # 抗米勒管激素（卵泡储备标志）⭐
  "Gdf9",        # 生长分化因子9（卵母细胞因子）⭐
  "Bmp6",        # 骨形态发生蛋白6
  "Bmp7",        # 骨形态发生蛋白7
  "Bmp8a",       # 骨形态发生蛋白8A
  "Dazl",        # 生殖细胞发育
  "Gdap2",       # 生殖细胞发育相关
  "Lgr4",        # LGR4受体（卵泡发育）
  "Lgr5",        # LGR5受体（卵泡干细胞）
  "Milt1",       # 卵母细胞成熟
  "Pou5f1",      # OCT4（生殖细胞多能性）
  "Sohlh1"       # 精卵发生螺旋环螺旋1
],
'inhibin_activin_tgfbeta_signaling' : [
  "Inhbb",       # 抑制素βB亚基 ⭐
  "Fst",         # 卵泡抑素 ⭐
  "Smad3",       # SMAD3 ⭐
  "Smad7",       # SMAD7（负调控）
  "Smurf1",      # SMAD泛素化调节因子1
  "Smurf2",      # SMAD泛素化调节因子2
  "Acvr1",       # 激活素受体1
  "Acvr1b",      # 激活素受体1B
  "Acvr2b",      # 激活素受体2B
  "Bmpr1b",      # BMP受体1B ⭐
  "Tgfb1",       # TGF-β1
  "Tgfb2",       # TGF-β2
  "Tgfb3"        # TGF-β3
],
'growth_factor_igf_signaling' : [
  "Igf1",        # 胰岛素样生长因子1 ⭐
  "Igf1r",       # IGF1受体 ⭐
  "Igfbp2",      # IGF结合蛋白2
  "Igfbp5",      # IGF结合蛋白5
  "Igfbp6",      # IGF结合蛋白6
  "Igfbp7",      # IGF结合蛋白7
  "Fgfr1",       # FGF受体1
  "Fgfr2",       # FGF受体2
  "Fgf9",        # FGF9
  "Fgf11"        # FGF11
],
'ovulation_luteinization_angiogenesis' : [
  "Ptgs2",       # 前列腺素合成酶2（排卵必需）⭐
  "Pgr",         # 孕激素受体 ⭐
  "Vegfa",       # 血管内皮生长因子A（黄体血管生成）⭐
  "Adamts1",     # 解聚素样金属蛋白酶1（组织重塑）
  "Adamts5",     # 解聚素样金属蛋白酶5
  "Adamts16",    # 解聚素样金属蛋白酶16
  "Adamts17",    # 解聚素样金属蛋白酶17
  "Ptgfr",       # 前列腺素F受体
  "Ptges",       # 前列腺素E合成酶
  "Ptgis",       # 前列腺素I2合成酶
  "Timp1",       # 基质金属蛋白酶抑制剂1
  "Mmp14"        # 基质金属蛋白酶14
],
'hormone_signaling_metabolism' : [
  "Foxo1",       # 叉头盒O1 ⭐
  "Foxo3",       # 叉头盒O3 ⭐
  "Pik3r1",      # PI3K调节亚基 ⭐
  "Pik3r2",      # PI3K调节亚基2
  "Pik3r3",      # PI3K调节亚基3
  "Pik3r4",      # PI3K调节亚基4
  "Pik3cb",      # PI3K催化亚基β
  "Pdpk1",       # PDK1
  "Mtor",        # mTOR ⭐
  "Irs2",        # 胰岛素受体底物2
  "Insr"         # 胰岛素受体
],
'wnt_notch_hedgehog_signaling' : [
  "Wnt4",        # Wnt配体4 ⭐
  "Wnt6",        # Wnt配体6
  "Wnt11",       # Wnt配体11
  "Notch1",      # Notch受体1
  "Notch2",      # Notch受体2
  "Ptch1",       # Patched1（Hedgehog受体）⭐
  "Ihh",         # 印度刺猬因子
  "Gli2",        # 胶质瘤相关癌基因2
  "Fzd2",        # Frizzled受体2
  "Fzd4",        # Frizzled受体4
  "Fzd5"         # Frizzled受体5
],
'granulosa_transcription_factors' : [
  "Foxl2",       # 叉头盒L2（颗粒细胞身份）⭐
  "Sox4",        # SOX4
  "Sox13",       # SOX13
  "Gata4",       # GATA4 ⭐
  "Nr5a2",       # SF-1/FTZ-F1 ⭐
  "Nr0b1",       # DAX-1
  "Nr2c2",       # 核受体2C2
  "Tcf3",        # TCF3
  "Tcf7l2",      # TCF7L2
  "Runx1",       # RUNX1
  "Runx3",       # RUNX3
  "Cebpa",       # C/EBPα
  "Cebpg",       # C/EBPγ
  "Egr2",        # EGR2
  "Egr3"         # EGR3
],
    },
    "inhba-high gran": {
        "inhibin_activin_signaling": [
            "Inhba", "Inhbb", "Fst", "Acvr1", "Acvr2a"
        ],
        "follicle_development": [
            "Fshr", "Lhcgr", "Cyp11a1", "Star", "Hsd3b1"
        ],
        "ovulation_priming": [
            "Ptgs2", "Pgr", "Egr1", "Jun", "Fos"
        ],
        "oocyte_maturation_support": [
            "Bmp15", "Gdf9", "Kitl", "Igf1", "Vegfa"
        ],
        "luteinization_transition": [
            "Pgr", "Vegfa", "Ptgs2", "Cyp11a1", "Star"
        ],
    # 1. 类固醇激素合成 (Steroidogenesis)
    "steroid_hormone_biosynthesis": [
        "Star", "Cyp11a1", "Hsd3b1", "Hsd17b4", "Hsd17b7",
        "Cyp2s1", "Cyp39a1"
    ],
    
    # 2. 抑制素/激活素/TGF-β信号 (Inhibin/Activin/TGF-beta Signaling)
    "inhibin_activin_signaling": [
        "Inhba", "Inhbb", "Fst", "Acvr1", "Acvr2a", "Acvr2b",
        "Smad3", "Smad4", "Smad5", "Smad7", "Smurf1", "Smurf2",
        "Tgfb2", "Tgfb3"
    ],
    
    # 3. 卵泡发育与FSH响应 (Follicle Development & FSH Response)
    "follicle_development_fsh_response": [
        "Amh", "Fst", "Lgr4", "Ccnd2", "Cdk4", "Cdk6",
        "Bmpr1b", "Bmp4", "Bmp6", "Bmp8a"
    ],
    
    # 4. 卵母细胞成熟与生长因子支持 (Oocyte Maturation & Growth Factor Support)
    "oocyte_maturation_growth_support": [
        "Gdf9", "Igf1", "Igf1r", "Kitl", "Vegfa",
        "Igfbp2", "Igfbp5", "Igfbp7", "Fgfr1", "Fgfr3"
    ],
    
    # 5. 排卵启动与黄体化 (Ovulation Priming & Luteinization)
    "ovulation_priming_luteinization": [
        "Ptgs2", "Pgr", "Ptgfr", "Ptger4",
        "Adamts1", "Adamts5", "Adamts9", "Adamts10"
    ],
    
    # 7. 激素信号与代谢调控 (Hormone Signaling & Metabolic Regulation)
    "hormone_signaling_metabolism": [
        "Foxo1", "Foxo3", "Pik3r1", "Pik3r3", "Pik3cb",
        "Pdpk1", "Mtor", "Rictor", "Rptor", "Irs2",
        "Insr", "Nr1h4"
    ],
    
    # 8. Wnt/Notch信号与卵泡发育 (Wnt/Notch Signaling & Follicle Development)
    "wnt_notch_follicle_development": [
        "Wnt2", "Wnt4", "Wnt6", "Wnt9a", "Wnt10b",
        "Fzd6", "Notch2", "Notch3"
    ],
    
    # 9. 颗粒细胞身份转录因子 (Granulosa Cell Identity Transcription Factors)
    "granulosa_identity_transcription": [
        "Foxl2", "Sox9", "Sox13", "Gata4", "Gata6",
        "Nr5a1", "Nr0b1", "Nr4a2", "Nr4a3",
        "Runx1", "Runx2", "Pbx2", "Pbx3"
    ],
    },

    # =========================================================================
    # 3. 膜细胞 (Theca cells)
    # =========================================================================
    "theca": {
        "androgen_biosynthesis": [
            "Cyp17a1", "Hsd3b1", "Star", "Cyp11a1", "Lhcgr"
        ],
        "theca_stroma_support": [
            "Col1a1", "Col3a1", "Dcn", "Fgf2", "Igf1"
        ],
        "follicle_theca_development": [
            "Lhcgr", "Fshr", "Cyp17a1", "Inha", "Inhbb"
        ],
        "theca_cell_recruitment": [
            "Pdgfra", "Pdgfb", "Kitl", "Cxcl12", "Ccl2"
        ],
        "lipid_metabolism": [
            "Fabp3", "Fabp4", "Acaca", "Fasn", "Plin1"
        ],
    # 1. 雄激素合成 (Androgen Biosynthesis)
    "androgen_biosynthesis": [
        "Cyp17a1", "Hsd3b1", "Star", "Cyp11a1", "Cyp51",
        "Hsd17b10", "Hsd11b2", "Dhcr7", "Sqle", "Fdps",
        "Hmgcs1", "Idi1", "Mvd", "Pmvk", "Por"
    ],
    
    # 2. 类固醇生成调控 (Steroidogenesis Regulation)
    "steroidogenesis_regulation": [
        "Nr5a1", "Nr5a2", "Nr0b1", "Nr1h4", "Sf1",
        "Prkar1a", "Prkar2b", "Prkacb", "Prkaca", "Prkag1",
        "Prkab1", "Prkab2", "Prkag2"
    ],
    
    # 3. LH信号与受体 (LH Signaling & Receptors)
    "lh_signaling_receptors": [
        "Lhcgr", "Pgr", "Ptger4", "Ptgfr", "Ptgis",
        "Ptges", "Ptges2", "Ptges3", "Ptger1", "Cyp11a1"
    ],
    
    # 4. 生长因子与IGF信号 (Growth Factors & IGF Signaling)
    "growth_factor_igf_signaling": [
        "Igf1", "Igf1r", "Igfbp2", "Igfbp3", "Igfbp5",
        "Igfbp6", "Igfbp7", "Fgfr1", "Fgfr2", "Fgfr4",
        "Fgf7", "Fgf9", "Fgf11", "Fgf18", "Pdgfa",
        "Pdgfb", "Pdgfra", "Pdgfc", "Kit", "Kitl"
    ],
    
    # 5. 卵泡发育与膜细胞分化 (Follicle Development & Theca Differentiation)
    "follicle_development_theca_differentiation": [
        "Inhba", "Inhbb", "Fst", "Amh", "Gdf9",
        "Bmp6", "Bmp4", "Bmpr1a", "Bmpr2", "Acvr1",
        "Acvr2a", "Acvr2b", "Smad2", "Smad3", "Smad5",
        "Smad7", "Smad9", "Tgfb1", "Tgfb3", "Tgfbr2"
    ],
    
    # 6. Wnt/Notch/Hedgehog信号 (Wnt/Notch/Hedgehog Signaling)
    "wnt_notch_hedgehog_signaling": [
        "Wnt4", "Wnt6", "Wnt9a", "Wnt10a", "Wnt10b",
        "Wnt11", "Wnt16", "Fzd1", "Fzd2", "Fzd4",
        "Fzd5", "Fzd6", "Dvl1", "Dvl2", "Dvl3",
        "Notch1", "Notch2", "Notch3", "Notch4", "Jag1",
        "Jag2", "Ptch1", "Ptch2", "Gli1", "Gli3",
        "Ihh", "Smo", "Sufu"
    ],
    
    # 9. 脂质代谢与胆固醇转运 (Lipid Metabolism & Cholesterol Transport)
    "lipid_metabolism_cholesterol_transport": [
        "Acsl1", "Acsl3", "Acsl4", "Acadm", "Acadl",
        "Acads", "Acadvl", "Acot1", "Acot13", "Acot9",
        "Acly", "Acox1", "Acox3", "Cpt1a", "Cpt1b",
        "Cpt1c", "Cpt2", "Fasn", "Elovl1", "Elovl6",
        "Scd1", "Scd2", "Fabp4", "Fabp5", "Plin1",
        "Plin2", "Plin3", "Plin4", "Plin5"
    ],
    
    # 10. 转录因子与膜细胞身份 (Transcription Factors & Theca Identity)
    "theca_transcription_factors": [
        "Foxo1", "Foxo3", "Foxo4", "Foxc1", "Foxm1",
        "Foxp2", "Foxp4", "Gata4", "Gata6", "Sox4",
        "Sox7", "Sox8", "Sox9", "Sox11", "Sox13",
        "Runx1", "Runx2", "Runx3", "Cebpa", "Cebpe",
        "Cebpz", "Klf2", "Klf4", "Klf5", "Klf6",
        "Klf7", "Klf9", "Klf12", "Klf13", "Klf16"
    ],
    },

    # =========================================================================
    # 4. 基质/成纤维细胞 (Fibroblast / Stroma)
    # =========================================================================
    "fibro": {
        "collagen_organization": [
            "Col1a1", "Col3a1", "Col4a1", "Fn1", "Eln"
        ],
        "extracellular_matrix_remodeling": [
            "Lox", "Dcn", "Lum", "Mmp2", "Timp1"
        ],
        "stromal_growth_factors": [
            "Fgf2", "Igf1", "Tgfb1", "Ctgf", "Pdgfa"
        ],
        "cytoskeleton_organization": [
            "Vim", "Acta2", "Tagln", "Des", "Actb"
        ],
        "stromal_cell_signaling": [
            "Cxcl12", "Sfrp1", "Wnt2", "Wnt4", "Bmp2"
        ],
    # 1. 细胞外基质合成与组装 (ECM Synthesis & Assembly)
    "ecm_synthesis_assembly": [
        "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2",
        "Col4a3", "Col4a4", "Col5a1", "Col5a2", "Col5a3",
        "Col6a2", "Col7a1", "Col8a1", "Col11a1", "Col13a1",
        "Col15a1", "Col16a1", "Col18a1", "Col20a1", "Col25a1",
        "Col26a1", "Col9a2", "Col9a3", "Fbn1", "Fbn2",
        "Fn1", "Eln", "Lama1", "Lama2", "Lama4",
        "Lama5", "Lamc1", "Lamc3", "Nid1", "Nid2",
        "Sparc", "Postn", "Tnc", "Thbs4", "Thbs1",
        "Vcan", "Ptn", "Agrn", "Mfap2", "Mfap5",
        "Mfge8", "Fgl2", "Fstl1", "Fstl3", "Sfrp1",
        "Sfrp2", "Sfrp4"
    ],
    
    # 2. ECM重塑与交联 (ECM Remodeling & Crosslinking)
    "ecm_remodeling_crosslinking": [
        "Lox", "Loxl2", "Loxl3", "Mmp2", "Mmp11",
        "Mmp14", "Mmp15", "Mmp17", "Mmp19", "Mmp25",
        "Timp1", "Timp3", "Adamts1", "Adamts4", "Adamts5",
        "Adamts6", "Adamts7", "Adamts9", "Adamts10", "Adamts14",
        "Adamts15", "Adamts17", "Adamtsl2", "Adamtsl4", "Adamtsl5",
        "Serpine1", "Serpine2", "Serpinh1", "Serpinb6a", "Serpinf1",
        "Plau", "Platr14", "Pai1", "Pai2"
    ],
    
    # 3. 生长因子与细胞因子信号 (Growth Factors & Cytokines)
    "growth_factors_cytokines": [
        "Igf1", "Igf1r", "Igfbp2", "Igfbp3", "Igfbp5",
        "Igfbp6", "Igfbp7", "Fgf1", "Fgf2", "Fgf7",
        "Fgf9", "Fgf11", "Fgf18", "Fgfr1", "Fgfr2",
        "Fgfr3", "Fgfr4", "Pdgfa", "Pdgfb", "Pdgfrb",
        "Pdgfc", "Vegfa", "Vegfb", "Vegfc", "Vegfd",
        "Kdr", "Flt1", "Kit", "Kitl", "Bmp1",
        "Bmp2k", "Bmp3", "Bmp4", "Bmp6", "Bmp7",
        "Bmpr1b", "Bmpr2", "Tgfb1", "Tgfb3", "Tgfbr2",
        "Tgfbr3", "Csf1r", "Csf2ra", "Il1b", "Il1rn",
        "Il6", "Il10", "Il11", "Il19", "Il33"
    ],
    
    # 4. TGF-β/BMP信号通路 (TGF-beta/BMP Signaling)
    "tgfbeta_bmp_signaling": [
        "Smad2", "Smad3", "Smad7", "Smad9", "Smurf1",
        "Smurf2", "Ski", "Skil", "Tgfb1", "Tgfb3",
        "Tgfbr1", "Tgfbr2", "Acvr1", "Acvr2a", "Bmpr1b",
        "Bmpr2", "Inhba", "Inhbb", "Fst", "Lefty1",
        "Lefty2", "Nodal", "Gdf11", "Gdf15", "Bmp4",
        "Bmp6", "Bmp7"
    ],
    
    # 6. 基质金属蛋白酶及其调控 (MMPs & Regulation)
    "mmp_regulation": [
        "Mmp2", "Mmp11", "Mmp14", "Mmp15", "Mmp17",
        "Mmp19", "Mmp25", "Timp1", "Timp3", "Adamts1",
        "Adamts4", "Adamts5", "Adamts6", "Adamts7", "Adamts9",
        "Adamts10", "Adamts14", "Adamts15", "Adamts17", "Adamtsl2",
        "Adamtsl4", "Adamtsl5", "Phex", "Enpp1", "Enpp2",
        "Enpp4", "Enpp6", "Pappa", "Papss1", "Papss2"
    ],
    
    # 7. 成纤维细胞活化与收缩 (Fibroblast Activation & Contraction)
    "fibroblast_activation_contraction": [
        "Acta2", "Actg1", "Actn1", "Actn3", "Actn4",
        "Tagln", "Tagln2", "Myh9", "Myh10", "Myh11",
        "Myh14", "Myl6", "Myl9", "Myl12a", "Myl12b",
        "Myo1c", "Myo1e", "Myo10", "Myo18a", "Myo19",
        "Vim", "Des", "Smtn", "Smtnl2", "Tpm1",
        "Tpm2", "Tpm3", "Tpm4", "Cald1", "Calm1",
        "Calm2", "Mprip", "Rock1", "Rock2", "Arhgef5",
        "Arhgef7", "Arhgef11", "Arhgef12", "Arhgef17", "Arhgef18"
    ],
    
    # 8. Wnt/Notch/Hedgehog信号 (Wnt/Notch/Hedgehog Signaling)
    "wnt_notch_hedgehog_signaling": [
        "Wnt2", "Wnt4", "Wnt5a", "Wnt6", "Wnt9a",
        "Wnt10a", "Wnt10b", "Wnt11", "Fzd1", "Fzd2",
        "Fzd4", "Fzd5", "Fzd6", "Fzd8", "Dvl1",
        "Dvl2", "Dvl3", "Lrp5", "Lrp6", "Notch1",
        "Notch2", "Notch3", "Notch4", "Jag1", "Jag2",
        "Dll1", "Dll4", "Hes1", "Hey1", "Hey2",
        "Heyl", "Ptch1", "Ptch2", "Gli1", "Gli2",
        "Gli3", "Smo", "Ihh", "Shh", "Hhip"
    ],
    
    # 9. 基质细胞身份与分化 (Stromal Identity & Differentiation)
    "stromal_identity_differentiation": [
        "Pdgfra", "Pdgfrb", "Cd34", "Cd44", "Cd90",
        "Cd105", "Cd146", "Cd248", "Dcn", "Lum",
        "Ogn", "Omd", "Aspn", "Fmod", "Prelp",
        "Mfap4", "Mfap5", "S100a4", "S100a6", "S100a10",
        "S100a16", "P4ha1", "P4ha2", "P4hb", "Lox",
        "Loxl2", "Vim", "Des", "Grem1", "Grem2",
        "Nog", "Chrdl1", "Chrdl2", "Tcf7l2", "Tcf4",
        "Foxl1", "Foxc1", "Foxc2", "Sox9", "Sox11"
    ],
    },

    # =========================================================================
    # 5. 内皮细胞 (Endothelial cells)
    # =========================================================================
    "endo": {
        "angiogenesis": [
            "Pecam1", "Kdr", "Vwf", "Cd34", "Eng"
        ],
        "vascular_development": [
            "Vegfa", "Vegfb", "Angpt1", "Angpt2", "Tie1"
        ],
        "endothelial_barrier": [
            "Cdh5", "Ocln", "Tjp1", "Icam1", "Vcam1"
        ],
        "blood_vessel_morphogenesis": [
            "Nrp1", "Ephb4", "Efnb2", "Smad1", "Hoxa3"
        ],
        "lymphatic_development": [
            "Lyve1", "Prox1", "Pdpn", "Flt4", "Vegfc"
        ],
    # 1. 血管生成与血管发育 (Angiogenesis & Vascular Development)
    "angiogenesis_vascular_development": [
        "Vegfa", "Vegfc", "Vegfd", "Kdr", "Flt1",
        "Nrp1", "Nrp2", "Angpt1", "Angpt2", "Tek",
        "Tie1", "Ephb2", "Ephb4", "Efnb2", "Efna2",
        "Efna3", "Efna4", "Efna5", "Pecam1", "Cdh5",
        "Esam", "Eng", "Emcn", "Vwf", "F8",
        "Plg", "Plau", "Plat", "Serpine1", "Serpine2",
        "Mmp2", "Mmp14", "Mmp15", "Mmp16", "Adamts1",
        "Adamts4", "Adamts5", "Adamts9", "Adamts10", "Adamts17",
        "Adamtsl2", "Adamtsl4", "Timp1", "Timp2", "Timp3"
    ],
    
    # 2. 内皮屏障与通透性 (Endothelial Barrier & Permeability)
    "endothelial_barrier_permeability": [
        "Cldn5", "Cldn12", "Cldn34c1", "Ocln", "Tjp1",
        "Tjp2", "Jam2", "Jam3", "F11r", "Esam",
        "Pecam1", "Cdh5", "Icam1", "Icam2", "Icam4",
        "Vcam1", "Selp", "Sele", "P-selectin", "E-selectin"
    ],
    
    # 3. 血管生成信号与生长因子 (Angiogenic Signaling & Growth Factors)
    "angiogenic_signaling_growth_factors": [
        "Pdgfb", "Pdgfrb", "Pdgfra", "Fgf1", "Fgf2",
        "Fgf7", "Fgf9", "Fgf18", "Fgfr1", "Fgfr2",
        "Fgfr3", "Fgfr4", "Igf1", "Igf1r", "Igfbp2",
        "Igfbp3", "Igfbp5", "Igfbp6", "Igfbp7", "Hbegf",
        "Egf", "Egfr", "Tgfb1", "Tgfb2", "Tgfb3",
        "Tgfbr1", "Tgfbr2", "Bmp2", "Bmp4", "Bmp6",
        "Bmp7", "Bmpr1a", "Bmpr1b", "Bmpr2", "Acvr1",
        "Acvr1b", "Acvr2a", "Acvr2b", "Smad1", "Smad5",
        "Smad9", "Smad7", "Smurf1", "Smurf2"
    ],
    
    # 5. 血管张力调控与收缩 (Vascular Tone & Contraction)
    "vascular_tone_contraction": [
        "Edn1", "Ednra", "Ednrb", "Adrb1", "Adrb2",
        "Adcy4", "Adcy5", "Adcy7", "Adcy9", "Adcy10",
        "Gucy1a1", "Gucy1a2", "Gucy1b1", "Gucy1b2", "Npr1",
        "Npr2", "Npr3", "Nos3", "Nos1ap", "Ace",
        "Ace2", "Agt", "Agtr1a", "Agtr2", "Ptgir",
        "Ptger4", "Ptgfr", "Cav1", "Caveolin1", "Cav2"
    ],
    
    # 6. 凝血与纤溶 (Coagulation & Fibrinolysis)
    "coagulation_fibrinolysis": [
        "Vwf", "F8", "F10", "Plg", "Plau",
        "Plat", "Serpine1", "Serpine2", "Timp1", "Timp2",
        "Timp3", "Mmp2", "Mmp14", "Adamts1", "Adamts4",
        "Adamts5", "Adamts9", "Adamts10", "Adamts17"
    ],
    
    # 7. 内皮细胞迁移与趋化 (Endothelial Migration & Chemotaxis)
    "endothelial_migration_chemotaxis": [
        "Cxcl12", "Cxcl10", "Cxcl9", "Cxcl14", "Cxcr4",
        "Ccr2", "Ccr5", "Ccl2", "Ccl4", "Ccl7",
        "Ccl9", "Ccl25", "Ccl27a", "S1pr1", "S1pr2",
        "S1pr3", "Sphk1", "Sphk2", "Vegfa", "Vegfc",
        "Pdgfb", "Angpt1", "Angpt2", "Kitl", "Kit"
    ],
    
    # 8. 血管完整性维持 (Vascular Integrity Maintenance)
    "vascular_integrity_maintenance": [
        "Angpt1", "Angpt2", "Tek", "Tie1", "Vegfa",
        "Vegfc", "Kdr", "Flt1", "Nrp1", "Nrp2",
        "Cdh5", "Pecam1", "Esam", "Eng", "Emcn",
        "Vwf", "Jam2", "Jam3", "F11r", "Cldn5"
    ],
    
    # 9. 内皮细胞身份与分化 (Endothelial Identity & Differentiation)
    "endothelial_identity_differentiation": [
        "Pecam1", "Cdh5", "Vwf", "Eng", "Emcn",
        "Esam", "Kdr", "Flt1", "Tek", "Tie1",
        "Sox4", "Sox5", "Sox6", "Sox7", "Sox8",
        "Sox9", "Sox11", "Sox12", "Sox13", "Sox17",
        "Sox18", "Foxc1", "Foxc2", "Foxf1", "Foxl2",
        "Foxm1", "Foxo1", "Foxo3", "Gata2", "Gata4",
        "Gata6", "Etv2", "Erg", "Fli1", "Tie2"
    ],
    
    # 10. 淋巴管生成 (Lymphangiogenesis)
    "lymphangiogenesis": [
        "Vegfc", "Vegfd", "Flt4", "Nrp2", "Prox1",
        "Lyve1", "Pdpn", "Podoplanin", "Ccl21", "S1pr1"
    ],
    
    # 11. 血管生成调控与负反馈 (Angiogenesis Regulation & Negative Feedback)
    "angiogenesis_regulation_negative": [
        "Thbs1", "Thbs2", "Thbs4", "Tsp1", "Tsp2",
        "Timp1", "Timp2", "Timp3", "Serpine1", "Serpine2",
        "Serpinf1", "Pai1", "Pai2", "Angpt2", "Vegfb",
        "Vegfd", "Sfrp1", "Sfrp2", "Sfrp4", "Dkk1",
        "Dkk2", "Dkk3", "Sost", "Sostdc1", "Wnt5a"
    ],
    },

    # =========================================================================
    # 6. 上皮细胞 (Epithelial cells)
    # =========================================================================
    "epi": {
        "epithelial_morphogenesis": [
            "Krt8", "Krt18", "Krt19", "Ocln", "Cldn1"
        ],
        "cell_adhesion": [
            "Cdh1", "Ctnna1", "Ctnnb1", "Jup", "Dsp"
        ],
        "surface_epithelium_maintenance": [
            "Msx1", "Msx2", "Wnt4", "Wnt7a", "Rspo1"
        ],
        "epithelial_polarity": [
            "Crb1", "Crb2", "Pard3", "Pard6a", "Prkcz"
        ],
        "epithelial_development": [
            "Sox9", "Gata4", "Wt1", "Foxl2", "Dkk1"
        ],
    # 1. 细胞粘附与连接 (Cell Adhesion & Junctions)
    "cell_adhesion_junctions": [
        "Cdh5", "Cdh13", "Cdh24", "Ctnnb1", "Ctnna1",
        "Ctnna2", "Ctnnd1", "Jup", "Dsp", "Pkp2",
        "Pkp4", "Dsg2", "Dsc2", "Dsc3", "Cldn1",
        "Cldn12", "Cldn34c1", "Ocln", "Tjp1", "Tjp2",
        "Jam2", "Jam3", "F11r", "Icam1", "Icam2",
        "Icam4", "Vcam1", "Esam", "Pecam1", "Cadherin"
    ],
    
    # 2. 细胞骨架与形态 (Cytoskeleton & Morphology)
    "cytoskeleton_morphology": [
        "Actg1", "Actg2", "Acta2", "Actn1", "Actn4",
        "Vim", "Des", "Krt8", "Krt10", "Krt15",
        "Krt79", "Tpm1", "Tpm2", "Tpm3", "Tpm4",
        "Myh9", "Myh10", "Myh11", "Myh14", "Myl9",
        "Myl12a", "Myl12b", "Tagln", "Cald1", "Calm1",
        "Calm2", "Ezr", "Rdx", "Msn", "Vcl"
    ],
    
    # 3. 上皮发育与分化 (Epithelial Development & Differentiation)
    "epithelial_development_differentiation": [
        "Sox2", "Sox4", "Sox5", "Sox6", "Sox7",
        "Sox8", "Sox9", "Sox11", "Sox12", "Sox13",
        "Sox17", "Sox18", "Foxa1", "Foxa2", "Foxa3",
        "Foxc1", "Foxc2", "Foxf1", "Foxl2", "Foxm1",
        "Foxo1", "Foxo3", "Foxp1", "Foxp2", "Foxp4",
        "Gata2", "Gata3", "Gata4", "Gata6", "Klf4",
        "Klf5", "Klf6", "Klf7", "Klf11", "Klf12"
    ],
    
    # 5. 生长因子与信号 (Growth Factors & Signaling)
    "growth_factors_signaling": [
        "Igf1", "Igf1r", "Igfbp2", "Igfbp3", "Igfbp5",
        "Igfbp6", "Igfbp7", "Fgf1", "Fgf2", "Fgf7",
        "Fgf9", "Fgf15", "Fgf18", "Fgf21", "Fgfr1",
        "Fgfr2", "Fgfr3", "Fgfr4", "Egf", "Egfr",
        "Hbegf", "Areg", "Ereg", "Bmp1", "Bmp2",
        "Bmp3", "Bmp4", "Bmp6", "Bmp7", "Bmpr1a",
        "Bmpr1b", "Bmpr2", "Tgfb1", "Tgfb2", "Tgfb3",
        "Tgfbr1", "Tgfbr2", "Tgfbr3", "Acvr1", "Acvr1b",
        "Acvr2a", "Acvr2b", "Inhba", "Inhbb", "Fst"
    ],
    
    # 6. 细胞极性 (Cell Polarity)
    "cell_polarity": [
        "Pard3", "Pard3b", "Pard6a", "Pard6b", "Crb1",
        "Crb2", "Crb3", "Prkcz", "Prkci", "Cdc42",
        "Rhoa", "Rac1", "Cdc42bpa", "Cdc42bpb", "Cdc42bpg",
        "Arhgef7", "Arhgef11", "Arhgef12", "Arhgef17", "Arhgef18"
    ],
    
    # 7. 上皮屏障功能 (Epithelial Barrier Function)
    "epithelial_barrier_function": [
        "Ocln", "Cldn1", "Cldn5", "Cldn12", "Cldn34c1",
        "Tjp1", "Tjp2", "Jam2", "Jam3", "F11r",
        "Cdh1", "Cdh2", "Cdh5", "Epcam", "Muc1",
        "Muc13", "Muc3a", "Muc16", "Muc20", "Glycam1"
    ],
    
    # 9. 上皮细胞身份标志 (Epithelial Identity Markers)
    "epithelial_identity_markers": [
        "Krt8", "Krt10", "Krt15", "Krt79", "Epcam",
        "Cdh1", "Cdh2", "Cd24a", "Cd44", "Cd34",
        "Sdc1", "Sdc2", "Sdc3", "Sdc4", "Muc1",
        "Muc13", "Claudin", "Occludin", "Zo-1", "Zo-2"
    ],
    
    # 11. 前列腺素与脂质信号 (Prostaglandin & Lipid Signaling)
    "prostaglandin_lipid_signaling": [
        "Ptgs1", "Ptgs2", "Ptges", "Ptgfr", "Ptger4",
        "Ptgir", "Ptgis", "Ptgds", "Ptgr1", "Ptprf",
        "Aco1", "Acsl3", "Acsl5", "Acsl6", "Fads1",
        "Fads2", "Fads3", "Fads6", "Elovl5", "Elovl6",
        "Scd1", "Scd2", "Soat1", "Lipe", "Pnpla2"
    ],
    
    # 12. 细胞迁移与运动 (Cell Migration & Motility)
    "cell_migration_motility": [
        "Cxcl12", "Cxcr4", "Ccl2", "Ccl5", "Ccl7",
        "Vegfa", "Vegfb", "Pdgfb", "Pdgfrb", "Fgf2",
        "Fgfr1", "Hbegf", "Egfr", "Tgfb1", "Mmp2",
        "Mmp9", "Mmp14", "Adamts1", "Adamts5", "Adamts9",
        "Rhoa", "Rac1", "Cdc42", "Arhgef7", "Arhgef12"
    ]
    },

    # =========================================================================
    # 7. 巨噬细胞 (Macrophages)
    # =========================================================================
    "macro": {
        "phagocytosis": [
            "Adgre1", "Csf1r", "Cd68", "Lyz2", "Marco"
        ],
        "antigen_presentation": [
            "H2-Aa", "H2-Ab1", "H2-Eb1", "Cd74", "Ciita"
        ],
        "macrophage_activation": [
            "Il1b", "Il6", "Tnf", "Nfkb1", "Nos2"
        ],
        "anti_inflammatory_response": [
            "Arg1", "Chil3", "Tgfb1", "Il10", "Mrc1"
        ],
        "chemokine_production": [
            "Ccl2", "Ccl3", "Ccl4", "Cxcl1", "Cxcl2"
        ],
    # 1. 吞噬作用与抗原呈递 (Phagocytosis & Antigen Presentation)
    "phagocytosis_antigen_presentation": [
        "Adgre1", "Csf1r", "Cd68", "Lyz2", "Marco",
        "Mrc1", "Cd14", "Cd34", "Cd40", "Cd86",
        "Cd83", "Cd74", "H2-Aa", "H2-Ab1", "H2-Eb1",
        "H2-K1", "H2-Q6", "H2-Q7", "H2-DMb1", "Ciita",
        "C1qa", "C1qb", "C1qbp", "C1qtnf1", "C1qtnf7",
        "C3ar1", "C5ar1", "Cfh", "Cfi", "Cfb"
    ],
    
    # 2. 巨噬细胞活化 (Macrophage Activation)
    "macrophage_activation": [
        "Il1a", "Il1b", "Il1rn", "Il6", "Il10",
        "Il12b", "Il15", "Il18", "Il27", "Tnf",
        "Tnfrsf1a", "Tnfrsf1b", "Tnfrsf9", "Tnfrsf18", "Tnfrsf21",
        "Tnfrsf22", "Tnfrsf23", "Tnfsf4", "Tnfsf9", "Tnfsf10",
        "Tnfsf15", "Ifih1", "Ifi204", "Ifi207", "Ifi211",
        "Ifi35", "Ifi47", "Ifi203", "Ifi205", "Ifi208",
        "Irf1", "Irf3", "Irf4", "Irf7", "Irf8",
        "Irf9", "Stat1", "Stat2", "Stat3", "Stat4",
        "Stat5a", "Stat5b", "Nfkb1", "Nfkb2", "Nfkbia",
        "Nfkbib", "Nfkbiz", "Rel", "Relb", "Rela"
    ],
    
    # 3. 炎症反应与趋化因子 (Inflammatory Response & Chemokines)
    "inflammation_chemokines": [
        "Ccl2", "Ccl3", "Ccl4", "Ccl5", "Ccl7",
        "Ccl9", "Ccl12", "Ccl22", "Ccl27a", "Cxcl1",
        "Cxcl2", "Cxcl3", "Cxcl9", "Cxcl10", "Cxcl16",
        "Cxcr3", "Cxcr4", "Ccr1", "Ccr2", "Ccr3",
        "Ccr5", "Ccr7", "Ccr9", "Ccr10", "Ccrl2",
        "S1pr1", "S1pr2", "S1pr3", "Sphk1", "Sphk2"
    ],
    
    # 4. 抗炎与组织修复 (Anti-inflammatory & Tissue Repair)
    "anti_inflammatory_tissue_repair": [
        "Arg1", "Arg2", "Chil3", "Chil4", "Mrc1",
        "Tgfb1", "Tgfb2", "Tgfb3", "Tgfbr1", "Tgfbr2",
        "Il10", "Il10ra", "Il10rb", "Il4ra", "Il13ra1",
        "Il13ra2", "Tim3", "Lag3", "Pdcd1", "Pdcd1lg2",
        "Cd274", "Vtcn1", "Axl", "Mertk", "Tyro3",
        "Lgals1", "Lgals3", "Lgals9", "Socs1", "Socs2",
        "Socs3", "Socs4", "Socs5", "Socs6", "Socs7"
    ],
    
    # 5. 细胞因子信号与JAK-STAT (Cytokine Signaling & JAK-STAT)
    "cytokine_signaling_jak_stat": [
        "Il1a", "Il1b", "Il1rn", "Il6", "Il6st",
        "Il10", "Il12b", "Il15", "Il18", "Il27",
        "Tnf", "Tnfrsf1a", "Tnfrsf1b", "Ifngr1", "Ifngr2",
        "Il2ra", "Il2rb", "Il2rg", "Il3ra", "Il4ra",
        "Il7r", "Il15ra", "Il21r", "Jak1", "Jak2",
        "Jak3", "Tyk2", "Stat1", "Stat2", "Stat3",
        "Stat4", "Stat5a", "Stat5b", "Stat6", "Socs1",
        "Socs3", "Cish", "Pias1", "Pias2", "Pias3"
    ],
    
    # 6. 模式识别与TLR信号 (Pattern Recognition & TLR Signaling)
    "pattern_recognition_tlr_signaling": [
        "Tlr2", "Tlr3", "Tlr4", "Tlr7", "Tlr8",
        "Tlr9", "Tlr12", "Tlr13", "Myd88", "Mal",
        "Ticam1", "Ticam2", "Traf6", "Traf3", "Traf1",
        "Irak1", "Irak2", "Irak3", "Irak4", "Map3k7",
        "Map3k8", "Mapk1", "Mapk3", "Mapk8", "Mapk9",
        "Mapk11", "Mapk12", "Mapk13", "Mapk14", "Nfkb1",
        "Nfkb2", "Rela", "Rel", "Relb", "Nfkbia",
        "Nfkbib", "Nfkbie", "Nfkbiz", "IkBKE", "Ikbkg"
    ],
    
    # 7. 补体系统 (Complement System)
    "complement_system": [
        "C1qa", "C1qb", "C1qc", "C2", "C3ar1",
        "C4a", "C4b", "C5ar1", "C5a", "C6",
        "C7", "C8a", "C8b", "C8g", "C9",
        "Cfh", "Cfi", "Cfb", "Cfd", "Cfp",
        "Serpina5", "Serpina6", "Serping1", "Serpinb1", "Serpinb2"
    ],
    
    # 8. 溶酶体与杀菌 (Lysosomal & Bactericidal)
    "lysosomal_bactericidal": [
        "Lyz2", "Lyz1", "Lgals3", "Lgals9", "Lgalsl",
        "Ctsb", "Ctsc", "Ctsd", "Ctse", "Ctsg",
        "Ctsh", "Ctsk", "Ctsl", "Ctss", "Ctsw",
        "Ctsz", "Mpo", "Elane", "Prtn3", "Camp",
        "Defb1", "Defb2", "Defb4", "Defb6", "Defb14",
        "Defa1", "Defa4", "Defa5", "Defa6", "Defa7"
    ],
    
    # 9. 清道夫受体与脂质摄取 (Scavenger Receptors & Lipid Uptake)
    "scavenger_receptors_lipid_uptake": [
        "Msr1", "Marco", "Cd36", "Scarb1", "Scarb2",
        "Scarf1", "Scarf2", "Stabilin1", "Stabilin2", "Olr1",
        "Lox1", "Cd68", "Cxcl16", "Dab2", "Apoe",
        "Apoa1", "Apoc1", "Apoc2", "Apoc4", "Apoa4",
        "Ldlr", "Lrp1", "Lrp2", "Lrp4", "Vldlr"
    ],
    
    # 10. 巨噬细胞迁移与粘附 (Macrophage Migration & Adhesion)
    "macrophage_migration_adhesion": [
        "Itga5", "Itgav", "Itgb1", "Itgb2", "Itgb3",
        "Itgb4", "Itgb5", "Itgb7", "Itgb8", "Icam1",
        "Icam2", "Vcam1", "Cxcl12", "Cxcr4", "Ccl2",
        "Ccl5", "Ccr2", "Ccr5", "S1pr1", "S1pr2",
        "S1pr3", "Dock2", "Rac1", "Rac2", "Rhoa",
        "Arhgef1", "Arhgef2", "Arhgef4", "Arhgef5", "Arhgef6"
    ],
    
    # 12. 凋亡与清除 (Apoptosis & Clearance)
    "apoptosis_clearance": [
        "Bax", "Bcl2", "Bcl2l1", "Bcl2l11", "Bcl2a1a",
        "Bcl2a1b", "Bcl2a1d", "Mcl1", "Casp1", "Casp3",
        "Casp4", "Casp6", "Casp7", "Casp8", "Casp9",
        "Casp12", "Casp14", "Fadd", "Fas", "Fasl",
        "Tnf", "Tnfrsf1a", "Tnfrsf1b", "Tnfsf10", "Trail",
        "Aif1", "Aifm1", "Aifm2", "Aifm3", "Apaf1",
        "Cycs", "Cflar", "Nod1", "Nod2", "Nlrp3"
    ],
    
    # 13. 精氨酸代谢 (Arginine Metabolism)
    "arginine_metabolism": [
        "Arg1", "Arg2", "Nos1", "Nos2", "Nos3",
        "Odc1", "Odc2", "Smo", "Gls", "Gls2",
        "Glul", "Glud1", "Glud2", "Agl", "Agmat"
    ]
    },

    # =========================================================================
    # 8. B细胞 (B cells)
    # =========================================================================
    "b": {
        "b_cell_activation": [
            "Ms4a1", "Cd79a", "Cd79b", "Cd19", "Cd22"
        ],
        "antibody_production": [
            "Ighm", "Ighd", "Jchain", "Xbp1", "Pax5"
        ],
        "plasma_cell_differentiation": [
            "Prdm1", "Xbp1", "Irf4", "Blimp1", "Cd38"
        ],
        "antigen_presentation_mhc_ii": [
            "H2-Aa", "H2-Ab1", "H2-Eb1", "Cd74", "Ciita"
        ],
        "b_cell_homeostasis": [
            "Bank1", "Cd22", "Siglec1", "Siglec2", "Cd79b"
        ],
    # 1. B细胞受体信号 (B Cell Receptor Signaling)
    "bcr_signaling": [
        "Cd19", "Cd79a", "Cd79b", "Cd22", "Bank1",
        "Blk", "Fyn", "Lyn", "Syk", "Btk",
        "Plcg1", "Plcg2", "Pik3ca", "Pik3cb", "Pik3cd",
        "Pik3r1", "Pik3r2", "Pik3r3", "Akt1", "Akt2",
        "Akt3", "Mtor", "Raf1", "Map2k1", "Map2k2",
        "Mapk1", "Mapk3", "Mapk8", "Mapk9", "Mapk14",
        "Nfkb1", "Nfkb2", "Rel", "Rela", "Relb"
    ],
    
    # 2. B细胞活化与增殖 (B Cell Activation & Proliferation)
    "b_cell_activation_proliferation": [
        "Cd40", "Cd80", "Cd86", "Cd27", "Cd28",
        "Cd38", "Cd69", "Cd83", "Cd134", "Cd137",
        "Icos", "Icosl", "Tnfsf4", "Tnfsf9", "Tnfsf10",
        "Tnfsf11", "Tnfsf13b", "Tnfsf15", "Il2ra", "Il2rb",
        "Il4ra", "Il6ra", "Il10ra", "Il15ra", "Il21r",
        "Il21", "Il6", "Il10", "Il12b", "Il15",
        "Ifng", "Tnf", "Tgfb1", "Tgfb2", "Tgfb3",
        "Ccl2", "Ccl3", "Ccl4", "Ccl5", "Cxcl10"
    ],
    
    # 3. 抗体产生与类别转换 (Antibody Production & Class Switching)
    "antibody_production_class_switching": [
        "Igha", "Ighd", "Ighg1", "Ighg2b", "Ighg2c",
        "Ighm", "Ighv1-19", "Ighv1-80", "Ighv1-81", "Ighv9-3",
        "Igkv1-135", "Igkv3-2", "Igkv6-23", "Igkv12-89", "Igkv17-121",
        "Igkv19-93", "Iglv1", "Iglv2", "Iglv3", "Jchain",
        "Pax5", "Xbp1", "Prdm1", "Irf4", "Spib",
        "Aicda", "Ung", "Exo1", "Msh2", "Msh6",
        "Pms2", "Mlh1", "Rag1", "Rag2"
    ],
    
    # 4. 浆细胞分化 (Plasma Cell Differentiation)
    "plasma_cell_differentiation": [
        "Prdm1", "Xbp1", "Irf4", "Pax5", "Blimp1",
        "Cd38", "Cd138", "Slc7a7", "Mcl1", "Xpo1",
        "Sec61a1", "Sec61a2", "Sec61b", "Sec61g", "Ssr1",
        "Ssr2", "Ssr3", "Ssr4", "Tmem208", "Tmem30a",
        "Tmem39a", "Tmem39b", "Tmem41a", "Tmem41b", "Tmem43"
    ],
    
    # 5. 抗原呈递 (Antigen Presentation)
    "antigen_presentation": [
        "H2-Aa", "H2-Ab1", "H2-Eb1", "H2-DMb1", "H2-Ob",
        "H2-Oa", "H2-Q6", "H2-Q7", "H2-K1", "Cd1d1",
        "Cd1d2", "Cd74", "Ciita", "Cd40", "Cd80",
        "Cd86", "Cd83", "Tap1", "Tap2", "Tapbp",
        "TAP", "MHCII", "B2m", "B2m", "Lmp2",
        "Lmp7", "Lmp10", "TAP1", "TAP2", "TAPBP"
    ],
    
    # 6. B细胞归巢与迁移 (B Cell Homing & Migration)
    "b_cell_homing_migration": [
        "Cxcr4", "Cxcr5", "Ccr6", "Ccr7", "Ccr9",
        "Ccr10", "Cxcl12", "Cxcl13", "Ccl19", "Ccl21",
        "S1pr1", "S1pr2", "S1pr3", "S1pr4", "S1pr5",
        "S1pr6", "Sphk1", "Sphk2", "Itga4", "Itgb1",
        "Itga5", "Itgav", "Itgb2", "Itgb3", "Itgb7",
        "Icam1", "Icam2", "Vcam1", "Madcam1", "Selectin"
    ],
    
    # 7. B细胞耐受与凋亡 (B Cell Tolerance & Apoptosis)
    "b_cell_tolerance_apoptosis": [
        "Fas", "Fasl", "Bcl2", "Bax", "Bcl2l1",
        "Bcl2l11", "Mcl1", "Casp3", "Casp7", "Casp8",
        "Casp9", "Casp10", "Pten", "Foxo1", "Foxo3",
        "Foxo4", "Ikzf1", "Ikzf2", "Ikzf3", "Ikzf4",
        "Ikzf5", "Tsc1", "Tsc2", "Akt1", "Akt2"
    ],
    
    # 8. B细胞发育与身份 (B Cell Development & Identity)
    "b_cell_development_identity": [
        "Pax5", "Ebf1", "Ebf2", "Ebf3", "Tcf3",
        "Tcf4", "Tcf12", "E2a", "Id1", "Id2",
        "Id3", "Id4", "Pou2af1", "Pou2f1", "Pou2f2",
        "Spi1", "SpiB", "SpiC", "Ikzf1", "Ikzf2",
        "Ikzf3", "Ikzf4", "Ikzf5", "Bach2", "Bcl6",
        "Bcl6b", "Prdm1", "Irf4", "Irf8", "Stat3",
        "Stat5a", "Stat5b", "Stat6", "JAK1", "JAK2"
    ],
    
    # 9. 细胞因子受体信号 (Cytokine Receptor Signaling)
    "cytokine_receptor_signaling": [
        "Il2rb", "Il2rg", "Il4ra", "Il6ra", "Il7r",
        "Il10ra", "Il10rb", "Il12rb1", "Il12rb2", "Il15ra",
        "Il21r", "Il23r", "Il27ra", "Il31ra", "Ifngr1",
        "Ifngr2", "Csf2rb", "Csf2rb2", "Jak1", "Jak2",
        "Jak3", "Tyk2", "Stat1", "Stat3", "Stat4",
        "Stat5a", "Stat5b", "Stat6", "Socs1", "Socs3",
        "Socs4", "Socs5", "Socs6", "Socs7", "Cish"
    ],
    
    # 10. B细胞代谢 (B Cell Metabolism)
    "b_cell_metabolism": [
        "Slc2a1", "Slc2a3", "Slc2a8", "Hk1", "Hk2",
        "Pkm", "Ldha", "Ldhb", "Pdha1", "Pdhb",
        "Acaca", "Fasn", "Scd1", "Scd2", "Elovl6",
        "Acly", "Acss1", "Acss2", "Acot7", "Acot13",
        "Cpt1a", "Cpt2", "Ppara", "Ppard", "Pparg",
        "Acox1", "Acox2", "Acox3", "Acadl", "Acadm"
    ],
    },

    # =========================================================================
    # 9. T细胞 (T cells)
    # =========================================================================
    "t": {
        "t_cell_receptor_signaling": [
            "Cd3d", "Cd3e", "Cd3g", "Cd247", "Lck"
        ],
        "t_cell_activation": [
            "Cd2", "Cd28", "Icos", "Il2ra", "Il2rb"
        ],
        "cytotoxic_t_cell": [
            "Cd8a", "Cd8b1", "Gzma", "Gzmb", "Prf1"
        ],
        "helper_t_cell": [
            "Cd4", "Il4", "Il10", "Ifng", "Tbx21"
        ],
        "regulatory_t_cell": [
            "Foxp3", "Ctla4", "Il2ra", "Tnfrsf18", "Tnfrsf4"
        ],
    # 1. T细胞受体信号 (TCR Signaling)
    "tcr_signaling": [
        "Cd3d", "Cd3e", "Cd3g", "Cd247", "Lck",
        "Fyn", "Lyn", "Zap70", "Syk", "Itk",
        "Tec", "Btk", "Plcg1", "Plcg2", "Pik3ca",
        "Pik3cb", "Pik3cd", "Pik3r1", "Pik3r2", "Pik3r3",
        "Akt1", "Akt2", "Akt3", "Mtor", "Raf1",
        "Map2k1", "Map2k2", "Mapk1", "Mapk3", "Mapk8",
        "Mapk9", "Mapk14", "Nfkb1", "Nfkb2", "Rel",
        "Rela", "Relb", "Nfkbia", "Nfkbib", "Ikbkb",
        "Ikbkg", "Chuk", "Card11", "Bcl10", "Malt1"
    ],
    
    # 2. T细胞活化与共刺激 (T Cell Activation & Costimulation)
    "t_cell_activation_costimulation": [
        "Cd2", "Cd28", "Cd40", "Cd40lg", "Cd80",
        "Cd86", "Cd27", "Cd137", "Cd134", "Icos",
        "Icosl", "Tnfsf4", "Tnfsf9", "Tnfsf14", "Tnfsf18",
        "Tnfsf25", "Tnfsf8", "Tnfrsf1a", "Tnfrsf1b", "Tnfrsf4",
        "Tnfrsf8", "Tnfrsf9", "Tnfrsf18", "Tnfrsf25", "Il2ra",
        "Il2rb", "Il2rg", "Il7r", "Il15ra", "Il21r",
        "Il12rb1", "Il12rb2", "Il23r", "Il27ra", "Il6st",
        "Il2", "Il4", "Il7", "Il15", "Il21",
        "Ifng", "Tnf", "Tgfb1", "Il10", "Il6"
    ],
    
    # 3. 细胞毒性T细胞 (Cytotoxic T Cell)
    "cytotoxic_t_cell": [
        "Cd8a", "Cd8b1", "Cd8b2", "Gzma", "Gzmb",
        "Gzmc", "Gzmk", "Gzmm", "Prf1", "Nkg7",
        "Klrk1", "Klrc1", "Klrd1", "Klre1", "Klri1",
        "Klri2", "Klra1", "Klra3", "Klra4", "Klra5",
        "Klra6", "Klra7", "Klra8", "Klra9", "Klrb1a",
        "Klrb1b", "Klrb1c", "Klrb1f", "Klrc2", "Fasl",
        "Fas", "Tnf", "Tnfrsf1a", "Tnfrsf1b", "Tnfsf10",
        "Ccl5", "Cxcl10", "Cxcl9", "Ifng", "Csf2"
    ],
    
    # 4. 辅助T细胞 (Helper T Cell)
    "helper_t_cell": [
        "Cd4", "Il4", "Il5", "Il6", "Il10",
        "Il13", "Il17a", "Il17f", "Il21", "Il22",
        "Il24", "Il25", "Il26", "Ifng", "Tnf",
        "Tgfb1", "Csf2", "Ccl5", "Ccl20", "Ccl22",
        "Cxcl10", "Cxcl13", "Cxcr3", "Ccr4", "Ccr5",
        "Ccr6", "Ccr7", "Ccr8", "Ccr9", "Ccr10",
        "Stat1", "Stat3", "Stat4", "Stat5a", "Stat5b",
        "Stat6", "Tbx21", "Gata3", "Rorc", "Foxp3"
    ],
    
    # 5. 调节性T细胞 (Regulatory T Cell)
    "regulatory_t_cell": [
        "Foxp3", "Il2ra", "Ctla4", "Lag3", "Tigit",
        "Tnfsf18", "Tnfrsf18", "Tnfrsf4", "Pdcd1", "Cd274",
        "Pdcd1lg2", "Icos", "Icosl", "Il10", "Tgfb1",
        "Il35", "Ebi3", "Il27", "Stat5a", "Stat5b",
        "Stat3", "Socs1", "Socs2", "Socs3", "Cish",
        "Pten", "Foxo1", "Foxo3", "Akt1", "Akt2",
        "Mtor", "Cd28", "Cd86", "Cd80", "Cd40"
    ],
    
    # 6. 细胞因子与趋化因子 (Cytokines & Chemokines)
    "cytokines_chemokines": [
        "Il1a", "Il1b", "Il2", "Il3", "Il4",
        "Il5", "Il6", "Il7", "Il9", "Il10",
        "Il12a", "Il12b", "Il13", "Il15", "Il16",
        "Il17a", "Il17f", "Il18", "Il21", "Il22",
        "Il24", "Il25", "Il26", "Il27", "Il31",
        "Ifna", "Ifnb", "Ifng", "Tnf", "Tgfb1",
        "Tgfb2", "Tgfb3", "Csf1", "Csf2", "Csf3",
        "Ccl2", "Ccl3", "Ccl4", "Ccl5", "Ccl7",
        "Ccl8", "Ccl11", "Ccl17", "Ccl19", "Ccl20",
        "Ccl21", "Ccl22", "Ccl25", "Ccl27a", "Cxcl1",
        "Cxcl2", "Cxcl9", "Cxcl10", "Cxcl12", "Cxcl13",
        "Cxcl16", "Xcl1", "Xcl2", "Cx3cl1"
    ],
    
    # 7. 细胞因子受体与信号 (Cytokine Receptors & Signaling)
    "cytokine_receptors_signaling": [
        "Il2ra", "Il2rb", "Il2rg", "Il4ra", "Il6ra",
        "Il7r", "Il9r", "Il10ra", "Il10rb", "Il12rb1",
        "Il12rb2", "Il13ra1", "Il13ra2", "Il15ra", "Il17ra",
        "Il17rc", "Il18r1", "Il18rap", "Il21r", "Il23r",
        "Il27ra", "Il31ra", "Ifngr1", "Ifngr2", "Jak1",
        "Jak2", "Jak3", "Tyk2", "Stat1", "Stat2",
        "Stat3", "Stat4", "Stat5a", "Stat5b", "Stat6",
        "Socs1", "Socs2", "Socs3", "Socs4", "Socs5",
        "Socs6", "Socs7", "Cish", "Pias1", "Pias2"
    ],
    
    # 8. T细胞迁移与归巢 (T Cell Migration & Homing)
    "t_cell_migration_homing": [
        "Ccr7", "Ccr9", "Ccr10", "Cxcr3", "Cxcr4",
        "Cxcr5", "Cxcr6", "Ccl19", "Ccl21", "Cxcl12",
        "S1pr1", "S1pr2", "S1pr3", "S1pr4", "S1pr5",
        "Sphk1", "Sphk2", "Itga4", "Itga5", "Itgav",
        "Itgb1", "Itgb2", "Itgb3", "Itgb7", "Icam1",
        "Icam2", "Vcam1", "Madcam1", "Cd44", "Cd62l",
        "Cd69", "Cd103", "Cd49d", "Cd49e"
    ],
    
    # 9. 抗原呈递与免疫突触 (Antigen Presentation & Immunological Synapse)
    "antigen_presentation_immunological_synapse": [
        "H2-Aa", "H2-Ab1", "H2-Eb1", "H2-DMa", "H2-DMb1",
        "H2-Oa", "H2-Ob", "H2-K1", "H2-D1", "H2-Q6",
        "H2-Q7", "Cd1d1", "Cd1d2", "Cd74", "Ciita",
        "Tap1", "Tap2", "Tapbp", "B2m", "Cd4",
        "Cd8a", "Cd8b1", "Cd28", "Ctla4", "Pdcd1",
        "Lag3", "Tigit", "Cd2", "Cd48", "Cd58",
        "Cd226", "Cd244", "Cd276", "Slamf1", "Slamf6",
        "Slamf7", "Slamf8", "Fyn", "Lck", "Zap70"
    ],
    
    # 12. 转录因子与T细胞分化 (Transcription Factors & T Cell Differentiation)
    "transcription_factors_t_cell_differentiation": [
        "Tbx21", "Eomes", "Gata3", "Rorc", "Foxp3",
        "Bcl6", "Bach2", "Blmp1", "Prdm1", "Irf4",
        "Irf8", "Stat1", "Stat3", "Stat4", "Stat5a",
        "Stat5b", "Stat6", "Tcf7", "Lef1", "Id2",
        "Id3", "E2a", "E2f1", "Myb", "Runx1",
        "Runx2", "Runx3", "Notch1", "Notch2", "Notch3"
    ]
    },

    # =========================================================================
    # 10. innate-like T细胞
    # =========================================================================
    "ilt": {
        "gammadelta_tcr_signaling": [
            "Trdc", "Lck", "Zap70", "Cd3d"
        ],
        "t_cell_activation": [
            "Cd2", "Cd28", "Icos", "Il2ra", "Ifng"
        ],
        "cytotoxic_effector": [
            "Gzma", "Gzmb", "Prf1", "Nkg7", "Klrk1"
        ],
        "gammadelta_cell_homeostasis": [
            "Il17a", "Il17f", "Il22", "Rorc", "Ccr6"
        ],
        "innate_like_function": [
            "Klrb1c", "Tcrg", "Tcrg1", "Tcrg2", "Tcrg3"
        ],
    # 1. γδ TCR信号 (Gamma-delta TCR Signaling)
    "gammadelta_tcr_signaling": [
        "Trdc", "Tcrg-V1", "Tcrg-V5", "Tcrg-V6", "Trgv2",
        "Trbv2", "Trbv12-1", "Trbv13-2", "Trbv13-3", "Trbc1",
        "Cd3d", "Cd3e", "Cd3g", "Cd247", "Lck",
        "Fyn", "Zap70", "Syk", "Itk", "Tec",
        "Plcg1", "Plcg2", "Pik3ca", "Pik3cb", "Pik3cd",
        "Pik3r1", "Pik3r2", "Pik3r3", "Akt1", "Akt2",
        "Mtor", "Raf1", "Map2k1", "Map2k2", "Mapk1",
        "Mapk3", "Mapk8", "Mapk9", "Mapk14", "Nfkb1",
        "Nfkb2", "Rel", "Rela", "Relb", "Nfkbia"
    ],
    
    # 2. T细胞活化与共刺激 (T Cell Activation & Costimulation)
    "t_cell_activation_costimulation": [
        "Cd2", "Cd28", "Cd40", "Cd40lg", "Cd80",
        "Cd86", "Cd27", "Cd137", "Cd134", "Icos",
        "Icosl", "Tnfsf4", "Tnfsf9", "Tnfsf14", "Tnfsf18",
        "Tnfsf25", "Tnfsf11", "Tnfrsf1a", "Tnfrsf1b", "Tnfrsf4",
        "Tnfrsf8", "Tnfrsf9", "Tnfrsf18", "Tnfrsf23", "Tnfrsf26",
        "Il2ra", "Il2rb", "Il2rg", "Il7r", "Il15ra",
        "Il21r", "Il12rb1", "Il12rb2", "Il23r", "Il27ra",
        "Il2", "Il4", "Il7", "Il15", "Il21",
        "Ifng", "Tnf", "Tgfb1", "Il10", "Il6"
    ],
    
    # 3. 细胞毒性效应 (Cytotoxic Effector)
    "cytotoxic_effector": [
        "Gzma", "Gzmb", "Gzmc", "Gzmf", "Gzmm",
        "Prf1", "Nkg7", "Klrk1", "Klrc1", "Klrd1",
        "Klre1", "Klri1", "Klri2", "Klra1", "Klra2",
        "Klra3", "Klra4", "Klra5", "Klra6", "Klra7",
        "Klra8", "Klra9", "Klrb1a", "Klrb1b", "Klrb1c",
        "Klrb1f", "Klrc2", "Fas", "Fasl", "Tnf",
        "Tnfrsf1a", "Tnfrsf1b", "Tnfsf10", "Ccl5", "Ifng"
    ],
    
    # 4. γδ T细胞稳态与分化 (γδ T Cell Homeostasis & Differentiation)
    "gammadelta_homeostasis_differentiation": [
        "Rorc", "Rora", "Ror2", "Tbx21", "Eomes",
        "Gata3", "Bcl6", "Bach2", "Prdm1", "Irf4",
        "Irf8", "Stat3", "Stat4", "Stat5a", "Stat5b",
        "Stat6", "Tcf7", "Lef1", "Id2", "Id3",
        "Runx1", "Runx2", "Runx3", "Notch1", "Notch2",
        "Notch3", "Sox4", "Sox5", "Sox13", "Foxp1"
    ],
    
    # 5. 细胞因子与趋化因子 (Cytokines & Chemokines)
    "cytokines_chemokines": [
        "Il1a", "Il1b", "Il2", "Il4", "Il6",
        "Il7", "Il10", "Il12a", "Il12b", "Il15",
        "Il17a", "Il17f", "Il18", "Il21", "Il22",
        "Il23a", "Il24", "Ifng", "Tnf", "Tgfb1",
        "Ccl3", "Ccl4", "Ccl5", "Ccl9", "Ccl20",
        "Ccl22", "Cxcl9", "Cxcl10", "Cxcl12", "Cxcl16",
        "Xcl1", "Csf2", "Csf3", "Csf1", "Csf1r"
    ],
    
    # 6. 细胞因子受体与信号 (Cytokine Receptors & Signaling)
    "cytokine_receptors_signaling": [
        "Il2ra", "Il2rb", "Il2rg", "Il4ra", "Il6ra",
        "Il7r", "Il10ra", "Il10rb", "Il12rb1", "Il12rb2",
        "Il15ra", "Il17ra", "Il17rc", "Il18r1", "Il18rap",
        "Il21r", "Il23r", "Il27ra", "Ifngr1", "Ifngr2",
        "Jak1", "Jak2", "Jak3", "Tyk2", "Stat1",
        "Stat2", "Stat3", "Stat4", "Stat5a", "Stat5b",
        "Stat6", "Socs1", "Socs2", "Socs3", "Socs4",
        "Socs5", "Socs6", "Socs7", "Cish", "Pias1"
    ],
    
    # 7. T细胞迁移与归巢 (T Cell Migration & Homing)
    "t_cell_migration_homing": [
        "Ccr4", "Ccr5", "Ccr6", "Ccr7", "Ccr9",
        "Cxcr3", "Cxcr4", "Cxcr5", "Cxcr6", "Ccl19",
        "Ccl21", "Cxcl12", "S1pr1", "S1pr2", "S1pr3",
        "S1pr4", "Sphk1", "Sphk2", "Itga4", "Itga5",
        "Itgav", "Itgb1", "Itgb2", "Itgb3", "Itgb7",
        "Icam1", "Icam2", "Vcam1", "Cd44", "Cd62l",
        "Cd69", "Cd103", "LFA1", "VLA4", "L-selectin"
    ],
    
    # 8. 免疫检查点与调节 (Immune Checkpoints & Regulation)
    "immune_checkpoints_regulation": [
        "Pdcd1", "Pdcd1lg2", "Ctla4", "Lag3", "Tigit",
        "Tnfrsf9", "Tnfrsf18", "Tnfrsf4", "Cd274", "Icos",
        "Icosl", "Cd28", "Cd86", "Cd80", "Cd40",
        "Cd40lg", "Tnfsf4", "Tnfsf9", "Tnfsf18", "Tnfsf11",
        "Tnfsf14", "Havcr2", "Tigit", "Cd96", "Cd226",
        "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slamf9"
    ],
    
    # 9. 细胞毒性颗粒 (Cytotoxic Granules)
    "cytotoxic_granules": [
        "Gzma", "Gzmb", "Gzmc", "Gzmf", "Gzmm",
        "Prf1", "Nkg7", "Ctsw", "Ctsb", "Ctsc",
        "Ctsd", "Ctsh", "Ctsl", "Ctss", "Ctsz",
        "Lamp1", "Lamp2", "Laptm5", "Laptm4a", "Laptm4b",
        "Gbp2", "Gbp3", "Gbp4", "Gbp5", "Gbp6",
        "Gbp7", "Gbp8", "Gbp9", "Gbp10", "Irgm1"
    ],
    
    # 10. 先天样T细胞特征 (Innate-like T Cell Features)
    "innate_like_t_cell_features": [
        "Ncr1", "Nkg7", "Klrk1", "Klrd1", "Klrc1",
        "Klrb1b", "Klrb1c", "Klra1", "Klra2", "Klra3",
        "Klra4", "Klra5", "Klra6", "Klra7", "Klra8",
        "Klra9", "Il18r1", "Il18rap", "Il12rb1", "Il12rb2",
        "Ifng", "Tnf", "Ccl5", "Cxcl10", "Csf2",
        "Syk", "Zap70", "Fyn", "Lck", "Itk"
    ],
    
    # 12. 转录因子 (Transcription Factors)
    "transcription_factors": [
        "Tbx21", "Eomes", "Gata3", "Rorc", "Rora",
        "Bcl6", "Bach2", "Prdm1", "Irf4", "Irf8",
        "Stat1", "Stat3", "Stat4", "Stat5a", "Stat5b",
        "Stat6", "Tcf7", "Lef1", "Id2", "Id3",
        "Runx1", "Runx2", "Runx3", "Notch1", "Notch2",
        "Foxp1", "Foxp3", "Sox4", "Sox5", "Sox13",
        "Mef2c", "Mef2d", "E2f1", "E2f2", "E2f3",
        "E2f4", "E2f5", "E2f6", "E2f7", "E2f8"
    ]
    },

    # =========================================================================
    # 11. NK细胞 (Natural Killer cells)
    # =========================================================================
    "nk": {
        "nk_cell_cytotoxicity": [
            "Nkg7", "Prf1", "Gzma", "Gzmb", "Klrb1c"
        ],
        "nk_activation": [
            "Ncr1", "Ncr2", "Kira2", "Kirb1", "Nfkb1"
        ],
        "nk_cell_homeostasis": [
            "Il2rb", "Il15ra", "Il21r", "Xcl1", "Xcr1"
        ],
        "cytokine_production": [
            "Ifng", "Tnf", "Il10", "Csf2", "Ccl5"
        ],
        "nk_cell_trafficking": [
            "Cxcr3", "Cxcr4", "Ccr5", "Ccl5", "S1pr5"
        ],
    # 1. NK细胞受体与信号 (NK Cell Receptors & Signaling)
    "nk_receptors_signaling": [
        "Ncr1", "Ncr2", "Ncr3", "Klrk1", "Klrd1",
        "Klrc1", "Klrc2", "Klre1", "Klri1", "Klri2",
        "Klra1", "Klra2", "Klra3", "Klra4", "Klra5",
        "Klra6", "Klra7", "Klra8", "Klra9", "Klrb1a",
        "Klrb1b", "Klrb1c", "Klrb1f", "Syk", "Zap70",
        "Fyn", "Lck", "Itk", "Tec", "Btk",
        "Vav1", "Vav2", "Vav3", "Plcg1", "Plcg2",
        "Pik3ca", "Pik3cb", "Pik3cd", "Pik3r1", "Pik3r2",
        "Pik3r3", "Akt1", "Akt2", "Akt3", "Mtor",
        "Raf1", "Map2k1", "Map2k2", "Mapk1", "Mapk3",
        "Mapk8", "Mapk9", "Mapk14", "Nfkb1", "Nfkb2",
        "Rel", "Rela", "Relb", "Nfkbia", "Nfkbib"
    ],
    
    # 2. NK细胞活化 (NK Cell Activation)
    "nk_activation": [
        "Ncr1", "Ncr2", "Ncr3", "Klrk1", "Klrd1",
        "Cd226", "Cd244", "Cd96", "Slamf1", "Slamf6",
        "Slamf7", "Slamf8", "Slamf9", "Dnam1", "Dnam2",
        "Dnam3", "Cd28", "Cd2", "Cd48", "Cd58",
        "Icos", "Icosl", "Cd40", "Cd40lg", "Cd27",
        "Cd137", "Cd134", "Tnfsf4", "Tnfsf9", "Tnfsf18",
        "Tnfsf25", "Tnfrsf1a", "Tnfrsf1b", "Tnfrsf4", "Tnfrsf8",
        "Tnfrsf9", "Tnfrsf18", "Tnfrsf23", "Il2ra", "Il2rb",
        "Il2rg", "Il7r", "Il15ra", "Il21r", "Il12rb1",
        "Il12rb2", "Il23r", "Il2", "Il12a", "Il12b",
        "Il15", "Il18", "Il21", "Ifng", "Tnf"
    ],
    
    # 3. NK细胞细胞毒性 (NK Cytotoxicity)
    "nk_cytotoxicity": [
        "Gzma", "Gzmb", "Gzmc", "Gzmf", "Gzmm",
        "Prf1", "Nkg7", "Klrk1", "Klrd1", "Klrc1",
        "Klre1", "Fas", "Fasl", "Tnf", "Tnfrsf1a",
        "Tnfrsf1b", "Tnfsf10", "Tnfsf14", "Ccl5", "Cxcl10",
        "Cxcl9", "Ifng", "Csf2", "Lta", "Ltb",
        "Lamp1", "Lamp2", "Laptm5", "Laptm4a", "Laptm4b",
        "Gbp2", "Gbp3", "Gbp4", "Gbp5", "Gbp6",
        "Gbp7", "Gbp8", "Gbp9", "Gbp10", "Irgm1"
    ],
    
    # 4. 细胞因子与趋化因子 (Cytokines & Chemokines)
    "cytokines_chemokines": [
        "Ifng", "Tnf", "Il1a", "Il1b", "Il2",
        "Il6", "Il8", "Il10", "Il12a", "Il12b",
        "Il15", "Il18", "Il21", "Il23a", "Il24",
        "Csf1", "Csf2", "Csf3", "Ccl2", "Ccl3",
        "Ccl4", "Ccl5", "Ccl7", "Ccl8", "Ccl20",
        "Ccl22", "Cxcl1", "Cxcl2", "Cxcl9", "Cxcl10",
        "Cxcl12", "Cxcl16", "Xcl1", "Xcl2", "Cx3cl1",
        "Lta", "Ltb", "Tnfsf10", "Tnfsf14", "Tnfsf15"
    ],
    
    # 5. 细胞因子受体与信号 (Cytokine Receptors & Signaling)
    "cytokine_receptors_signaling": [
        "Il2ra", "Il2rb", "Il2rg", "Il4ra", "Il6ra",
        "Il7r", "Il10ra", "Il10rb", "Il12rb1", "Il12rb2",
        "Il15ra", "Il18r1", "Il18rap", "Il21r", "Il23r",
        "Il27ra", "Ifngr1", "Ifngr2", "Jak1", "Jak2",
        "Jak3", "Tyk2", "Stat1", "Stat2", "Stat3",
        "Stat4", "Stat5a", "Stat5b", "Stat6", "Socs1",
        "Socs2", "Socs3", "Socs4", "Socs5", "Socs6",
        "Socs7", "Cish", "Pias1", "Pias2", "Pias3"
    ],
    
    # 6. 抗体依赖性细胞介导的细胞毒性 (ADCC)
    "adcc": [
        "Fcgr1", "Fcgr2a", "Fcgr2b", "Fcgr3", "Fcgr4",
        "Fcer1g", "Cd16", "Cd32", "Cd64", "Lyn",
        "Syk", "Fyn", "Lck", "Zap70", "Plcg2",
        "Pik3cd", "Akt1", "Akt2", "Mtor", "Mapk1",
        "Mapk3", "Nfkb1", "Nfkb2", "Rela", "Relb",
        "Ifng", "Tnf", "Ccl5", "Cxcl10", "Gzmb"
    ],
    
    # 7. NK细胞迁移与归巢 (NK Cell Migration & Homing)
    "nk_migration_homing": [
        "Ccr2", "Ccr5", "Ccr7", "Cxcr3", "Cxcr4",
        "Cxcr6", "Ccl19", "Ccl21", "Cxcl12", "S1pr1",
        "S1pr2", "S1pr3", "S1pr4", "S1pr5", "Sphk1",
        "Sphk2", "Itga4", "Itga5", "Itgav", "Itgb1",
        "Itgb2", "Itgb3", "Itgb7", "Icam1", "Icam2",
        "Vcam1", "Cd44", "Cd62l", "Cd69", "Cd103",
        "LFA1", "VLA4", "L-selectin", "P-selectin", "E-selectin"
    ],
    
    # 8. 免疫检查点与调节 (Immune Checkpoints & Regulation)
    "immune_checkpoints_regulation": [
        "Pdcd1", "Pdcd1lg2", "Ctla4", "Lag3", "Tigit",
        "Tnfrsf9", "Tnfrsf18", "Tnfrsf4", "Cd274", "Icos",
        "Icosl", "Cd28", "Cd86", "Cd80", "Cd40",
        "Cd40lg", "Tnfsf4", "Tnfsf9", "Tnfsf18", "Tnfsf11",
        "Tnfsf14", "Havcr2", "Tigit", "Cd96", "Cd226",
        "Slamf1", "Slamf6", "Slamf7", "Slamf8", "Slamf9"
    ],
    
    # 9. NK细胞发育与成熟 (NK Cell Development & Maturation)
    "nk_development_maturation": [
        "Tbx21", "Eomes", "Gata3", "Bcl6", "Bach2",
        "Prdm1", "Irf4", "Irf8", "Stat3", "Stat4",
        "Stat5a", "Stat5b", "Stat6", "Tcf7", "Lef1",
        "Id2", "Id3", "Runx1", "Runx2", "Runx3",
        "Notch1", "Notch2", "Notch3", "Sox4", "Sox5",
        "Sox13", "Foxp1", "Foxo1", "Foxo3", "Foxo4"
    ],
    
    # 11. 转录因子 (Transcription Factors)
    "transcription_factors": [
        "Tbx21", "Eomes", "Gata3", "Bcl6", "Bach2",
        "Prdm1", "Irf4", "Irf8", "Stat1", "Stat3",
        "Stat4", "Stat5a", "Stat5b", "Stat6", "Tcf7",
        "Lef1", "Id2", "Id3", "Runx1", "Runx2",
        "Runx3", "Notch1", "Notch2", "Notch3", "Foxp1",
        "Foxo1", "Foxo3", "Foxo4", "Sox4", "Sox5",
        "Sox13", "Mef2c", "Mef2d", "E2f1", "E2f2",
        "E2f3", "E2f4", "E2f5", "E2f6", "E2f7"
    ]
    },
}
# Domains that are closer to internal adaptive handling than outward service.
# They can be dropped for a strict outward-service sensitivity run.
INTERNAL_ADAPTIVE_DOMAIN_KEYWORDS = [
    "xenobiotic", "conjugation", "thermogenic", "neural_support"
]

# Public terms must be not only overlapping but also semantically domain-relevant.
# This prevents broad endocrine / MAPK / metabolism pathways from adding unrelated genes.
DOMAIN_PUBLIC_TERM_INCLUDE_KEYWORDS = {
    # =========================================================================
    # 1. AMH-high 颗粒细胞 (Amh-high Granulosa)
    # =========================================================================
    "amh_secretion": [
        "anti-mullerian", "amh", "inhibin", "activin", "follistatin",
        "mullerian inhibiting", "gonadal", "sex differentiation"
    ],
    "estrogen_biosynthesis": [
        "estrogen", "estradiol", "aromatase", "cyp19", "steroid",
        "estrogen biosynthetic", "estradiol biosynthetic",
        "ovarian follicle", "granulosa"
    ],
    "follicle_growth_factor": [
        "igf", "insulin like growth factor", "bmp15", "gdf9",
        "kit ligand", "growth factor", "oocyte", "follicle development"
    ],
    "fsh_response": [
        "fsh", "follicle stimulating hormone", "fshr",
        "lhcgr", "lh receptor", "ovarian", "granulosa cell",
        "gonadotropin", "cAMP signaling"
    ],
    "oocyte_niche_support": [
        "oocyte", "oogenesis", "germ cell", "follicle",
        "wnt", "bmp", "growth differentiation factor",
        "ovarian follicle", "granulosa"
    ],

    # =========================================================================
    # 2. Inhba-high 颗粒细胞 (Inhba-high Granulosa)
    # =========================================================================
    "inhibin_activin_signaling": [
        "inhibin", "activin", "follistatin", "acvr", "tgf beta",
        "smad", "activin receptor", "activin signaling"
    ],
    "follicle_development": [
        "follicle development", "folliculogenesis", "ovarian follicle",
        "fshr", "lhcgr", "granulosa", "oocyte", "ovarian cycle"
    ],
    "ovulation_priming": [
        "ovulation", "ptgs2", "progesterone", "egr1", "fos", "jun",
        "luteinizing hormone", "ovarian", "follicle rupture"
    ],
    "oocyte_maturation_support": [
        "oocyte maturation", "germinal vesicle", "oogenesis",
        "kit ligand", "igf", "bmp15", "gdf9", "ovarian follicle"
    ],
    "luteinization_transition": [
        "luteinization", "corpus luteum", "progesterone",
        "ptgs2", "star", "cyp11a1", "ovulation", "granulosa"
    ],

    # =========================================================================
    # 3. 黄体细胞 (Luteal)
    # =========================================================================
    "progesterone_biosynthesis": [
        "progesterone", "progestin", "star", "cyp11a1",
        "hsd3b", "progesterone biosynthetic", "corpus luteum",
        "luteal", "pgr", "prlr"
    ],
    "luteal_angiogenesis": [
        "angiogenesis", "vascular", "vegf", "vegfb", "kdr",
        "angpt1", "angpt2", "corpus luteum", "luteal"
    ],
    "luteal_maintenance": [
        "luteal", "corpus luteum", "progesterone", "pgr",
        "prlr", "ptgs2", "ovarian", "luteinization"
    ],
    "extracellular_matrix_remodeling": [
        "extracellular matrix", "ecm", "mmp", "timp",
        "matrix metalloproteinase", "adamts", "ovulation",
        "tissue remodeling"
    ],
    "corpus_luteum_involution": [
        "corpus luteum", "luteal regression", "involution",
        "apoptosis", "caspase", "bax", "bcl2", "ovarian"
    ],

    # =========================================================================
    # 4. 膜细胞 (Theca)
    # =========================================================================
    "androgen_biosynthesis": [
        "androgen", "androstenedione", "testosterone", "cyp17",
        "hsd3b", "theca", "ovarian", "steroidogenesis",
        "lhcgr", "lh receptor"
    ],
    "theca_stroma_support": [
        "theca", "stroma", "collagen", "fibroblast", "extracellular matrix",
        "ovarian stroma", "thecal", "connective tissue"
    ],
    "follicle_theca_development": [
        "theca", "follicle", "lhcgr", "fshr", "cyp17",
        "theca cell", "ovarian follicle"
    ],
    "theca_cell_recruitment": [
        "theca", "recruitment", "pdgf", "kit", "cxcl12",
        "stromal cell", "ovarian", "follicle development"
    ],
    "lipid_metabolism": [
        "lipid metabolism", "fatty acid", "fabp", "acaca", "fasn",
        "lipid storage", "cholesterol", "lipid droplet", "pln1"
    ],

    # =========================================================================
    # 5. 成纤维/基质细胞 (Fibro)
    # =========================================================================
    "collagen_organization": [
        "collagen", "collagen fibril", "extracellular matrix",
        "ecm", "fibronectin", "elastin", "connective tissue"
    ],
    "extracellular_matrix_remodeling": [
        "extracellular matrix", "ecm remodeling", "mmp",
        "matrix metalloproteinase", "timp", "lox", "decorin",
        "lumican", "fibrosis"
    ],
    "stromal_growth_factors": [
        "growth factor", "fgf", "igf", "tgf beta", "pdgf",
        "stromal", "fibroblast", "cytokine", "connective tissue"
    ],
    "cytoskeleton_organization": [
        "cytoskeleton", "actin", "vimentin", "desmin",
        "intermediate filament", "stress fiber", "cell shape",
        "microtubule"
    ],
    "stromal_cell_signaling": [
        "stromal", "wnt", "cxcl12", "sfrp", "bmp",
        "signaling", "stroma", "fibroblast", "ovarian stroma"
    ],

    # =========================================================================
    # 6. 内皮细胞 (Endo)
    # =========================================================================
    "angiogenesis": [
        "angiogenesis", "vascular", "pecam1", "kdr", "vegf",
        "endothelial", "blood vessel", "cd34"
    ],
    "vascular_development": [
        "vascular development", "vasculogenesis", "vegf",
        "angpt", "tie", "endothelial", "blood vessel"
    ],
    "endothelial_barrier": [
        "endothelial", "cadherin", "occludin", "tight junction",
        "adhesion", "icam", "vcam", "vascular", "barrier"
    ],
    "blood_vessel_morphogenesis": [
        "blood vessel", "morphogenesis", "angiogenesis",
        "nrp1", "ephb4", "efnb2", "smad", "vascular"
    ],
    "lymphatic_development": [
        "lymphatic", "lymph", "lyve1", "prox1", "vegf c",
        "lymphangiogenesis", "podoplanin", "lymph node"
    ],

    # =========================================================================
    # 7. 上皮细胞 (Epi)
    # =========================================================================
    "epithelial_morphogenesis": [
        "epithelial", "keratin", "occludin", "claudin",
        "epithelium", "morphogenesis", "cell polarity"
    ],
    "cell_adhesion": [
        "cell adhesion", "cadherin", "catenin", "desmosome",
        "adherens junction", "cell junction", "epithelial"
    ],
    "surface_epithelium_maintenance": [
        "surface epithelium", "epithelial", "ovarian",
        "wnt", "msx", "rspo", "epithelium maintenance"
    ],
    "epithelial_polarity": [
        "epithelial polarity", "cell polarity", "crb", "pard",
        "tight junction", "apical", "basolateral"
    ],
    "epithelial_development": [
        "epithelial development", "sox9", "gata4", "wt1", "foxl2",
        "ovarian development", "epithelium", "gonadal"
    ],

    # =========================================================================
    # 8. 巨噬细胞 (Macro)
    # =========================================================================
    "phagocytosis": [
        "phagocytosis", "macrophage", "adgre1", "csf1r", "cd68",
        "lyz2", "marco", "phagosome", "monocyte"
    ],
    "antigen_presentation": [
        "antigen presentation", "mhc ii", "h2", "cd74",
        "ciita", "macrophage", "dendritic", "immunity"
    ],
    "macrophage_activation": [
        "macrophage activation", "inflammatory", "il1b", "il6",
        "tnf", "nfkb", "nos2", "m1 macrophage"
    ],
    "anti_inflammatory_response": [
        "anti-inflammatory", "arg1", "il10", "tgf beta",
        "m2 macrophage", "macrophage", "alternative activation",
        "chil3", "mrc1"
    ],
    "chemokine_production": [
        "chemokine", "ccl2", "ccl3", "ccl4", "cxcl",
        "macrophage", "inflammatory", "cytokine"
    ],

    # =========================================================================
    # 9. B细胞 (B)
    # =========================================================================
    "b_cell_activation": [
        "b cell activation", "b lymphocyte", "ms4a1", "cd19",
        "cd22", "cd79", "b cell receptor", "bcr"
    ],
    "antibody_production": [
        "antibody", "immunoglobulin", "igm", "b cell",
        "plasma cell", "xbp1", "pax5", "antibody secretion"
    ],
    "plasma_cell_differentiation": [
        "plasma cell", "b cell differentiation", "prdm1",
        "blimp1", "xbp1", "irf4", "antibody secreting"
    ],
    "antigen_presentation_mhc_ii": [
        "mhc ii", "antigen presentation", "h2",
        "cd74", "ciita", "b cell", "immune"
    ],
    "b_cell_homeostasis": [
        "b cell", "homeostasis", "bank1", "siglec",
        "b lymphocyte", "immune", "survival"
    ],

    # =========================================================================
    # 10. T细胞 (T)
    # =========================================================================
    "t_cell_receptor_signaling": [
        "t cell receptor", "tcr", "cd3", "lck", "zap70",
        "t cell", "t lymphocyte", "immune", "signaling"
    ],
    "t_cell_activation": [
        "t cell activation", "cd2", "cd28", "icos", "il2",
        "co-stimulation", "t lymphocyte", "immune"
    ],
    "cytotoxic_t_cell": [
        "cytotoxic t cell", "cd8", "granzyme", "perforin",
        "t cell", "killer", "cytotoxicity", "immune"
    ],
    "helper_t_cell": [
        "helper t cell", "cd4", "th1", "th2", "t cell",
        "il4", "il10", "ifng", "tbx21", "immune"
    ],
    "regulatory_t_cell": [
        "regulatory t cell", "treg", "foxp3", "ctla4",
        "il2ra", "immune suppression", "t cell", "tolerance"
    ],

    # =========================================================================
    # 11. innate-like T细胞 (ILT)
    # =========================================================================
    "gammadelta_tcr_signaling": [
        "gamma delta", "tcr", "trd", "cd3", "lck",
        "t cell", "gamma delta t", "immune"
    ],
    "t_cell_activation": [
        "t cell activation", "cd2", "cd28", "icos",
        "t cell", "immune", "costimulation"
    ],
    "cytotoxic_effector": [
        "cytotoxic", "granzyme", "perforin", "nkg7",
        "gamma delta", "effector", "immune"
    ],
    "gammadelta_cell_homeostasis": [
        "gamma delta", "il17", "il22", "rorc",
        "t cell", "homeostasis", "immune", "mucosal"
    ],
    "innate_like_function": [
        "innate", "gamma delta", "nkg", "tcr",
        "innate immunity", "t cell", "immune"
    ],

    # =========================================================================
    # 12. NK细胞 (NK)
    # =========================================================================
    "nk_cell_cytotoxicity": [
        "nk cell", "natural killer", "cytotoxicity",
        "nkg7", "perforin", "granzyme", "klrb", "innate"
    ],
    "nk_activation": [
        "nk activation", "natural killer", "ncr", "kir",
        "nfkb", "nk cell", "innate", "cytotoxicity"
    ],
    "nk_cell_homeostasis": [
        "nk cell", "il2", "il15", "il21", "homeostasis",
        "natural killer", "survival", "innate"
    ],
    "cytokine_production": [
        "cytokine", "ifng", "tnf", "il10", "csf2",
        "nk cell", "innate", "immune", "natural killer"
    ],
    "nk_cell_trafficking": [
        "nk cell", "trafficking", "chemokine", "cxcr",
        "ccr", "migration", "natural killer", "innate"
    ],

    # =========================================================================
    # 13. 树突状细胞 (DC)
    # =========================================================================
    "antigen_presentation_dc": [
        "antigen presentation", "dc", "dendritic", "mhc ii",
        "h2", "cd74", "ciita", "immune"
    ],
    "dc_maturation": [
        "dendritic cell", "maturation", "cd80", "cd86",
        "ccr7", "dc", "immune", "activation"
    ],
    "dc_function": [
        "dendritic cell", "dc", "itgax", "flt3", "xcr1",
        "antigen", "immune", "lymphoid"
    ],
    "cytokine_secretion": [
        "cytokine", "dendritic", "dc", "il1b", "il6",
        "il12", "tnf", "immune", "inflammation"
    ],
    "dc_subsets": [
        "dendritic", "dc", "clec9a", "batf3", "irf8",
        "subset", "immune", "lymphoid", "myeloid"
    ],
}


_PUBLIC_GENESET_CACHE = None


def parse_gmt(path: str) -> Dict[str, List[str]]:
    out = {}
    if not path or not os.path.exists(path):
        if path:
            warnings.warn(f"GMT not found: {path}")
        return out
    lib = os.path.splitext(os.path.basename(path))[0]
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0]
            genes = [g.strip() for g in parts[2:] if g.strip()]
            if genes:
                out[f"{lib}__{term}"] = genes
    return out


def read_excel_sheets_concat(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        return pd.DataFrame()
    try:
        sheets = pd.read_excel(path, sheet_name=None)
    except Exception as e:
        warnings.warn(f"Could not read Excel {path}: {e}")
        return pd.DataFrame()
    dfs = []
    for s, df in sheets.items():
        if isinstance(df, pd.DataFrame) and len(df) > 0:
            df = df.copy()
            df["__sheet__"] = str(s)
            dfs.append(df)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def find_col_fuzzy(df: pd.DataFrame, include: List[str], exclude: Optional[List[str]] = None) -> Optional[str]:
    if df is None or df.empty:
        return None
    exclude = [x.lower() for x in (exclude or [])]
    for c in df.columns:
        low = str(c).lower()
        if any(e in low for e in exclude):
            continue
        if any(x.lower() in low for x in include):
            return c
    return None


def split_cell_terms(x: Any) -> List[str]:
    if pd.isna(x):
        return []
    s = str(x).strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return []
    return [p.strip() for p in re.split(r"[;|,/]+", s) if p.strip()]


def load_syngo_sets(syngo_dir: str) -> Dict[str, List[str]]:
    if not syngo_dir or not os.path.isdir(syngo_dir):
        return {}
    ann = read_excel_sheets_concat(os.path.join(syngo_dir, "annotations.xlsx"))
    genes_df = read_excel_sheets_concat(os.path.join(syngo_dir, "genes.xlsx"))
    onto = read_excel_sheets_concat(os.path.join(syngo_dir, "ontologies.xlsx"))
    if ann.empty:
        return {}

    gene_col = find_col_fuzzy(ann, ["gene symbol", "gene_symbol", "hgnc", "symbol", "gene"], exclude=["id", "term", "annotation"])
    id_to_symbol = {}
    if not genes_df.empty:
        gid = find_col_fuzzy(genes_df, ["gene id", "gene_id", "uniprot", "id"])
        gsym = find_col_fuzzy(genes_df, ["gene symbol", "gene_symbol", "hgnc", "symbol"], exclude=["id"])
        if gid and gsym:
            id_to_symbol = {str(a).strip(): str(b).strip() for a, b in zip(genes_df[gid], genes_df[gsym]) if str(a).strip() and str(b).strip()}
    if gene_col is None and id_to_symbol:
        ann_id = find_col_fuzzy(ann, ["gene id", "gene_id", "uniprot", "protein id", "protein_id", "id"])
        if ann_id:
            ann["__gene_symbol_inferred__"] = ann[ann_id].astype(str).map(id_to_symbol)
            gene_col = "__gene_symbol_inferred__"
    if gene_col is None:
        return {}

    term_id_to_name = {}
    if not onto.empty:
        oid = find_col_fuzzy(onto, ["term id", "term_id", "ontology id", "id"])
        oname = find_col_fuzzy(onto, ["term name", "term_name", "name", "label"])
        if oid and oname:
            term_id_to_name = {str(a).strip(): str(b).strip() for a, b in zip(onto[oid], onto[oname]) if str(a).strip() and str(b).strip()}

    term_name_cols, term_id_cols = [], []
    for c in ann.columns:
        low = str(c).lower()
        if c == gene_col or c.startswith("__"):
            continue
        if any(x in low for x in ["term name", "term_name", "synaptic", "location", "process", "function", "ontology name"]):
            if not any(x in low for x in ["id", "pmid", "evidence", "gene", "species"]):
                term_name_cols.append(c)
        if any(x in low for x in ["term id", "term_id", "ontology id", "ontology_id", "go id", "go_id"]):
            term_id_cols.append(c)

    gs = {}
    for _, r in ann.iterrows():
        gene = clean_symbol(r.get(gene_col))
        if not gene:
            continue
        gene = gene.upper()
        for c in term_name_cols:
            for term in split_cell_terms(r.get(c)):
                gs.setdefault(f"SYNGO__{term}", set()).add(gene)
        for c in term_id_cols:
            for tid in split_cell_terms(r.get(c)):
                if tid in term_id_to_name:
                    gs.setdefault(f"SYNGO__{term_id_to_name[tid]}", set()).add(gene)

    return {k: sorted(v) for k, v in gs.items() if len(v) >= 3}


def load_public_gene_sets() -> Dict[str, List[str]]:
    global _PUBLIC_GENESET_CACHE
    if _PUBLIC_GENESET_CACHE is not None:
        return _PUBLIC_GENESET_CACHE
    gs = {}
    for p in MSIGDB_C2_GMT_FILES + GO_BP_GMT_FILES:
        gs.update(parse_gmt(p))
    _PUBLIC_GENESET_CACHE = gs
    print(f"Loaded public gene-set terms for service support: {len(gs)}")
    return gs


def service_tissue_key(tissue_name: str) -> str:
    t = str(tissue_name).lower()
    return t


def _key_gene(g: str) -> str:
    return str(g).strip().upper()


def _term_is_excluded(term: str) -> bool:
    low = term.lower().replace("_", " ")
    return any(k.lower() in low for k in AXIS_PUBLIC_TERM_EXCLUDE_KEYWORDS)


def _domain_dropped(domain: str) -> bool:
    if not DROP_INTERNAL_ADAPTIVE_DOMAINS_FROM_AXIS:
        return False
    low = domain.lower()
    return any(k in low for k in INTERNAL_ADAPTIVE_DOMAIN_KEYWORDS)



def public_gene_global_frequency(public_sets: Dict[str, List[str]]) -> Dict[str, int]:
    """How many public terms contain each gene? Used to penalize ubiquitous genes."""
    freq = {}
    for genes in public_sets.values():
        for g in set(_key_gene(x) for x in genes):
            freq[g] = freq.get(g, 0) + 1
    return freq



def benjamini_hochberg(pvals: List[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment, implemented locally to avoid extra dependencies."""
    p = np.asarray([1.0 if (x is None or not np.isfinite(x)) else float(x) for x in pvals], dtype=float)
    n = len(p)
    if n == 0:
        return np.asarray([])
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0, 1)
    return out


def domain_term_allowed(term: str, domain: str) -> bool:
    if not REQUIRE_DOMAIN_KEYWORD_FOR_PUBLIC_TERMS:
        return True
    kws = DOMAIN_PUBLIC_TERM_INCLUDE_KEYWORDS.get(domain, [])
    if len(kws) == 0:
        return True
    low = term.lower().replace("_", " ")
    return any(k.lower() in low for k in kws)


def find_public_terms_for_seed_domain(domain: str, seed_genes: List[str], public_sets: Dict[str, List[str]]) -> List[Dict[str, Any]]:
    seed_keys = {_key_gene(g) for g in seed_genes}
    rows = []
    for term, genes in public_sets.items():
        if _term_is_excluded(term):
            continue
        if not domain_term_allowed(term, domain):
            continue
        gkeys = {_key_gene(g) for g in genes}
        inter = seed_keys & gkeys
        if len(inter) < MIN_PUBLIC_TERM_SEED_OVERLAP:
            continue
        union = seed_keys | gkeys
        rows.append({
            "source_term": term,
            "overlap_n": len(inter),
            "seed_n": len(seed_keys),
            "term_n": len(gkeys),
            "jaccard": len(inter) / max(len(union), 1),
            "overlap_genes": ";".join(sorted(inter)),
        })
    rows = sorted(rows, key=lambda r: (r["overlap_n"], r["jaccard"]), reverse=True)
    return cap_list(rows, MAX_PUBLIC_TERMS_PER_DOMAIN)



def is_hippocampus_tissue_name(tissue_name: str) -> bool:
    return "hippocampus" in str(tissue_name).lower() or "brain" in str(tissue_name).lower()


def hippocampus_public_term_allowed(term: str, term_n: int, domain: str) -> bool:
    """Keep canonical hippocampal functional terms; remove tiny SynGO leaves and irrelevant neuronal terms."""
    if not STRICT_HIPPOCAMPUS_PUBLIC_ONLY:
        return True
    low = str(term).lower().replace("_", " ")
    if any(k in low for k in HIPPO_PUBLIC_TERM_EXCLUDE_KEYWORDS):
        return False
    # Allow very specific BDNF/NMDA terms even if small.
    special = any(k in low for k in ["bdnf", "nmda", "postsynaptic", "neurotransmitter"])
    if term_n < HIPPO_PUBLIC_TERM_MIN_SIZE and not special:
        return False
    if term_n > HIPPO_PUBLIC_TERM_MAX_SIZE and "reactome neuronal system" not in low:
        return False
    # Prefer actual neural function, not generic signaling.
    if domain == "synaptic_transmission_output":
        return any(k in low for k in [
            "synaptic", "neurotransmitter", "presynaptic",
            "synaptic vesicle", "chemical synapse",
            "neurotransmitter release"
        ])

    if domain == "postsynaptic_receptor_signaling":
        return any(k in low for k in [
            "postsynaptic", "neurotransmitter receptor",
            "glutamate receptor", "nmda", "ampa",
            "kainate", "gaba", "metabotropic glutamate",
            "acetylcholine", "cholinergic"
        ])

    if domain == "plasticity_immediate_early_output":
        return any(k in low for k in [
            "bdnf", "plasticity", "long term potentiation",
            "long-term potentiation", "memory", "learning",
            "dendritic spine", "neurite", "ncam signaling for neurite"
        ])

    if domain == "neuronal_projection_structure":
        return any(k in low for k in [
            "axon", "dendrite", "neurite",
            "neuronal projection", "axon guidance",
            "growth cone", "neurofilament", "microtubule"
        ])

    if domain == "myelination_axon_support":
        return any(k in low for k in [
            "myelin", "myelination", "oligodendrocyte",
            "axon ensheathment", "saltatory conduction",
            "node of ranvier"
        ])
    return True


def public_term_priority(term: str, term_n: int, domain: str) -> float:
    low = str(term).lower().replace("_", " ")
    score = 0.0
    if "reactome" in low:
        score += 3.0
    if "syngo" in low:
        score += 2.0
    if "wikipathways" in low or "wp " in low or "__wp_" in low:
        score += 2.0
    if any(k in low for k in ["neurotransmitter", "postsynaptic", "chemical synapse", "nmda", "bdnf", "synaptic vesicle"]):
        score += 4.0
    if "regulation of" in low:
        score -= 0.5
    # Avoid extremely tiny leaves dominating, but do not prefer huge generic pathways.
    if 10 <= term_n <= 120:
        score += 1.0
    elif term_n < 5:
        score -= 1.0
    elif term_n > 260:
        score -= 1.0
    return score


def find_public_terms_for_domain_keywords(domain: str, public_sets: Dict[str, List[str]], tissue_name: str = "") -> List[Dict[str, Any]]:
    """Find domain-relevant public terms without using seed genes."""
    kws = DOMAIN_PUBLIC_TERM_INCLUDE_KEYWORDS.get(domain, [])
    rows = []
    is_hippo = is_hippocampus_tissue_name(tissue_name)
    for term, genes in public_sets.items():
        if _term_is_excluded(term):
            continue
        if len(kws) > 0 and not domain_term_allowed(term, domain):
            continue
        gkeys = {_key_gene(g) for g in genes}
        if len(gkeys) == 0:
            continue
        if is_hippo and not hippocampus_public_term_allowed(term, len(gkeys), domain):
            continue
        rows.append({
            "source_term": term,
            "overlap_n": np.nan,
            "seed_n": 0,
            "term_n": len(gkeys),
            "jaccard": np.nan,
            "overlap_genes": "",
            "term_priority": public_term_priority(term, len(gkeys), domain),
        })
    # Prefer canonical, domain-relevant, medium-sized functional terms.
    rows = sorted(rows, key=lambda r: (r["term_priority"], -abs(r["term_n"] - 50)), reverse=True)
    return cap_list(rows, MAX_PUBLIC_TERMS_PER_DOMAIN)



def select_public_consensus_genes_for_domain(
    tissue_name: str,
    domain: str,
    top_terms: List[Dict[str, Any]],
    public_sets: Dict[str, List[str]],
    global_freq: Dict[str, int],
) -> Tuple[List[str], List[Dict[str, Any]]]:
    """Rank-based public-domain gene selection with no seed genes and no manual gene blacklist.

    Instead of applying hand-set cutoffs such as q <= 0.25 or enrichment ratio >= 3,
    each candidate gene receives a continuous rank score:

        score = log2(1 + domain_enrichment_ratio)
                * sqrt(local_domain_term_fraction)
                * [-log10(Fisher q-value)]
                * (1 - global_public_term_fraction)

    Genes are then ranked within each tissue-service domain, and the top
    DOMAIN_TOP_N_GENES are retained. This keeps the same gene budget per domain
    and avoids magic gene-level thresholds.
    """
    public_gene_counts = {}
    term_names_for_gene = {}

    for r in top_terms:
        term = r["source_term"]
        for g in public_sets.get(term, []):
            kg = _key_gene(g)
            public_gene_counts[kg] = public_gene_counts.get(kg, 0) + 1
            term_names_for_gene.setdefault(kg, []).append(term)

    M = max(len(public_sets), 1)
    m = max(len(top_terms), 1)

    candidates = []
    pvals = []

    for k, local_count in sorted(public_gene_counts.items(), key=lambda x: x[1], reverse=True):
        gf = int(global_freq.get(k, 1))
        gf = max(gf, local_count)

        # Fisher exact test:
        # Is gene k more frequent in domain-relevant terms than in all other public terms?
        a = int(local_count)
        b = int(max(m - a, 0))
        c = int(max(gf - a, 0))
        d = int(max((M - m) - c, 0))
        try:
            odds_ratio, pval = fisher_exact([[a, b], [c, d]], alternative="greater")
        except Exception:
            odds_ratio, pval = np.nan, 1.0

        local_fraction = float(a / max(m, 1))
        global_fraction = float(gf / max(M, 1))
        enrichment_ratio = float(local_fraction / max(global_fraction, RANK_EPS))
        specificity = float(local_count / max(gf, 1))

        candidates.append({
            "tissue": tissue_name,
            "domain": domain,
            "gene_symbol_upper": k,
            "local_domain_term_count": int(local_count),
            "domain_public_term_count": int(m),
            "local_domain_term_fraction": local_fraction,
            "global_public_term_count": gf,
            "all_public_term_count": int(M),
            "global_public_term_fraction": global_fraction,
            "specificity_local_over_global": specificity,
            "domain_enrichment_ratio": enrichment_ratio,
            "fisher_odds_ratio": float(odds_ratio) if np.isfinite(odds_ratio) else np.nan,
            "fisher_pvalue": float(pval),
            "support_terms": "; ".join(term_names_for_gene.get(k, [])[:8]),
            "selected_for_axis_expansion": False,
            "selection_rule": "rank_top_domain_genes_no_hard_gene_cutoffs",
        })
        pvals.append(pval)

    qvals = benjamini_hochberg(pvals)

    for r, q in zip(candidates, qvals):
        q = float(q)
        r["fisher_qvalue"] = q

        # Continuous score components.
        q_component = -np.log10(max(q, RANK_EPS))
        enrich_component = np.log2(1.0 + max(r["domain_enrichment_ratio"], 0.0))
        local_component = np.sqrt(max(r["local_domain_term_fraction"], 0.0))
        global_specificity_component = max(0.0, 1.0 - min(r["global_public_term_fraction"], 1.0))

        score = enrich_component * local_component * q_component * global_specificity_component

        r["rank_score"] = float(score)
        r["rank_score_enrichment_component"] = float(enrich_component)
        r["rank_score_local_component"] = float(local_component)
        r["rank_score_q_component"] = float(q_component)
        r["rank_score_global_specificity_component"] = float(global_specificity_component)

    # Sort by continuous score, then by stronger local recurrence, then by lower global recurrence.
    candidates = sorted(
        candidates,
        key=lambda r: (
            r["rank_score"],
            r["local_domain_term_count"],
            -r["global_public_term_fraction"],
            r["domain_enrichment_ratio"],
        ),
        reverse=True,
    )

    selected = []
    for i, r in enumerate(candidates, start=1):
        r["domain_rank"] = i
        keep_by_rank = (DOMAIN_TOP_N_GENES is None) or (i <= int(DOMAIN_TOP_N_GENES))
        keep_by_score = np.isfinite(r["rank_score"]) and (r["rank_score"] > 0)
        if keep_by_rank and keep_by_score:
            r["selected_for_axis_expansion"] = True
            selected.append(r["gene_symbol_upper"])

    selected = cap_list(selected, MAX_EXTRA_PUBLIC_GENES_PER_DOMAIN)
    return selected, candidates



def derive_public_supported_service_universe(tissue_name: str, out_dir: str) -> List[str]:
    """Return service universe using either seed-supported or pure public consensus rules."""
    tkey = service_tissue_key(tissue_name)
    if tkey not in LEGACY_SERVICE_SEED_DOMAINS:
        return tissue_service_gene_universe_legacy_fallback(tissue_name)

    public_sets = load_public_gene_sets()
    global_freq = public_gene_global_frequency(public_sets)
    final_genes = []
    registry_rows = []
    member_rows = []
    consensus_rows = []

    for domain, seed_genes in LEGACY_SERVICE_SEED_DOMAINS[tkey].items():
        if _domain_dropped(domain):
            continue
        if SERVICE_SUPPORT_MODE == "public_consensus_only" and is_hippocampus_tissue_name(tissue_name) and STRICT_HIPPOCAMPUS_PUBLIC_ONLY:
            if domain not in HIPPO_PUBLIC_ONLY_KEEP_DOMAINS:
                continue

        if SERVICE_SUPPORT_MODE == "public_consensus_only":
            top_terms = find_public_terms_for_domain_keywords(domain, public_sets, tissue_name=tissue_name)
            selected_keys, candidates = select_public_consensus_genes_for_domain(
                tissue_name=tissue_name,
                domain=domain,
                top_terms=top_terms,
                public_sets=public_sets,
                global_freq=global_freq,
            )
            consensus_rows.extend(candidates)
            for r in top_terms:
                member_rows.append({"tissue": tissue_name, "domain": domain, **r})

            selected_keys = cap_list(selected_keys, MAX_DOMAIN_TOTAL_GENES)
            final_genes.extend(selected_keys)

            registry_rows.append({
                "tissue": tissue_name,
                "domain": domain,
                "support_mode": SERVICE_SUPPORT_MODE,
                "n_seed_genes": 0,
                "n_public_support_terms": len(top_terms),
                "n_public_consensus_genes": len(selected_keys),
                "n_selected_domain_genes_before_mapping": len(selected_keys),
                "seed_genes": "",
                "public_expansion_gene_symbols_upper": ";".join(selected_keys),
                "selected_gene_symbols_upper": ";".join(selected_keys),
                "top_public_terms_preview": "; ".join([r["source_term"] for r in top_terms[:8]]),
                "top_overlap_counts": "",
                "domain_status": "OK_public_only" if len(selected_keys) >= MIN_GENES_PER_PUBLIC_DOMAIN else "LOW_GENES_public_only_check_domain",
            })
            continue

        # Seed-supported modes.
        top_terms = find_public_terms_for_seed_domain(domain, seed_genes, public_sets)
        public_gene_counts = {}
        for r in top_terms:
            term_genes = public_sets.get(r["source_term"], [])
            for g in term_genes:
                kg = _key_gene(g)
                public_gene_counts[kg] = public_gene_counts.get(kg, 0) + 1
            member_rows.append({"tissue": tissue_name, "domain": domain, **r})

        seed_keys = [_key_gene(g) for g in seed_genes]
        selected_keys = list(dict.fromkeys(seed_keys))
        selected_extra = []

        if SERVICE_SUPPORT_MODE == "seed_plus_public_overlap":
            extra_ranked = [
                k for k, n in sorted(public_gene_counts.items(), key=lambda x: x[1], reverse=True)
                if k not in set(selected_keys)
            ]
            extra_ranked = cap_list(extra_ranked, MAX_EXTRA_PUBLIC_GENES_PER_DOMAIN)
            selected_extra = extra_ranked
            selected_keys.extend(extra_ranked)

        elif SERVICE_SUPPORT_MODE == "seed_plus_public_consensus":
            candidates = []
            for k, local_count in sorted(public_gene_counts.items(), key=lambda x: x[1], reverse=True):
                if k in set(selected_keys):
                    continue
                if k in GENERIC_EXPANSION_GENE_BLACKLIST:
                    continue
                gf = int(global_freq.get(k, 1))
                specificity = float(local_count / max(gf, 1))
                keep = (
                    local_count >= MIN_PUBLIC_CONSENSUS_TERMS
                    and gf <= MAX_GLOBAL_PUBLIC_TERM_FREQUENCY
                    and specificity >= MIN_PUBLIC_CONSENSUS_SPECIFICITY
                )
                candidates.append({
                    "tissue": tissue_name,
                    "domain": domain,
                    "gene_symbol_upper": k,
                    "local_domain_term_count": int(local_count),
                    "global_public_term_count": gf,
                    "specificity_local_over_global": specificity,
                    "support_terms": "",
                    "selected_for_axis_expansion": bool(keep),
                    "selection_rule": "seed_plus_public_consensus",
                })
            candidates = sorted(
                candidates,
                key=lambda r: (r["selected_for_axis_expansion"], r["local_domain_term_count"], r["specificity_local_over_global"], -r["global_public_term_count"]),
                reverse=True,
            )
            consensus_rows.extend(candidates)
            selected_extra = [
                r["gene_symbol_upper"] for r in candidates
                if r["selected_for_axis_expansion"]
            ]
            selected_extra = cap_list(selected_extra, MAX_EXTRA_PUBLIC_GENES_PER_DOMAIN)
            selected_keys.extend(selected_extra)

        selected_keys = cap_list(selected_keys, MAX_DOMAIN_TOTAL_GENES)
        final_genes.extend(selected_keys)

        registry_rows.append({
            "tissue": tissue_name,
            "domain": domain,
            "support_mode": SERVICE_SUPPORT_MODE,
            "n_seed_genes": len(seed_genes),
            "n_public_support_terms": len(top_terms),
            "n_public_consensus_genes": len(selected_extra),
            "n_public_expansion_genes": len(selected_extra),
            "n_selected_domain_genes_before_mapping": len(selected_keys),
            "seed_genes": ";".join(seed_genes),
            "public_expansion_gene_symbols_upper": ";".join(selected_extra),
            "selected_gene_symbols_upper": ";".join(selected_keys),
            "top_public_terms_preview": "; ".join([r["source_term"] for r in top_terms[:5]]),
            "top_overlap_counts": "; ".join([str(r["overlap_n"]) for r in top_terms[:5]]),
            "domain_status": "OK_seed_supported",
        })

    reg = pd.DataFrame(registry_rows)
    mem = pd.DataFrame(member_rows)
    cons = pd.DataFrame(consensus_rows)
    reg.to_csv(os.path.join(out_dir, "public_supported_service_domain_registry.csv"), index=False)
    mem.to_csv(os.path.join(out_dir, "public_supported_service_domain_source_terms.csv"), index=False)
    if len(cons) > 0:
        cons.to_csv(os.path.join(out_dir, "public_consensus_expansion_candidates.csv"), index=False)

    return sorted(set(final_genes))



def tissue_service_gene_universe_legacy_fallback(tissue_name: str) -> List[str]:
    t = str(tissue_name).lower()
    # Exact legacy fallback for non-focus tissues. Main script only runs Liver/Fat/Hippocampus.
    service = {
        "liver": ["Alb", "Ttr", "Apoa1", "Apoa2", "Apob", "Fabp1", "Pck1", "G6pc", "Cps1", "Ass1", "Asl", "Otc", "Hnf4a", "Cyp2e1", "Cyp3a11", "Cyp7a1", "Ugt1a1", "Slc10a1", "Abcb11", "Acox1", "Ehhadh", "Bhmt", "Tat", "Fah", "Stab2", "Serpina1e"],
        "fat": ["Adipoq", "Lep", "Pparg", "Cebpa", "Fabp4", "Plin1", "Lipe", "Pnpla2", "Acaca", "Fasn", "Dgat1", "Dgat2", "Slc2a4", "Irs1", "Ucp1", "Ppargc1a", "Cidea", "Elovl6"],
        "hippocampus": ["Snap25", "Syp", "Syn1", "Dlg4", "Camk2a", "Grin1", "Gria1", "Rbfox3", "Map2", "Tubb3", "Bdnf", "Arc", "Egr1", "Fos", "Sox2", "Dcx", "Gfap", "Aldh1l1"],
    }
    for key, genes in service.items():
        if key in t:
            return sorted(set(genes))
    return sorted(set(["Ppargc1a", "Sirt1", "Sirt3", "Cox4i1", "Cox5a", "Atp5f1a", "Hspa1a", "Hspa8", "Sod1", "Sod2", "Cat"]))


def tissue_service_gene_universe(tissue_name: str) -> List[str]:
    """Compatibility wrapper. In derive_tissue_specific_gene_sets we call the public-supported version."""
    return tissue_service_gene_universe_legacy_fallback(tissue_name)


# =============================================================================
# 5. AnnData PREPROCESSING
# =============================================================================
# =============================================================================
# 5. AnnData PREPROCESSING
# =============================================================================

def discover_h5ad_files(input_dir: str, pattern: str = "*.h5ad") -> List[str]:
    files = sorted(glob.glob(os.path.join(input_dir, pattern)))
    if len(files) == 0:
        raise FileNotFoundError(f"No h5ad files found in: {input_dir}")
    return files


def infer_tissue_name_from_file(path: str) -> str:
    return os.path.splitext(os.path.basename(path))[0]


def ensure_tissue_column_for_file(adata: ad.AnnData, h5ad_path: str) -> ad.AnnData:
    tissue_from_file = infer_tissue_name_from_file(h5ad_path)
    if TISSUE_COL not in adata.obs.columns:
        adata.obs[TISSUE_COL] = tissue_from_file
    else:
        vals = adata.obs[TISSUE_COL].dropna().astype(str)
        if len(vals) == 0 or vals.str.lower().isin(["nan", "none", "na", ""]).all():
            adata.obs[TISSUE_COL] = tissue_from_file
    return adata


def standardize_conditions(adata: ad.AnnData) -> ad.AnnData:
    if CONDITION_COL not in adata.obs.columns:
        raise KeyError(f"Missing CONDITION_COL: {CONDITION_COL}")

    yset = {str(x).lower() for x in YOUNG_LABELS}
    aset = {str(x).lower() for x in AGED_LABELS}
    iset = {str(x).lower() for x in INTERVENTION_LABELS}

    def map_cond(x):
        s = str(x).strip()
        sl = s.lower()
        if sl in yset:
            return "Young"
        if sl in aset:
            return "Aged"
        if sl in iset:
            return "Intervention"
        return "Other"

    adata.obs["condition_std"] = adata.obs[CONDITION_COL].map(map_cond).astype(str)
    return adata[adata.obs["condition_std"].isin(COND_ORDER)].copy()


def prepare_adata(adata: ad.AnnData, h5ad_path: Optional[str] = None) -> ad.AnnData:
    if h5ad_path is not None:
        adata = ensure_tissue_column_for_file(adata, h5ad_path)

    if GENE_SYMBOL_COL is not None and GENE_SYMBOL_COL in adata.var.columns:
        adata.var_names = adata.var[GENE_SYMBOL_COL].astype(str).values
        adata.var_names_make_unique()

    # Basic metadata
    if TISSUE_COL not in adata.obs.columns:
        adata.obs[TISSUE_COL] = "Tissue"
    adata.obs["tissue_std"] = adata.obs[TISSUE_COL].astype(str)

    if SAMPLE_COL is not None and SAMPLE_COL in adata.obs.columns:
        adata.obs["sample_std"] = adata.obs[SAMPLE_COL].astype(str)
    else:
        adata.obs["sample_std"] = "sample_1"

    if CELLTYPE_COL is not None and CELLTYPE_COL in adata.obs.columns:
        adata.obs["celltype_std"] = adata.obs[CELLTYPE_COL].astype(str)
    else:
        adata.obs["celltype_std"] = "celltype_unknown"

    adata = standardize_conditions(adata)

    # QC
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)

    if MAX_PCT_MT is not None:
        if "pct_counts_mt" in adata.obs.columns:
            adata = adata[adata.obs["pct_counts_mt"].astype(float) <= MAX_PCT_MT].copy()
        else:
            mt_mask = adata.var_names.astype(str).str.lower().str.startswith("mt-")
            if mt_mask.any():
                adata.var["mt"] = mt_mask
                sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
                adata = adata[adata.obs["pct_counts_mt"].astype(float) <= MAX_PCT_MT].copy()

    if not DATA_ALREADY_LOG1P:
        sc.pp.normalize_total(adata, target_sum=NORMALIZE_TARGET_SUM)
        sc.pp.log1p(adata)

    return adata


def select_tissues(adata: ad.AnnData) -> List[str]:
    available = sorted(adata.obs["tissue_std"].astype(str).unique().tolist())
    if TISSUES_TO_RUN is None:
        return available
    lower = {x.lower(): x for x in available}
    out = []
    for t in TISSUES_TO_RUN:
        if t in available:
            out.append(t)
        elif str(t).lower() in lower:
            out.append(lower[str(t).lower()])
        else:
            warnings.warn(f"Requested tissue {t} not found. Available: {available}")
    return out


# =============================================================================
# 6. GENE SETS AND METACELLS
# =============================================================================

def condition_means(adata: ad.AnnData, genes: Optional[List[str]] = None) -> pd.DataFrame:
    if genes is None:
        genes = list(adata.var_names)
    genes = [g for g in genes if g in adata.var_names]
    idx = [adata.var_names.get_loc(g) for g in genes]
    rows = []
    for cond in COND_ORDER:
        mask = adata.obs["condition_std"].values == cond
        if mask.sum() == 0:
            continue
        m = safe_mean_sparse(adata.X[mask][:, idx])
        rows.append(pd.Series(m, index=genes, name=cond))
    return pd.DataFrame(rows)


def select_hvg_genes(adata: ad.AnnData, n_hvg: int) -> List[str]:
    v = safe_var_sparse(adata.X)
    order = np.argsort(v)[::-1]
    genes = []
    for i in order:
        g = str(adata.var_names[i])
        if g.lower().startswith("mt-"):
            continue
        genes.append(g)
        if len(genes) >= n_hvg:
            break
    return genes


def derive_tissue_specific_gene_sets(
    adata_t: ad.AnnData,
    tissue_name: str,
    aging_genes: List[str],
    out_dir: str
) -> Dict[str, List[str]]:
    genes_all = list(adata_t.var_names)
    means = condition_means(adata_t)

    if "Young" not in means.index or "Aged" not in means.index:
        raise RuntimeError(f"{tissue_name}: need both Young and Aged conditions.")

    delta = means.loc["Aged"] - means.loc["Young"]
    delta = delta.sort_values(ascending=False)

    aging_in = [g for g in aging_genes if g in adata_t.var_names]
    service_universe_raw = derive_public_supported_service_universe(tissue_name, out_dir)
    service_universe = map_to_adata_genes(service_universe_raw, make_unique_gene_mapping(genes_all))
    pd.DataFrame({"service_universe_raw": sorted(set(service_universe_raw))}).to_csv(
        os.path.join(out_dir, "service_universe_public_supported_raw.csv"), index=False
    )
    pd.DataFrame({"service_universe_mapped": sorted(set(service_universe))}).to_csv(
        os.path.join(out_dir, "service_universe_public_supported_mapped.csv"), index=False
    )

    # Burden genes: aging database genes that go up with aging.
    burden = [g for g in delta.index if g in aging_in and delta.loc[g] > LOGFC_THRESHOLD_BURDEN]
    if len(burden) < MIN_BURDEN_GENES:
        # fallback: take strongest upregulated aging genes even if threshold is weak.
        burden = [g for g in delta.index if g in aging_in][:MAX_BURDEN_GENES]
    burden = burden[:MAX_BURDEN_GENES]

    # Service-lost genes: tissue service genes that go down with aging.
    delta_asc = delta.sort_values(ascending=True)
    service_lost = [g for g in delta_asc.index if g in service_universe and delta.loc[g] < LOGFC_THRESHOLD_SERVICE_LOSS]
    if len(service_lost) < MIN_SERVICE_GENES:
        service_lost = [g for g in delta_asc.index if g in service_universe][:MAX_SERVICE_GENES]
    service_lost = service_lost[:MAX_SERVICE_GENES]

    hvg = select_hvg_genes(adata_t, N_HVG)
    top_de = list(delta.abs().sort_values(ascending=False).head(N_TOP_DE).index)

    field = []
    for source in [hvg, top_de, burden, service_lost]:
        for g in source:
            if g in adata_t.var_names and g not in field:
                field.append(g)
            if len(field) >= MAX_FIELD_GENES:
                break

    pd.DataFrame({"gene": burden}).to_csv(os.path.join(out_dir, "tissue_burden_genes.csv"), index=False)
    pd.DataFrame({"gene": service_lost}).to_csv(os.path.join(out_dir, "tissue_service_lost_genes.csv"), index=False)
    pd.DataFrame({"gene": field}).to_csv(os.path.join(out_dir, "field_genes_used.csv"), index=False)

    return {"field_genes": field, "burden_genes": burden, "service_lost_genes": service_lost}


def build_metacells(
    adata_t: ad.AnnData,
    field_genes: List[str],
    out_dir: str
) -> Tuple[pd.DataFrame, np.ndarray, List[str]]:
    rng = np.random.default_rng(RANDOM_SEED)
    field_genes = [g for g in field_genes if g in adata_t.var_names]
    idx = [adata_t.var_names.get_loc(g) for g in field_genes]

    rows = []
    mats = []
    obs = adata_t.obs.copy()

    group_cols = ["condition_std", "sample_std", "celltype_std"]
    for (cond, sample, ct), sub_idx in obs.groupby(group_cols).groups.items():
        cell_indices = np.array(list(sub_idx))
        if len(cell_indices) < MIN_GROUP_CELLS:
            continue

        cell_pos = adata_t.obs_names.get_indexer(cell_indices)
        cell_pos = cell_pos[cell_pos >= 0]
        if len(cell_pos) < MIN_GROUP_CELLS:
            continue

        rng.shuffle(cell_pos)
        n_chunks = max(1, int(round(len(cell_pos) / METACELL_TARGET_SIZE)))
        chunks = np.array_split(cell_pos, n_chunks)

        for k, ch in enumerate(chunks):
            if len(ch) < max(5, MIN_GROUP_CELLS // 4):
                continue
            X = adata_t.X[ch][:, idx]
            mean_expr = safe_mean_sparse(X)
            mats.append(mean_expr)
            rows.append({
                "metacell_id": f"{cond}|{sample}|{ct}|{k}",
                "condition": cond,
                "sample": sample,
                "cell_type": ct,
                "tissue": str(adata_t.obs["tissue_std"].iloc[0]),
                "n_cells": int(len(ch)),
            })

    if len(rows) < MIN_METACELLS_PER_TISSUE:
        raise RuntimeError(f"Too few metacells: {len(rows)}")

    meta = pd.DataFrame(rows)
    Xmc = np.vstack(mats).astype(float)

    meta.to_csv(os.path.join(out_dir, "metacell_metadata.csv"), index=False)
    return meta, Xmc, field_genes


def metacell_module_score(Xmc: np.ndarray, field_genes: List[str], genes: List[str]) -> np.ndarray:
    idx = [i for i, g in enumerate(field_genes) if g in set(genes)]
    if len(idx) == 0:
        return np.zeros(Xmc.shape[0])
    return Xmc[:, idx].mean(axis=1)


# =============================================================================
# 7. LATENT FIELD, AXIS CANDIDATES, ENERGY DIAGNOSTICS
# =============================================================================

def build_latent_base(Xmc: np.ndarray, field_genes: List[str], gene_sets: Dict[str, List[str]], out_dir: str) -> Dict[str, Any]:
    scaler = StandardScaler()
    Xz = scaler.fit_transform(Xmc)

    ncomp = min(LATENT_DIM, Xz.shape[0] - 1, Xz.shape[1])
    if ncomp < 2:
        raise RuntimeError("Not enough metacells/features for PCA latent field.")

    pca = PCA(n_components=ncomp, random_state=RANDOM_SEED)
    Z = pca.fit_transform(Xz)

    spectrum = pd.DataFrame({
        "mode": np.arange(1, ncomp + 1),
        "explained_variance": pca.explained_variance_,
        "explained_variance_ratio": pca.explained_variance_ratio_,
        "cumulative_variance_ratio": np.cumsum(pca.explained_variance_ratio_),
    })
    spectrum.to_csv(os.path.join(out_dir, "covariance_spectrum_C.csv"), index=False)

    burden_score = metacell_module_score(Xmc, field_genes, gene_sets["burden_genes"])
    service_score = metacell_module_score(Xmc, field_genes, gene_sets["service_lost_genes"])

    burden_z = zscore_vector(burden_score)
    service_z = zscore_vector(service_score)
    aging_score_z = zscore_vector(burden_z - service_z)

    return {
        "Z": Z,
        "pca": pca,
        "burden_score": burden_score,
        "service_score": service_score,
        "aging_score_z": aging_score_z,
        "spectrum": spectrum,
    }


def candidate_axes(Z: np.ndarray, meta: pd.DataFrame, aging_score_z: np.ndarray) -> Dict[str, np.ndarray]:
    Zc = Z - Z.mean(axis=0, keepdims=True)
    axes = {}

    # Axis 1: public aging-burden/service-loss score direction in latent field.
    v_hagr = Zc.T @ zscore_vector(aging_score_z)
    axes["hagr_burden_service"] = normalize_vec(v_hagr)

    # Centroid is allowed only as a hybrid stabilizer, not as a stand-alone axis.
    ymask = meta["condition"].values == "Young"
    amask = meta["condition"].values == "Aged"
    if ymask.sum() > 0 and amask.sum() > 0:
        v_centroid = Zc[amask].mean(axis=0) - Zc[ymask].mean(axis=0)
    else:
        v_centroid = np.zeros(Z.shape[1])
    v_centroid = normalize_vec(v_centroid)

    # Axis 2: hybrid grammar-informed empirical axis.
    # This keeps public service/burden information in the axis while allowing
    # empirical Young->Aged orientation to stabilize the projection.
    axes["hybrid_hagr_centroid"] = normalize_vec(axes["hagr_burden_service"] + v_centroid)

    return {k: v for k, v in axes.items() if np.linalg.norm(v) > 1e-12}


def compute_axis_scores(
    Z: np.ndarray,
    meta: pd.DataFrame,
    axis: np.ndarray,
    burden_score: np.ndarray,
    service_score: np.ndarray,
    aging_score_z: np.ndarray
) -> Tuple[pd.DataFrame, np.ndarray]:
    Zc = Z - Z.mean(axis=0, keepdims=True)
    v = normalize_vec(axis)

    A = Zc @ v

    # Orient so Aged has higher A than Young.
    if ((meta["condition"] == "Aged").sum() > 0) and ((meta["condition"] == "Young").sum() > 0):
        if A[meta["condition"].values == "Aged"].mean() < A[meta["condition"].values == "Young"].mean():
            v = -v
            A = -A

    residual = Zc - np.outer(A, v)
    L_norm = np.linalg.norm(residual, axis=1)

    lat_dim = min(LATERAL_PCS, residual.shape[1], residual.shape[0] - 1)
    if lat_dim >= 1:
        lpca = PCA(n_components=lat_dim, random_state=RANDOM_SEED)
        LPC = lpca.fit_transform(residual)
    else:
        LPC = np.zeros((len(A), 1))

    denom = A ** 2 + L_norm ** 2 + 1e-12
    EA = A ** 2 / denom
    EL = L_norm ** 2 / denom

    scores = meta.copy()
    scores["A"] = A
    scores["L_norm"] = L_norm
    scores["theta_rad"] = np.arctan2(L_norm, A)
    scores["theta_deg"] = np.degrees(scores["theta_rad"])
    scores["axial_energy"] = EA
    scores["lateral_energy"] = EL
    scores["lateral_ge_phi_inv"] = EL >= PHI_INV
    scores["lateral_dominant"] = EL >= 0.5
    scores["tissue_burden_score"] = burden_score
    scores["tissue_service_score"] = service_score
    scores["aging_template_score_z"] = aging_score_z

    for j in range(LPC.shape[1]):
        scores[f"LPC{j+1}"] = LPC[:, j]

    return scores, v


def summarize_energy(scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for cond in COND_ORDER:
        sub = scores[scores["condition"] == cond]
        if len(sub) == 0:
            continue
        rows.append({
            "condition": cond,
            "n_metacells": len(sub),
            "mean_A": sub["A"].mean(),
            "mean_L_norm": sub["L_norm"].mean(),
            "mean_axial_energy": sub["axial_energy"].mean(),
            "mean_lateral_energy": sub["lateral_energy"].mean(),
            "fraction_lateral_ge_phi_inv": sub["lateral_ge_phi_inv"].mean(),
            "mean_tissue_burden_score": sub["tissue_burden_score"].mean(),
            "mean_tissue_service_score": sub["tissue_service_score"].mean(),
        })
    return pd.DataFrame(rows)


def axis_quality(scores: pd.DataFrame, axis_name: str) -> Dict[str, Any]:
    y = scores[scores["condition"] == "Young"]
    a = scores[scores["condition"] == "Aged"]
    ya = scores[scores["condition"].isin(["Young", "Aged"])]

    mean_EA_YA = ya["axial_energy"].mean()
    mean_EL_YA = ya["lateral_energy"].mean()
    phi_dist = float(math.sqrt((mean_EA_YA - PHI_INV2) ** 2 + (mean_EL_YA - PHI_INV) ** 2))

    if phi_dist <= PHI_ENERGY_TOL:
        phi_status = "PASS_phi_energy"
    elif phi_dist <= PHI_ENERGY_BORDERLINE_TOL:
        phi_status = "BORDERLINE_phi_energy"
    else:
        phi_status = "FAIL_phi_energy_rethink_axis"

    d_A = cohen_d(y["A"].values, a["A"].values) if len(y) and len(a) else np.nan
    d_EA = cohen_d(y["axial_energy"].values, a["axial_energy"].values) if len(y) and len(a) else np.nan

    delta_A = float(a["A"].mean() - y["A"].mean()) if len(y) and len(a) else np.nan
    delta_EA = float(a["axial_energy"].mean() - y["axial_energy"].mean()) if len(y) and len(a) else np.nan

    direction_pass = bool(np.isfinite(delta_A) and delta_A > 0 and np.isfinite(delta_EA) and delta_EA > 0)
    separation_pass = bool(np.isfinite(d_A) and d_A >= MIN_AXIS_COHEN_D)

    phi_score = max(0.0, 1.0 - phi_dist / PHI_ENERGY_BORDERLINE_TOL)
    sep_score = 0.0 if not np.isfinite(d_A) else min(abs(d_A) / 2.0, 1.0)
    dir_score = 1.0 if direction_pass else 0.0

    total_score = 0.45 * phi_score + 0.35 * sep_score + 0.20 * dir_score

    if phi_status.startswith("PASS") and separation_pass and direction_pass:
        status = "GOOD_AXIS"
    elif phi_status.startswith("BORDERLINE") and direction_pass:
        status = "BORDERLINE_AXIS"
    else:
        status = "WEAK_AXIS_RETHINK"

    return {
        "axis_candidate": axis_name,
        "mean_axial_energy_YoungAged": mean_EA_YA,
        "mean_lateral_energy_YoungAged": mean_EL_YA,
        "target_axial_phi_minus2": PHI_INV2,
        "target_lateral_phi_minus1": PHI_INV,
        "phi_energy_distance": phi_dist,
        "phi_energy_status": phi_status,
        "delta_A_Aged_minus_Young": delta_A,
        "delta_axial_energy_Aged_minus_Young": delta_EA,
        "cohen_d_A_Young_to_Aged": d_A,
        "cohen_d_axial_energy_Young_to_Aged": d_EA,
        "direction_pass": direction_pass,
        "separation_pass": separation_pass,
        "axis_quality_status": status,
        "axis_selection_score": total_score,
    }


def choose_axis(
    Z: np.ndarray,
    meta: pd.DataFrame,
    burden_score: np.ndarray,
    service_score: np.ndarray,
    aging_score_z: np.ndarray,
    out_dir: str
) -> Tuple[pd.DataFrame, str, np.ndarray, pd.DataFrame]:
    axes = candidate_axes(Z, meta, aging_score_z)
    rows = []
    score_cache = {}
    vec_cache = {}

    for name, v in axes.items():
        scores, v_oriented = compute_axis_scores(Z, meta, v, burden_score, service_score, aging_score_z)
        q = axis_quality(scores, name)
        rows.append(q)
        score_cache[name] = scores
        vec_cache[name] = v_oriented

    qdf = pd.DataFrame(rows).sort_values("axis_selection_score", ascending=False)
    qdf.to_csv(os.path.join(out_dir, "axis_candidate_quality.csv"), index=False)

    selected = str(qdf.iloc[0]["axis_candidate"])
    scores = score_cache[selected]
    axis_vec = vec_cache[selected]

    # ===== 检查最终选中的轴是否被翻转 =====
    v_raw = normalize_vec(axes[selected])
    Zc = Z - Z.mean(axis=0, keepdims=True)
    A_raw = Zc @ v_raw
    aged_mean = A_raw[meta["condition"].values == "Aged"].mean()
    young_mean = A_raw[meta["condition"].values == "Young"].mean()

    if aged_mean < young_mean:
        print(
            f"[AXIS FLIP] selected axis='{selected}' was reversed"
        )

    # Add selected axis label to scores.
    scores["selected_axis"] = selected
    scores["axis_phi_energy_status"] = str(qdf.iloc[0]["phi_energy_status"])
    scores["axis_quality_status"] = str(qdf.iloc[0]["axis_quality_status"])

    return scores, selected, axis_vec, qdf


# =============================================================================
# 8. RECOVERY AND GENE RESCUE
# =============================================================================

def branch_summary_one(scores: pd.DataFrame, subset_name: str) -> Dict[str, Any]:
    out = {"subset": subset_name, "n_metacells": len(scores)}
    if len(scores) == 0:
        return out

    for cond in COND_ORDER:
        sub = scores[scores["condition"] == cond]
        if len(sub) == 0:
            continue
        out[f"n_{cond}"] = len(sub)
        out[f"mean_A_{cond}"] = sub["A"].mean()
        out[f"mean_L_{cond}"] = sub["L_norm"].mean()
        out[f"mean_EA_{cond}"] = sub["axial_energy"].mean()
        out[f"mean_EL_{cond}"] = sub["lateral_energy"].mean()
        out[f"mean_burden_{cond}"] = sub["tissue_burden_score"].mean()
        out[f"mean_service_{cond}"] = sub["tissue_service_score"].mean()

    # Axial recovery.
    if all(k in out for k in ["mean_A_Young", "mean_A_Aged", "mean_A_Intervention"]):
        out["axial_rejuvenation_RA"] = (out["mean_A_Aged"] - out["mean_A_Intervention"]) / (
            (out["mean_A_Aged"] - out["mean_A_Young"]) + 1e-12
        )
    else:
        out["axial_rejuvenation_RA"] = np.nan

    # Burden release and service recovery.
    if all(k in out for k in ["mean_burden_Young", "mean_burden_Aged", "mean_burden_Intervention"]):
        out["burden_release_score"] = (out["mean_burden_Aged"] - out["mean_burden_Intervention"]) / (
            (out["mean_burden_Aged"] - out["mean_burden_Young"]) + 1e-12
        )
    else:
        out["burden_release_score"] = np.nan

    if all(k in out for k in ["mean_service_Young", "mean_service_Aged", "mean_service_Intervention"]):
        out["service_recovery_score"] = (out["mean_service_Intervention"] - out["mean_service_Aged"]) / (
            (out["mean_service_Young"] - out["mean_service_Aged"]) + 1e-12
        )
    else:
        out["service_recovery_score"] = np.nan

    # Geometry distances in A + LPC space.
    lateral_cols = [c for c in scores.columns if c.startswith("LPC")]
    coord_cols = ["A"] + lateral_cols

    if len(lateral_cols) >= 1:
        centroids = {}
        for cond in COND_ORDER:
            sub = scores[scores["condition"] == cond]
            if len(sub) > 0:
                centroids[cond] = sub[coord_cols].mean(axis=0).values.astype(float)

        if all(c in centroids for c in COND_ORDER):
            Y = centroids["Young"]
            A = centroids["Aged"]
            I = centroids["Intervention"]

            dAY = np.linalg.norm(A - Y)
            dIY = np.linalg.norm(I - Y)
            dIA = np.linalg.norm(I - A)

            out["dist_Aged_to_Young_AL"] = dAY
            out["dist_Intervention_to_Young_AL"] = dIY
            out["dist_Intervention_to_Aged_AL"] = dIA
            out["young_proximity_gain"] = (dAY - dIY) / (dAY + 1e-12)

            v = A - Y
            t = float(np.dot(I - Y, v) / (np.dot(v, v) + 1e-12))
            projection = Y + t * v
            off_axis = float(np.linalg.norm(I - projection))
            out["branch_off_axis_distance_AL"] = off_axis
            out["intervention_position_on_YA_line_t"] = t

            # within spread standardization
            spread = []
            for cond in ["Young", "Aged"]:
                sub = scores[scores["condition"] == cond]
                if len(sub) > 1:
                    X = sub[coord_cols].values.astype(float)
                    cen = X.mean(axis=0, keepdims=True)
                    spread.extend(np.linalg.norm(X - cen, axis=1).tolist())
            pooled = float(np.sqrt(np.mean(np.square(spread)))) if len(spread) else np.nan
            out["pooled_within_spread_AL"] = pooled
            out["branch_off_axis_z_AL"] = off_axis / (pooled + 1e-12)

            out["Q_recovery_cos_AgedToIntervention_vs_AgedToYoung"] = cosine(I - A, Y - A)

    # classification
    RA = out.get("axial_rejuvenation_RA", np.nan)
    br = out.get("burden_release_score", np.nan)
    sr = out.get("service_recovery_score", np.nan)
    bz = out.get("branch_off_axis_z_AL", np.nan)

    if np.isfinite(RA) and RA >= 0.25 and ((np.isfinite(br) and br >= 0.25) or (np.isfinite(sr) and sr >= 0.25)):
        if np.isfinite(bz) and bz >= 0.25:
            out["recovery_class"] = "recoverable_branch_like_reorganization"
        else:
            out["recovery_class"] = "partial_axial_rejuvenation"
    elif np.isfinite(bz) and bz >= 0.35:
        out["recovery_class"] = "compensatory_lateral_reorganization"
    else:
        out["recovery_class"] = "weak_or_no_recovery"

    return out


def branch_recovery_summary(scores: pd.DataFrame, out_dir: str) -> pd.DataFrame:
    rows = [branch_summary_one(scores, "ALL")]
    for ct, sub in scores.groupby("cell_type"):
        if len(sub) >= 6 and sub["condition"].nunique() >= 3:
            rows.append(branch_summary_one(sub, str(ct)))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "recovery_by_celltype.csv"), index=False)
    return df


def gene_rescue_summary(adata_t: ad.AnnData, genes: List[str], out_dir: str, name: str) -> pd.DataFrame:
    genes = [g for g in genes if g in adata_t.var_names]
    if len(genes) == 0:
        return pd.DataFrame()

    means = condition_means(adata_t, genes=genes)
    if not all(c in means.index for c in COND_ORDER):
        return pd.DataFrame()

    rows = []
    for g in genes:
        y = means.loc["Young", g]
        a = means.loc["Aged", g]
        i = means.loc["Intervention", g]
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
    df.to_csv(os.path.join(out_dir, f"gene_rescue_{name}_FULL.csv"), index=False)
    df.head(30).to_csv(os.path.join(out_dir, f"top_{name}_rescued.csv"), index=False)

    summary = pd.DataFrame([{
        "gene_set": name,
        "n_genes": len(df),
        "n_reversed": int(df["reversed_by_intervention"].sum()),
        "fraction_reversed": float(df["reversed_by_intervention"].mean()),
        "n_over_reversed": int(df["over_reversed"].sum()),
        "median_rescue_fraction": float(df["rescue_fraction"].median()),
        "mean_rescue_fraction": float(df["rescue_fraction"].mean()),
    }])
    summary.to_csv(os.path.join(out_dir, f"gene_rescue_summary_{name}.csv"), index=False)
    return df


# =============================================================================
# 9. PLOTS
# =============================================================================

def centroid_table(scores: pd.DataFrame, y_col: str) -> pd.DataFrame:
    rows = []
    for cond in COND_ORDER:
        sub = scores[scores["condition"] == cond]
        if len(sub) == 0:
            continue
        rows.append({
            "condition": cond,
            "x": sub["A"].mean(),
            "y": sub[y_col].mean(),
            "EA": sub["axial_energy"].mean(),
            "EL": sub["lateral_energy"].mean(),
        })
    return pd.DataFrame(rows)


def draw_emergence_map(ax, scores: pd.DataFrame, title: str):
    y_col = "LPC1" if "LPC1" in scores.columns else "L_norm"

    for cond in COND_ORDER:
        sub = scores[scores["condition"] == cond]
        if len(sub) == 0:
            continue
        ax.scatter(
            sub["A"], sub[y_col],
            s=POINT_SIZE,
            alpha=POINT_ALPHA,
            color=COND_COLORS[cond],
            label=COND_DISPLAY[cond],
            edgecolors="none",
            rasterized=False,
        )

    cen = centroid_table(scores, y_col)
    cmap = {r["condition"]: (r["x"], r["y"]) for _, r in cen.iterrows()}

    for _, r in cen.iterrows():
        cond = r["condition"]
        # 垂直虚线：从大点垂直落到当前 y 轴下限
        ax.plot(
            [r["x"], r["x"]],
            [ax.get_ylim()[0], r["y"]],
            linestyle="--",
            linewidth=1.5,
            color=COND_COLORS[cond],
            alpha=0.6,
            zorder=3,          # 在散点之上、大点之下
        )
        ax.scatter(r["x"], r["y"], s=CENTROID_SIZE, color=COND_COLORS[cond],
                   edgecolors="white", linewidths=1.2, zorder=5)
        ax.text(r["x"], r["y"], " " + COND_DISPLAY[cond], fontsize=8.5,
            weight="bold", ha="left", va="center")
    
    if "Young" in cmap and "Aged" in cmap:
        ax.annotate("", xy=cmap["Aged"], xytext=cmap["Young"],
                    arrowprops=dict(arrowstyle="->, head_width=0.5,head_length=0.6", lw=ARROW_LW, color="#333333", shrinkA=5, shrinkB=5))
    if "Aged" in cmap and "Intervention" in cmap:
        ax.annotate("", xy=cmap["Intervention"], xytext=cmap["Aged"],
                    arrowprops=dict(arrowstyle="->, head_width=0.5,head_length=0.6", lw=ARROW_LW, linestyle="--", color="#333333", shrinkA=5, shrinkB=5))

    ax.axvline(0, color="#BBBBBB", lw=0.8, linestyle=":")
    ax.axhline(0, color="#BBBBBB", lw=0.8, linestyle=":")

    xlim, ylim = robust_limits(scores["A"], scores[y_col])
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_aspect("equal", adjustable="box")

    ax.set_title(title, fontsize=11, pad=4)
    ax.tick_params(labelsize=8)

    # Energy box
    #lines = []
    #for _, r in cen.iterrows():
    #    c = r["condition"]
    #    lines.append(f"{COND_DISPLAY[c]}: EA={r['EA']:.2f}, EL={r['EL']:.2f}")
    #ax.text(0.98, 0.98, "\n".join(lines), transform=ax.transAxes, ha="right", va="top",
    #        fontsize=7.5, bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.80, edgecolor="#DDDDDD"))

    #return y_col


def plot_tissue(scores: pd.DataFrame, out_dir: str, tissue_name: str):
    if not MAKE_PLOTS:
        return

    fig, ax = plt.subplots(figsize=(6.5, 5.0))
    draw_emergence_map(ax, scores, tissue_name)
    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", color=COND_COLORS[c], label=COND_DISPLAY[c], markersize=7)
        for c in COND_ORDER
    ]
    ax.legend(handles=handles, frameon=False, loc="lower right")
    ax.set_xlabel("Axial burden coordinate A")
    ax.set_ylabel("Lateral branch coordinate (LPC1)")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "01_MAIN_emergence_map.png"), dpi=DPI, bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, "01_MAIN_emergence_map.pdf"), bbox_inches="tight")
    plt.close(fig)

    energy = scores.groupby("condition")[["axial_energy", "lateral_energy"]].mean().reindex(COND_ORDER)
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    energy.plot(kind="bar", stacked=True, ax=ax, color=["#888888", "#D9D9D9"])
    ax.axhline(PHI_INV, linestyle="--", linewidth=1.0, color="#666666")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Mean energy fraction")
    ax.set_xlabel("")
    ax.set_title("Axial / lateral energy allocation")
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "02_energy_allocation_plot.png"), dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def plot_all_tissues(report_dir: str, tissue_names: List[str]):
    score_paths = []
    valid = []
    tissue_names = TISSUE_PLOT_ORDER
    for t in tissue_names:
        tsafe = safe_tissue_name(t)
        p = os.path.join(report_dir, tsafe, "06_core_metacell_scores.csv")
        if os.path.exists(p):
            score_paths.append(p)
            valid.append(t)

    if len(score_paths) == 0:
        return

    n = len(score_paths)
    ncols = 3 if n >= 9 else (2 if n > 1 else 1)
    nrows = int(math.ceil(n / ncols))

    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 4.0 * nrows), squeeze=False)
    axes = axes.ravel()

    for ax, p, t in zip(axes, score_paths, valid):
        df = pd.read_csv(p)
        draw_emergence_map(ax, df, str(t))

    for ax in axes[len(score_paths):]:
        ax.axis("off")

    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", color=COND_COLORS[c], label=COND_DISPLAY[c], markersize=7)
        for c in COND_ORDER
    ]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.995))
    fig.supxlabel("Axial burden coordinate A", fontsize=12, y=0.03)
    fig.supylabel("Lateral branch coordinate (LPC1)", fontsize=12, x=0.01)
    fig.suptitle("Tissue-level projection into the generalized life-emergence geometry", fontsize=16, y=1.02)

    fig.tight_layout(rect=[0.02, 0.04, 1, 0.965])
    fig.savefig(os.path.join(report_dir, "00_MAIN_all_tissues_emergence_map_CLEAN.png"), dpi=DPI, bbox_inches="tight")
    fig.savefig(os.path.join(report_dir, "00_MAIN_all_tissues_emergence_map_CLEAN.pdf"), bbox_inches="tight")
    plt.close(fig)


# =============================================================================
# 10. TISSUE RUN AND MAIN
# =============================================================================

def safe_tissue_name(t: str) -> str:
    return str(t).replace("/", "_").replace("\\", "_").replace(" ", "_")


def run_one_tissue(adata: ad.AnnData, tissue_name: str, aging_genes: List[str], source_file: str, report_dir: str) -> Dict[str, Any]:
    tsafe = safe_tissue_name(tissue_name)
    out_dir = os.path.join(report_dir, tsafe)
    mkdir(out_dir)

    print("\n" + "=" * 90)
    print(f"[TISSUE] {tissue_name} from {source_file}")
    print("=" * 90)

    adata_t = adata[adata.obs["tissue_std"].astype(str).values == str(tissue_name)].copy()
    print(f"Cells: {adata_t.n_obs}, genes: {adata_t.n_vars}")

    gene_sets = derive_tissue_specific_gene_sets(adata_t, tissue_name, aging_genes, out_dir)
    meta, Xmc, field_genes = build_metacells(adata_t, gene_sets["field_genes"], out_dir)

    latent = build_latent_base(Xmc, field_genes, gene_sets, out_dir)
    scores, selected_axis, axis_vec, axis_q = choose_axis(
        latent["Z"], meta,
        latent["burden_score"], latent["service_score"], latent["aging_score_z"],
        out_dir
    )

    scores.to_csv(os.path.join(out_dir, "metacell_scores_FULL.csv"), index=False)

    # Compact core scores.
    keep_cols = [
        "metacell_id", "tissue", "condition", "sample", "cell_type", "n_cells",
        "A", "L_norm", "LPC1", "theta_deg", "axial_energy", "lateral_energy",
        "tissue_burden_score", "tissue_service_score", "aging_template_score_z",
        "selected_axis", "axis_phi_energy_status", "axis_quality_status",
    ]
    keep_cols = [c for c in keep_cols if c in scores.columns]
    scores[keep_cols].to_csv(os.path.join(out_dir, "06_core_metacell_scores.csv"), index=False)

    energy = summarize_energy(scores)
    energy.to_csv(os.path.join(out_dir, "02_energy_allocation_by_condition.csv"), index=False)

    recovery = branch_recovery_summary(scores, out_dir)
    recovery.to_csv(os.path.join(out_dir, "03_recovery_by_celltype.csv"), index=False)

    gene_rescue_summary(adata_t, gene_sets["burden_genes"], out_dir, "burden_genes")
    gene_rescue_summary(adata_t, gene_sets["service_lost_genes"], out_dir, "service_genes")

    # Copy readable top genes names.
    top_b_src = os.path.join(out_dir, "top_burden_genes_rescued.csv")
    top_s_src = os.path.join(out_dir, "top_service_genes_rescued.csv")
    if os.path.exists(top_b_src):
        os.replace(top_b_src, os.path.join(out_dir, "07_top_burden_genes_rescued.csv"))
    if os.path.exists(top_s_src):
        os.replace(top_s_src, os.path.join(out_dir, "08_top_service_genes_recovered.csv"))

    plot_tissue(scores, out_dir, tissue_name)

    # Tissue summary.
    allrow = recovery[recovery["subset"] == "ALL"].iloc[0].to_dict() if len(recovery) else {}
    qrow = axis_q.iloc[0].to_dict() if len(axis_q) else {}

    summary = {
        "source_file": source_file,
        "tissue": tissue_name,
        "n_cells": int(adata_t.n_obs),
        "n_metacells": int(len(scores)),
        "n_field_genes": int(len(field_genes)),
        "n_burden_genes": int(len(gene_sets["burden_genes"])),
        "n_service_lost_genes": int(len(gene_sets["service_lost_genes"])),
        "selected_axis": selected_axis,
        "axis_quality_status": qrow.get("axis_quality_status", np.nan),
        "phi_energy_status": qrow.get("phi_energy_status", np.nan),
        "phi_energy_distance": qrow.get("phi_energy_distance", np.nan),
        "mean_axial_energy_YoungAged": qrow.get("mean_axial_energy_YoungAged", np.nan),
        "mean_lateral_energy_YoungAged": qrow.get("mean_lateral_energy_YoungAged", np.nan),
        "target_axial_phi_minus2": PHI_INV2,
        "target_lateral_phi_minus1": PHI_INV,
        "cohen_d_A_Young_to_Aged": qrow.get("cohen_d_A_Young_to_Aged", np.nan),
        "axial_rejuvenation_RA": allrow.get("axial_rejuvenation_RA", np.nan),
        "burden_release_score": allrow.get("burden_release_score", np.nan),
        "service_recovery_score": allrow.get("service_recovery_score", np.nan),
        "young_proximity_gain": allrow.get("young_proximity_gain", np.nan),
        "branch_off_axis_z_AL": allrow.get("branch_off_axis_z_AL", np.nan),
        "Q_recovery_cos_AgedToIntervention_vs_AgedToYoung": allrow.get("Q_recovery_cos_AgedToIntervention_vs_AgedToYoung", np.nan),
        "recovery_class": allrow.get("recovery_class", np.nan),
    }

    pd.DataFrame([summary]).to_csv(os.path.join(out_dir, "04_tissue_summary.csv"), index=False)
    print(f"[DONE] {tissue_name}: axis={selected_axis}, status={summary['axis_quality_status']}")
    return summary


def main():
    mkdir(OUT_DIR)
    if DIRECT_OUTPUT_NO_MINIMAL_SUBFOLDER:
        report_dir = OUT_DIR
    else:
        report_dir = os.path.join(OUT_DIR, "_MINIMAL_REPORT")
        mkdir(report_dir)

    save_json(TEMPLATE, os.path.join(report_dir, "fixed_generalized_emergence_geometry_template.json"))

    files = discover_h5ad_files(H5AD_INPUT_DIR, H5AD_FILE_GLOB)
    print("Discovered h5ad files:")
    for f in files:
        print("  -", f)

    all_summaries = []
    processed_tissues = []

    for h5ad_path in files:
        print("\n" + "#" * 90)
        print(f"[FILE] {os.path.basename(h5ad_path)}")
        print("#" * 90)

        adata = sc.read_h5ad(h5ad_path)
        adata = prepare_adata(adata, h5ad_path=h5ad_path)

        gene_map = make_unique_gene_mapping(list(adata.var_names))
        aging_genes = load_local_aging_genes(gene_map, report_dir)
        print(f"Mapped aging genes: {len(aging_genes)}")

        tissues = select_tissues(adata)

        for tissue_name in tissues:
            tissue_key = str(tissue_name)
            if tissue_key in processed_tissues:
                warnings.warn(f"Skipping duplicate tissue {tissue_key} from {os.path.basename(h5ad_path)}")
                continue
            try:
                summary = run_one_tissue(adata, tissue_key, aging_genes, os.path.basename(h5ad_path), report_dir)
                all_summaries.append(summary)
                processed_tissues.append(tissue_key)
            except Exception as e:
                warnings.warn(f"Failed tissue {tissue_key} from {h5ad_path}: {e}")

    if len(all_summaries) == 0:
        raise RuntimeError("No tissues processed successfully.")

    all_df = pd.DataFrame(all_summaries)
    all_df.to_csv(os.path.join(report_dir, "00_MAIN_tissue_projection_summary.csv"), index=False)

    plot_all_tissues(report_dir, processed_tissues)

    readme = [
        "PUBLIC RANKED-DOMAIN AXIAL SERVICE REPORT",
        "Open first:",
        "1. 00_MAIN_all_tissues_emergence_map_CLEAN.png",
        "2. 00_MAIN_tissue_projection_summary.csv",
        "",
        "Per tissue:",
        "01_MAIN_emergence_map.png",
        "02_energy_allocation_by_condition.csv",
        "03_recovery_by_celltype.csv",
        "04_tissue_summary.csv",
        "axis_candidate_quality.csv",
        "07_top_burden_genes_rescued.csv",
        "08_top_service_genes_recovered.csv",
        "",
        "Axis check:",
        "Axial service genes are top-ranked public-domain genes selected without hard gene-level cutoffs or manual gene blacklists.",
        "phi_energy_status tells whether EA/EL is close to phi^-2/phi^-1.",
        "If status is FAIL_phi_energy_rethink_axis or WEAK_AXIS_RETHINK, the current axial definition should not be over-interpreted.",
    ]
    with open(os.path.join(report_dir, "README.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(readme))

    print("\n" + "=" * 90)
    print("ALL DONE")
    print("Open:")
    print(report_dir)
    print("=" * 90)


if __name__ == "__main__":
    main()