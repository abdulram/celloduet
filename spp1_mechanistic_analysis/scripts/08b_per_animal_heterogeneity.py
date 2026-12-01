"""Per-animal module scores (microglia-intrinsic genes) alongside Spp1 level and carry-over, to show which animals
carry each module shift. Descriptive only: n = 3 per arm; correlations across 6 animals are dominated by the arm split
and are NOT evidence of mediation (README section 10)."""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

z = pd.read_csv(P("results/hypothesis_enrichment/module_zscore_intrinsic_per_sample.tsv"), sep="\t", index_col=0)
z.columns = [c.lstrip("X") for c in z.columns]; z = z[CD11B]
ann, cnt, cpm = load_matrix()
cov = pd.read_csv(P("results/differential_expression/design_covariates_CD11b.tsv"), sep="\t").set_index("sample")
spp1 = np.log2(cpm.loc[ann.index[ann.gene_name == "Spp1"][0], CD11B] + 1)
KEY = ["ST_DAM_brief_noSpp1", "ST_MGnD_noSpp1", "ST_plaque_associated", "H1_TREM2_dependent_DAM_targets_noSpp1", "H1_TREM2_TYROBP_ITAM_proximal",
       "H2_lysosomal_proteolysis", "H2_V_ATPase_acidification", "H2_TFEB_TFE3_CLEAR_targets", "H3a_cholesterol_biosynthesis_enzymes", "TF_SREBF2_targets",
       "H6_oxysterol_enzymes", "H3f_lysosomal_lipid_processing", "ST_homeostatic_brief", "ST_IRM_interferon_responsive", "ST_glucocorticoid_stress",
       "ST_stress_exvivo_activation", "TF_NFKB_RELA_targets", "H5_inflammasome_assembly_pyroptosis"]
T = z.loc[KEY].copy()
T.loc["Spp1_log2CPM"] = spp1.values; T.loc["carryover_score"] = cov.loc[CD11B, "carryover"].values; T.loc["pct_unmapped"] = cov.loc[CD11B, "pct_unmapped"].values
ntc, sp = CD11B[:3], CD11B[3:]
T["NTC_range"] = [f"{T.loc[i, ntc].min():.2f}..{T.loc[i, ntc].max():.2f}" for i in T.index]
T["Spp1_mice_below_NTC_min"] = [int((T.loc[i, sp] < T.loc[i, ntc].min()).sum()) for i in T.index]
T["Spp1_mice_above_NTC_max"] = [int((T.loc[i, sp] > T.loc[i, ntc].max()).sum()) for i in T.index]
T["spearman_vs_Spp1_all6"] = [stats.spearmanr(T.loc[i, CD11B].astype(float), spp1.values)[0] for i in T.index]
T["note"] = "descriptive; across-6 correlation includes the treatment split"
T.to_csv(P("results/network/per_animal_module_scores.tsv"), sep="\t")
print(T.round(2).to_string())
