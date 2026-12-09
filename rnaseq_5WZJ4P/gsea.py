import pandas as pd, numpy as np, gseapy as gp, glob, warnings, sys; warnings.filterwarnings('ignore')
G='/tmp/claude-0/s/475895541438/scratchpad/gmt/'
def readgmt(f): return {l.split('\t')[0]:l.rstrip('\n').split('\t')[2:] for l in open(f)}
lib={}
for f,tag in [('mh.all','Hallmark'),('m2.cp.reactome','Reactome'),('m2.cp.wikipathways','WikiPathways'),('m5.go.bp','GO_BP')]:
    lib[tag]=readgmt(glob.glob(G+f+'*.gmt')[0])
# curated CD33/TREM2-axis microglial programs
cur={
 'CURATED_DAM_STAGE2_TREM2_DEPENDENT':['Spp1','Itgax','Axl','Lilrb4a','Clec7a','Csf1','Cst7','Lpl','Cd9','Ccl6','Igf1','Gpnmb','Lgals3','Cd63','Ank','Fabp5','Ctsl','Cd68'],
 'CURATED_DAM_STAGE1_TREM2_INDEPENDENT':['Tyrobp','Apoe','B2m','Fth1','Lyz2','Ctsb','Ctsd','Timp2','H2-D1','Cstb'],
 'CURATED_MICROGLIA_HOMEOSTATIC':['P2ry12','P2ry13','Tmem119','Cx3cr1','Sall1','Fcrls','Siglech','Gpr34','Olfml3','Csf1r','Hexb','Tgfbr1','Selplg','Slc2a5','Mef2c','Serinc3','Cd33'],
 'CURATED_ITAM_ITIM_SIGNALING_NODES':['Trem2','Tyrobp','Fcer1g','Syk','Lyn','Btk','Plcg2','Vav1','Pik3cd','Ptpn6','Ptpn11','Inpp5d','Cd33','Siglece','Siglech','Pirb','Lilrb4a','Lilrb4b','Cd22','Sirpa'],
}
lib['Curated']=cur
CD33_SETS=['REACTOME_DAP12_SIGNALING','REACTOME_DAP12_INTERACTIONS','WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA','WP_MICROGLIA_PATHOGEN_PHAGOCYTOSIS_PATHWAY',
 'REACTOME_FCGAMMA_RECEPTOR_FCGR_DEPENDENT_PHAGOCYTOSIS','GOBP_PHAGOCYTOSIS','GOBP_PHAGOCYTOSIS_ENGULFMENT','GOBP_POSITIVE_REGULATION_OF_PHAGOCYTOSIS','GOBP_NEGATIVE_REGULATION_OF_PHAGOCYTOSIS',
 'GOBP_AMYLOID_BETA_CLEARANCE','GOBP_RESPONSE_TO_AMYLOID_BETA','WP_ALZHEIMERS_DISEASE','REACTOME_COMPLEMENT_CASCADE','GOBP_COMPLEMENT_ACTIVATION',
 'GOBP_MICROGLIAL_CELL_ACTIVATION_INVOLVED_IN_IMMUNE_RESPONSE','GOBP_POSITIVE_REGULATION_OF_MICROGLIAL_CELL_ACTIVATION','GOBP_NEGATIVE_REGULATION_OF_MICROGLIAL_CELL_ACTIVATION','GOBP_MICROGLIAL_CELL_MIGRATION',
 'REACTOME_INTERLEUKIN_1_SIGNALING','REACTOME_TOLL_LIKE_RECEPTOR_CASCADES','REACTOME_THE_NLRP3_INFLAMMASOME','REACTOME_ROS_AND_RNS_PRODUCTION_IN_PHAGOCYTES',
 'HALLMARK_TNFA_SIGNALING_VIA_NFKB','HALLMARK_INFLAMMATORY_RESPONSE','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_INTERFERON_ALPHA_RESPONSE','HALLMARK_IL6_JAK_STAT3_SIGNALING','HALLMARK_COMPLEMENT','HALLMARK_P53_PATHWAY']+list(cur)
out={}
for de in ['DE_Cd33_vs_Luc.csv','DE_Cd33_vs_Luc_noS11.csv','DE_Cd33_vs_Vehicle.csv']:
    r=pd.read_csv(de,index_col=0).dropna(subset=['stat','gene'])
    rnk=r.groupby('gene').stat.mean().sort_values(ascending=False)
    allres=[]
    for tag,gs in lib.items():
        res=gp.prerank(rnk=rnk,gene_sets=gs,permutation_num=1000,min_size=10 if tag!='Curated' else 5,max_size=500,seed=42,threads=8,outdir=None,verbose=False).res2d
        res['collection']=tag; allres.append(res)
    R=pd.concat(allres)[['collection','Term','NES','NOM p-val','FDR q-val','Lead_genes']]
    R[['NES','NOM p-val','FDR q-val']]=R[['NES','NOM p-val','FDR q-val']].astype(float)
    R=R.sort_values('NES',ascending=False); out[de]=R
    key=de.replace('DE_','').replace('.csv','')
    R.to_csv(f'GSEA_{key}.csv',index=False)
    print(f"\n######## {key}  (ranked genes {len(rnk)})")
    for tag in ['Hallmark','Reactome','WikiPathways','GO_BP']:
        s=R[(R.collection==tag)&(R['FDR q-val']<0.05)]
        print(f"-- {tag}: FDR<0.05 up {int((s.NES>0).sum())}, down {int((s.NES<0).sum())}")
        print(pd.concat([s.head(8),s.tail(5) if (s.NES<0).any() else s.head(0)]).drop_duplicates('Term')[['Term','NES','FDR q-val']].round(3).to_string(index=False))
    c=R[R.Term.isin(CD33_SETS)].set_index('Term').reindex(CD33_SETS).dropna(subset=['NES'])
    print("-- CD33-focused sets:"); print(c[['NES','NOM p-val','FDR q-val']].round(3).to_string())
pd.to_pickle(out,'gsea_all.pkl')
