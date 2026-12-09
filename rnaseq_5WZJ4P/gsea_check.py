import pandas as pd, numpy as np, gseapy as gp, warnings; warnings.filterwarnings('ignore')
exec(open('gsea.py').read().split("lib['Curated']=cur")[0].split("lib={}")[0])  # imports, readgmt
cur={
 'CURATED_DAM_STAGE2_TREM2_DEPENDENT':['Spp1','Itgax','Axl','Lilrb4a','Clec7a','Csf1','Cst7','Lpl','Cd9','Ccl6','Igf1','Gpnmb','Lgals3','Cd63','Ank','Fabp5','Ctsl','Cd68'],
 'CURATED_DAM_STAGE1_TREM2_INDEPENDENT':['Tyrobp','Apoe','B2m','Fth1','Lyz2','Ctsb','Ctsd','Timp2','H2-D1','Cstb'],
 'CURATED_MICROGLIA_HOMEOSTATIC':['P2ry12','P2ry13','Tmem119','Cx3cr1','Sall1','Fcrls','Siglech','Gpr34','Olfml3','Csf1r','Hexb','Tgfbr1','Selplg','Slc2a5','Mef2c','Serinc3'],
 'CURATED_ITAM_ITIM_SIGNALING_NODES':['Trem2','Tyrobp','Fcer1g','Syk','Lyn','Btk','Plcg2','Vav1','Pik3cd','Ptpn6','Ptpn11','Inpp5d','Siglece','Siglech','Pirb','Lilrb4a','Lilrb4b','Cd22','Sirpa'],
}
G='/tmp/claude-0/s/475895541438/scratchpad/gmt/'; import glob
wp=readgmt(glob.glob(G+'m2.cp.wikipathways*')[0]); re_=readgmt(glob.glob(G+'m2.cp.reactome*')[0])
for k in ['WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA','REACTOME_DAP12_SIGNALING','REACTOME_DAP12_INTERACTIONS']:
    s=(wp|re_)[k]; print(k,len(s),'contains Cd33:', 'Cd33' in s)
pd.to_pickle(cur,'curated_sets.pkl')
rows=[]
for de in ['DE_Cd33_vs_Luc.csv','DE_Cd33_vs_Luc_noS11.csv','DE_Cd33_vs_Vehicle.csv']:
    r=pd.read_csv(de,index_col=0).dropna(subset=['stat','gene']); rnk=r.groupby('gene').stat.mean().sort_values(ascending=False)
    res=gp.prerank(rnk=rnk,gene_sets=cur,permutation_num=1000,min_size=5,seed=42,outdir=None,verbose=False).res2d
    res['contrast']=de; rows.append(res[['contrast','Term','NES','NOM p-val','FDR q-val','Lead_genes']])
    if 'noS11' in de: print(res[['Term','NES','FDR q-val','Lead_genes']].to_string())
R=pd.concat(rows); R.to_csv('GSEA_curated_noCd33.csv',index=False)
print(R.pivot(index='Term',columns='contrast',values='NES').round(2).to_string())
# per-sample scores: mean z of log expr per set, for each sample
lx=pd.read_pickle('lx.pkl'); ann=pd.read_pickle('ann.pkl'); nm=ann.gene_name.reindex(lx.index)
L=lx.groupby(nm).mean(); Z=L.sub(L.mean(1),axis=0).div(L.std(1)+1e-9,axis=0)
sets={**cur,'HALLMARK_TNFA_SIGNALING_VIA_NFKB':readgmt(glob.glob(G+'mh.all*')[0])['HALLMARK_TNFA_SIGNALING_VIA_NFKB'],
      'HALLMARK_INTERFERON_ALPHA_RESPONSE':readgmt(glob.glob(G+'mh.all*')[0])['HALLMARK_INTERFERON_ALPHA_RESPONSE'],
      'WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA':wp['WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA']}
SC=pd.DataFrame({k:Z.loc[Z.index.intersection(v)].mean() for k,v in sets.items()}).T
SC.to_pickle('setscores.pkl'); print(SC.round(2).to_string())
T=pd.read_pickle('panels.pkl'); contam=np.log2(T.loc['B/plasma']+1)
print("\ncorr of set score with log B/plasma contamination (all 14):"); print(SC.T.corrwith(contam).round(2).to_string())
