import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6; lx=pd.read_pickle('lx.pkl'); T=pd.read_pickle('panels.pkl')
V=[f'S{i}' for i in range(1,6)]; L=['S6','S7','S8','S9']; C=[f'S{i}' for i in range(10,15)]
r=pd.read_csv('DE_Luc_vs_Vehicle.csv',index_col=0); sig=r[r.padj<0.05].copy()
print("sig",len(sig),"up",(sig.log2FoldChange>0).sum(),"down",(sig.log2FoldChange<0).sum())
# within-group residual correlation of each gene with contaminant scores (Vehicle+Luc+Cd33, group-centered)
grp={**{s:'V' for s in V},**{s:'L' for s in L},**{s:'C' for s in C}}
def gc(df): return df.T.groupby(pd.Series(grp)).transform(lambda x:x-x.mean()).T
cs=np.log2(T.loc[['Neutrophil','BAM (Lyve1/Mrc1)','B/plasma','Monocyte','Oligo','Astrocyte','Endothelial','Blood (Hb)','T/NK']]+1)
csr=gc(cs); gx=gc(lx.reindex(sig.index).dropna())
cor=pd.DataFrame({k:gx.T.corrwith(csr.loc[k]) for k in cs.index})
sig=sig.join(cor.round(2)); sig['best_contam']=cor.idxmax(1); sig['best_r']=cor.max(1).round(2)
sig['V_cpm']=cpm.loc[sig.index,V].mean(1).round(1); sig['L_cpm']=cpm.loc[sig.index,L].mean(1).round(1); sig['C_cpm']=cpm.loc[sig.index,C].mean(1).round(1)
sig['likely_contam']=sig.best_r>0.6
pd.set_option('display.width',250)
cols=['gene','log2FoldChange','padj','V_cpm','L_cpm','C_cpm','best_contam','best_r']
print("\n== DOWN in Luc (top 60 by padj)"); print(sig[sig.log2FoldChange<0].sort_values('padj').head(60)[cols].round(3).to_string())
print("\n== UP in Luc"); print(sig[sig.log2FoldChange>0].sort_values('padj')[cols].round(3).to_string())
print("\nlikely contaminant-driven (within-group r>0.6):",sig.likely_contam.sum(),"of",len(sig)); print(sig.groupby(['best_contam',sig.likely_contam]).size().unstack(fill_value=0))
sig.to_csv('LucVeh_sig_annotated.csv')
