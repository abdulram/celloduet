import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
import pydeseq2; print("pydeseq2",pydeseq2.__version__)
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6
luc=['S6','S7','S8','S9']; cd=['S10','S12','S13','S14']  # S11 excluded
r=pd.read_csv('DE_Cd33_vs_Luc_noS11.csv',index_col=0)
# 1) raw CPM for key genes, per sample
g=['Cd33','Il1b','Ptgs2','Cxcl10','Clec4e','Mt2','Cdkn1a','Nfkbia','Tnf','P2ry12','Cx3cr1','Sall1','Tmem119']
n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
t=cpm.loc[[n2i[x] for x in g],luc+cd].round(0).astype(int); t.index=g
t['Luc_mean']=cpm.loc[[n2i[x] for x in g],luc].mean(1).values.round(0); t['Cd33_mean']=cpm.loc[[n2i[x] for x in g],cd].mean(1).values.round(0)
t['raw_log2(Cd33/Luc)']=np.log2((t.Cd33_mean+0.5)/(t.Luc_mean+0.5)).round(2)
t['DESeq2_LFC']=r.reindex([n2i[x] for x in g]).log2FoldChange.round(2).values
print(t.to_string())
# 2) genome-wide: DESeq2 LFC vs naive log2 ratio of CPM means
naive=np.log2((cpm.loc[r.index,cd].mean(1)+0.5)/(cpm.loc[r.index,luc].mean(1)+0.5))
ok=r.baseMean>20
print("\ncorr(DESeq2 LFC, naive log2 Cd33/Luc), baseMean>20:",np.corrcoef(r.log2FoldChange[ok],naive[ok])[0,1].round(3))
sig=r.padj<0.05; print("sign agreement among padj<0.05 genes:",(np.sign(r.log2FoldChange[sig])==np.sign(naive[sig])).mean())
# 3) stat sign matches LFC sign (GSEA ranks by stat)
print("stat and LFC same sign:",(np.sign(r.stat.dropna())==np.sign(r.log2FoldChange[r.stat.notna()])).mean())
# 4) wilcoxon-free check: each Cd33 sample vs each Luc sample for Cd33 and Il1b
for x in ['Cd33','Il1b','P2ry12']:
    v=cpm.loc[n2i[x]]; print(x,"Cd33>Luc pairs:",sum(v[a]>v[b] for a in cd for b in luc),"/16")
