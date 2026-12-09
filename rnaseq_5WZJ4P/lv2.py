import pandas as pd, numpy as np, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet; from pydeseq2.ds import DeseqStats; from pydeseq2.default_inference import DefaultInference
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6
n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
V=[f'S{i}' for i in range(1,6)]; L=['S6','S7','S8','S9']; C=[f'S{i}' for i in range(10,15)]
def show(gs,title):
    ids=[n2i[g] for g in gs if g in n2i]; t=cpm.loc[ids].round(1); t.index=[g for g in gs if g in n2i]
    out=pd.DataFrame({'Veh':t[V].mean(1),'Luc':t[L].mean(1),'Cd33':t[C].mean(1)}).round(1)
    out['L/V log2']=np.log2((out.Luc+0.5)/(out.Veh+0.5)).round(2); out['per-sample Veh']=t[V].round(0).astype(int).values.tolist(); out['per-sample Luc']=t[L].round(0).astype(int).values.tolist()
    print(f"\n== {title}\n",out.to_string())
show(['Lyve1','Cd163','F13a1','Mrc1','Pf4','Ms4a7','Cbr2','Cd38','Siglec1','Folr2','Clec10a','Dab2','Apoe','Ms4a6c'],'BAM markers')
show(['Tlr7','Tlr3','Tlr13','Ddx58','Ifih1','Ifit1','Ifit3','Isg15','Irf7','Rsad2','Oasl1','Usp18','Cxcl10'],'siRNA/innate RNA sensing & ISGs')
show(['Cxcl13','Ccl19','Ccl21a','Ltb','Cxcr5','Cd19','Ms4a1','Cr2'],'Cxcl13 & B-follicle context')
show(['Lamp1','Lamp2','Cd68','Ctsb','Ctsd','Man2b1','Acp2','Hexa','Gba1','Atp6v0d2','Tfeb','Npc2','Lipa','Grn'],'Lysosome / endolysosomal')
# contamination covariates
T=pd.read_pickle('panels.pkl')
cov=pd.DataFrame({'blood_myeloid':np.log2(T.loc['Neutrophil']+T.loc['Monocyte']+1),'glia':np.log2(T.loc['Astrocyte']+T.loc['Oligo']+1),'bplasma':np.log2(T.loc['B/plasma']+1)})
cov=(cov-cov.mean())/cov.std(); print("\ncovariates (z):\n",cov.round(2).T.to_string())
grp={**{s:'Vehicle' for s in V},**{s:'Luc' for s in L},**{s:'Cd33' for s in C}}
meta=cov.copy(); meta['group']=pd.Series(grp)
X=cnt.round().astype(int); X=X[(cpm>=1).sum(1)>=4].T
d=DeseqDataSet(counts=X,metadata=meta.loc[X.index],design='~ blood_myeloid + glia + bplasma + group',inference=DefaultInference(n_cpus=4),quiet=True); d.deseq2()
s=DeseqStats(d,contrast=['group','Luc','Vehicle'],quiet=True); s.summary(); r=s.results_df; r.insert(0,'gene',ann.gene_name.reindex(r.index)); r=r.sort_values('padj')
r.to_csv('DE_Luc_vs_Vehicle_adjusted.csv')
sg=r[r.padj<0.05]; print(f"\n== ADJUSTED Luc vs Vehicle: padj<0.05 {len(sg)} (up {(sg.log2FoldChange>0).sum()}, down {(sg.log2FoldChange<0).sum()})")
print(sg.head(50)[['gene','baseMean','log2FoldChange','padj']].round(3).to_string())
raw=pd.read_csv('DE_Luc_vs_Vehicle.csv',index_col=0); rs=set(raw[raw.padj<0.05].index); a=set(sg.index)
print("overlap raw∩adj",len(rs&a),"raw only",len(rs-a),"adj only",len(a-rs))
# sanity: Cd33 vs Luc in adjusted model
s2=DeseqStats(d,contrast=['group','Cd33','Luc'],quiet=True); s2.summary(); r2=s2.results_df; r2.insert(0,'gene',ann.gene_name.reindex(r2.index))
r2.sort_values('padj').to_csv('DE_Cd33_vs_Luc_adjusted.csv'); print("Cd33 vs Luc adjusted sig:",(r2.padj<0.05).sum(), "Cd33 LFC",r2.loc[n2i['Cd33'],'log2FoldChange'].round(2))
