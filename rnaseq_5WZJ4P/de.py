import pandas as pd, numpy as np, warnings, logging; warnings.filterwarnings('ignore'); logging.disable(logging.WARNING)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6
grp={**{f'S{i}':'Vehicle' for i in range(1,6)},**{f'S{i}':'Luc' for i in range(6,10)},**{f'S{i}':'Cd33' for i in range(10,15)}}
meta=pd.DataFrame({'group':pd.Series(grp)}).loc[cnt.columns]
n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
for g in ['Cd33','Siglecf','Trem2','Tyrobp']:
    print(g,{k:round(cpm.loc[n2i[g],[s for s in cnt.columns if grp[s]==k]].mean(),1) for k in ['Vehicle','Luc','Cd33']}, cpm.loc[n2i[g]].round(0).astype(int).tolist())
X=cnt.round().astype(int); X=X[(cpm>=1).sum(1)>=4]
def run(cols,label,contrast):
    d=DeseqDataSet(counts=X[cols].T,metadata=meta.loc[cols],design='~group',inference=DefaultInference(n_cpus=4),quiet=True); d.deseq2()
    s=DeseqStats(d,contrast=['group',*contrast],quiet=True); s.summary(); r=s.results_df.copy()
    r.insert(0,'gene',ann.gene_name.reindex(r.index)); r=r.sort_values('padj')
    sig=r[r.padj<0.05]; print(f"\n== {label}: padj<0.05: {len(sig)} (up {int((sig.log2FoldChange>0).sum())}, down {int((sig.log2FoldChange<0).sum())}); |LFC|>1: {int((sig.log2FoldChange.abs()>1).sum())}")
    print(sig.head(25)[['gene','baseMean','log2FoldChange','padj']].round(3).to_string())
    r.to_csv(f'DE_{contrast[0]}_vs_{contrast[1]}{label.split()[-1] if "noS11" in label else ""}.csv'); return r
A=list(cnt.columns); noS11=[c for c in A if c!='S11']
run(A,'Cd33 vs Luc',['Cd33','Luc']); run(A,'Luc vs Vehicle',['Luc','Vehicle']); run(A,'Cd33 vs Vehicle',['Cd33','Vehicle'])
run(noS11,'Cd33 vs Luc noS11',['Cd33','Luc'])
