import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.decomposition import PCA
from scipy import stats
lx=pd.read_pickle('lx.pkl'); ann=pd.read_pickle('ann.pkl'); T=pd.read_pickle('panels.pkl')
nm=ann.gene_name.reindex(lx.index)
# drop contaminant-driven genes
contam=np.log2(T.loc[['B/plasma','Neutrophil','Blood (Hb)','T/NK','Monocyte','Oligo']]+1)
expr=lx[lx.mean(1)>3]
r=pd.DataFrame({k:expr.T.corrwith(contam.loc[k]) for k in contam.index})
igpat=nm.reindex(expr.index).fillna('').str.match(r'^(Ig[hkl][vjcdg]|Jchain|Hb[ab]-|Gm\d)')
drop=(r.abs().max(1)>0.7)|igpat
print("expressed genes",len(expr),"dropped as contaminant-linked/Ig/Hb/Gm",drop.sum())
clean=expr[~drop]
def pca(m,label):
    hv=m.loc[m.var(1).sort_values().index[-1000:]]; z=hv.sub(hv.mean(1),axis=0)
    p=PCA(4).fit(z.T.values); X=pd.DataFrame(p.transform(z.T.values),index=m.columns).round(1)
    print(f"\n[{label}] var%",(p.explained_variance_ratio_*100).round(1)); print(X.T.to_string())
    for k in range(2):
        ld=pd.Series(p.components_[k],index=hv.index).sort_values()
        print(f" PC{k+1}-:",[x for x in nm[ld.index[:15]] if isinstance(x,str)])
        print(f" PC{k+1}+:",[x for x in nm[ld.index[-15:]] if isinstance(x,str)])
pca(clean,"clean, all 14"); pca(clean.drop(columns='S11'),"clean, minus S11")
# S1-5 vs S6-14 (excluding S11)
A=[f'S{i}' for i in range(1,6)]; B=[f'S{i}' for i in range(6,15) if i!=11]
t,p=stats.ttest_ind(clean[A],clean[B],axis=1)
from scipy.stats import false_discovery_control as fdc
q=fdc(p); lfc=clean[A].mean(1)-clean[B].mean(1)
res=pd.DataFrame({'gene':nm[clean.index],'lfc_S1to5_vs_rest':lfc.round(2),'q':q}).sort_values('q')
print("\nS1-5 vs S6-14(no S11): genes q<0.05:",(res.q<0.05).sum(),"; q<0.05 & |lfc|>1:",((res.q<0.05)&(res.lfc_S1to5_vs_rest.abs()>1)).sum())
print(res.head(30).to_string())
# permutation null: random 5-vs-8 splits
rng=np.random.default_rng(0); cols=A+B; nulls=[]
for _ in range(200):
    s=rng.permutation(cols); _,pp=stats.ttest_ind(clean[list(s[:5])],clean[list(s[5:])],axis=1); nulls.append((fdc(pp)<0.05).sum())
print("random 5v8 splits: median sig genes",np.median(nulls),"95th pct",np.percentile(nulls,95),"max",max(nulls))
res.to_csv('S1to5_vs_S6to14.csv')
