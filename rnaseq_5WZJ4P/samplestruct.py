import pandas as pd, numpy as np
from sklearn.decomposition import PCA
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl')
lib=cnt.sum(); cpm=cnt.div(lib)*1e6
keep=(cpm>=1).sum(1)>=3; print("genes kept (CPM>=1 in >=3):",keep.sum())
# TMM-lite: median-of-ratios size factors
x=cnt[keep]; lg=np.log(x.replace(0,np.nan)); ref=lg.mean(1); ok=lg.notna().all(1)
sf=np.exp((lg[ok].sub(ref[ok],axis=0)).median()); print("size factors:",sf.round(2).to_dict())
norm=x/sf; lx=np.log2(norm+1)
lx.to_pickle('lx.pkl')
v=lx.var(1).sort_values(ascending=False); hv=lx.loc[v.index[:1000]]
z=hv.sub(hv.mean(1),axis=0)
p=PCA(6).fit(z.T.values); pcs=pd.DataFrame(p.transform(z.T.values),index=lx.columns).iloc[:,:4].round(1)
print("var expl %:",(p.explained_variance_ratio_*100).round(1))
pcs['libM']=(lib/1e6).round(1); print(pcs.to_string())
print("corr PC1 vs log lib:",np.corrcoef(pcs[0],np.log(lib))[0,1].round(2), " PC2:",np.corrcoef(pcs[1],np.log(lib))[0,1].round(2))
for k in range(2):
    ld=pd.Series(p.components_[k],index=hv.index).sort_values()
    print(f"\nPC{k+1} neg:",list(ann.gene_name[ld.index[:20]]))
    print(f"PC{k+1} pos:",list(ann.gene_name[ld.index[-20:]]))
c=np.corrcoef(lx.T.values); C=pd.DataFrame(c,index=lx.columns,columns=lx.columns)
print("\nmin pairwise spearman-ish pearson(log):",C.values[np.triu_indices(14,1)].min().round(3))
print("mean corr to others:",((C.sum()-1)/13).round(3).to_dict())
L=linkage(z.T.values,'average',metric='correlation')
print("dendro order:",[lx.columns[i] for i in dendrogram(L,no_plot=True)['leaves']])
for k in (2,3): print(k,"clusters:",dict(zip(lx.columns,fcluster(L,k,'maxclust'))))
