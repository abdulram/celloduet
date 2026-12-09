import pandas as pd, numpy as np, sys
F=sys.argv[1]
df=pd.read_csv(F,sep='\t')
cnt=df.filter(like='_count'); cnt.columns=[c.replace('5WZJ4P_','S').replace('_count','') for c in cnt.columns]
order=sorted(cnt.columns,key=lambda s:int(s[1:])); cnt=cnt[order]
cnt.index=df.gene_id
ann=df.set_index('gene_id')[['gene_name','gene_biotype']]
print("genes",len(df),"dup ids",df.gene_id.duplicated().sum())
print("non-integer counts:", (cnt%1!=0).sum().sum())
lib=cnt.sum(); print("\nLibrary size (M):\n",(lib/1e6).round(2).to_string())
print("\nGenes detected (count>=1):\n",(cnt>0).sum().to_string())
# CPM check
cpm=df.filter(like='_cpm'); print("\nCPM colsums:",cpm.sum().round(0).unique()[:5])
bt=cnt.groupby(ann.gene_biotype).sum(); frac=(bt/lib*100)
print("\nBiotype % (top):\n",frac.loc[frac.mean(1).sort_values(ascending=False).index[:8]].round(1).to_string())
mt=ann.gene_name.str.startswith('mt-',na=False); print("\nmito %:\n",(cnt[mt].sum()/lib*100).round(2).to_string())
top=cnt.div(lib)*100; t=top.mean(1).sort_values(ascending=False).head(15)
print("\nTop genes by mean % of reads:\n",pd.DataFrame({'name':ann.gene_name[t.index],'pct':t.round(2)}).to_string())
cp=cnt.div(lib)*1e6
sexg=['Xist','Ddx3y','Kdm5d','Uty','Eif2s3y']
idx=ann.index[ann.gene_name.isin(sexg)]
s=cp.loc[idx].round(1); s.index=ann.gene_name[idx]; print("\nSex genes CPM:\n",s.to_string())
cnt.to_pickle('cnt.pkl'); ann.to_pickle('ann.pkl')
