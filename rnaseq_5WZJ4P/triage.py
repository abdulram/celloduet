import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
cl=pd.read_csv('DE_Cd33_vs_Luc_noS11.csv',index_col=0); lv=pd.read_csv('DE_Luc_vs_Vehicle.csv',index_col=0)
cv=pd.read_csv('DE_Cd33_vs_Vehicle.csv',index_col=0)
cnt=pd.read_pickle('cnt.pkl'); cpm=cnt.div(cnt.sum())*1e6
V=[f'S{i}' for i in range(1,6)]; L=['S6','S7','S8','S9']; C=['S10','S12','S13','S14']
g=cl[cl.padj<0.05].index.tolist()
ann=pd.read_pickle('ann.pkl'); n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
extra=['Il1b','Tnf','Cxcl10','Nfkbia','P2ry12','Cx3cr1','Sall1','Spp1','Cxcl13','Lyve1']
ids=list(dict.fromkeys(g+[n2i[x] for x in extra]))
t=pd.DataFrame({'gene':ann.gene_name[ids],'Veh':cpm.loc[ids,V].mean(1),'Luc':cpm.loc[ids,L].mean(1),'Cd33':cpm.loc[ids,C].mean(1)})
t['C/L']=np.log2((t.Cd33+.5)/(t.Luc+.5)); t['L/V']=np.log2((t.Luc+.5)/(t.Veh+.5)); t['C/V']=np.log2((t.Cd33+.5)/(t.Veh+.5))
t['padj C/L']=cl.padj.reindex(ids); t['p L/V']=lv.pvalue.reindex(ids); t['p C/V']=cv.pvalue.reindex(ids)
def cls(r):
    if abs(r['C/V'])<0.3 and abs(r['L/V'])>=0.3: return 'Luc deviates (Cd33≈Veh)'
    if np.sign(r['C/V'])==np.sign(r['C/L']) and abs(r['C/V'])>=0.3 and abs(r['L/V'])<0.3: return 'Cd33-specific (Luc≈Veh)'
    if np.sign(r['C/V'])==np.sign(r['C/L']) and abs(r['C/V'])>=0.3: return 'Cd33 beyond both, Luc shifted opposite' if np.sign(r['L/V'])!=np.sign(r['C/L']) else 'Cd33 beyond both, Luc partially same'
    return 'other'
t['class']=t.apply(cls,axis=1)
pd.set_option('display.width',250)
print(t.round(2).sort_values('class').to_string())
print(t.loc[g,'class'].value_counts())
t.round(3).to_csv('Cd33_vs_Luc_hits_vs_Vehicle.csv')
