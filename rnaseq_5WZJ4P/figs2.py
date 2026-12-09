import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from sklearn.decomposition import PCA
from adjustText import adjust_text
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); lx=pd.read_pickle('lx.pkl'); T=pd.read_pickle('panels.pkl')
nm=ann.gene_name.reindex(lx.index); S=list(cnt.columns); cpm=cnt.div(cnt.sum())*1e6
grp={**{f'S{i}':'Vehicle' for i in range(1,6)},**{f'S{i}':'Luc' for i in range(6,10)},**{f'S{i}':'Cd33' for i in range(10,15)}}
COL={'Vehicle':'#257de0','Luc':'#f47230','Cd33':'#00b894'}; c=[COL[grp[s]] for s in S]
INK,INK2,GRID='#191919','#666666','#eeeeee'
plt.rcParams.update({'font.size':9,'axes.edgecolor':INK2,'axes.labelcolor':INK2,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':INK,'axes.titleweight':'bold','axes.titlelocation':'left'})
leg=[Line2D([],[],marker='o',ls='',markerfacecolor=COL[k],markeredgecolor='white',markersize=8,label=k) for k in COL]
def lab(a,x,y):
    tx=[a.text(x[i],y[i],s,color=INK,fontsize=7.5) for i,s in enumerate(S)]
    adjust_text(tx,x=list(x),y=list(y),ax=a,expand=(1.3,1.5),arrowprops=dict(arrowstyle='-',color=INK2,lw=0.5))
def sc(a,x,y): a.scatter(x,y,s=64,c=c,edgecolor='white',linewidth=2,zorder=3); lab(a,list(x),list(y)); a.grid(color=GRID); a.set_axisbelow(True)
fig,ax=plt.subplots(2,3,figsize=(16,9.5),dpi=200)
# A
a=ax[0,0]; lib=cnt.sum()/1e6; a.bar(range(14),lib,color=c,width=0.75); a.set_xticks(range(14),S); a.set_ylabel('Assigned reads (millions)'); a.set_title('A  Library size (after UMI dedup)'); a.grid(axis='y',color=GRID); a.set_axisbelow(True); a.legend(handles=leg,frameon=False,loc='upper left')
# B PCA
keep=~nm.fillna('').str.match(r'^(Ig[hkl][vjcdg]|Jchain|Hb[ab]-|Gm\d)'); m=lx[keep&(lx.mean(1)>3)]
hv=m.loc[m.var(1).sort_values().index[-1000:]]; zz=hv.sub(hv.mean(1),axis=0); p=PCA(2).fit(zz.T.values); X=p.transform(zz.T.values)
a=ax[0,1]; sc(a,X[:,0],X[:,1]); a.set_xlabel(f'PC1 ({p.explained_variance_ratio_[0]*100:.0f}%)'); a.set_ylabel(f'PC2 ({p.explained_variance_ratio_[1]*100:.0f}%)'); a.set_title('B  PCA, top 1,000 variable genes (Ig/Hb removed)'); a.legend(handles=leg,frameon=False,loc='best')
# C Cd33
n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
a=ax[0,2]; order=['Vehicle','Luc','Cd33']
for j,g in enumerate(order):
    ss=[s for s in S if grp[s]==g]; v=cpm.loc[n2i['Cd33'],ss].values; xs=j+np.linspace(-0.15,0.15,len(ss))
    a.scatter(xs,v,s=64,color=COL[g],edgecolor='white',linewidth=2,zorder=3); a.hlines(v.mean(),j-0.3,j+0.3,color=INK,lw=2)
    for xx,vv,s in zip(xs,v,ss): a.annotate(s,(xx,vv),xytext=(6,-3),textcoords='offset points',fontsize=7.5,color=INK)
a.set_xticks(range(3),order); a.set_xlim(-0.6,2.6); a.set_ylim(0,None); a.set_ylabel('Cd33 CPM'); a.set_title('C  Cd33 expression (bar = group mean)\nCd33 vs Luc: log2FC −0.84, padj < 1e-4'); a.grid(axis='y',color=GRID); a.set_axisbelow(True)
# D state
a=ax[1,0]; hm=np.log2(T.loc['Microglia_homeo']); dm=np.log2(T.loc['DAM/MGnD']); sc(a,hm.values,dm.values)
a.set_xlabel('Homeostatic score, log2 summed CPM\n(P2ry12, Tmem119, Cx3cr1, Sall1, ...)'); a.set_ylabel('DAM score, log2 summed CPM\n(Apoe, Cst7, Spp1, Itgax, Clec7a, ...)'); a.set_title('D  Microglial state: S11 (Cd33 rep 2) is DAM-like')
# E contamination
a=ax[1,1]; rows=['B/plasma','Neutrophil','Monocyte','BAM (Lyve1/Mrc1)','Blood (Hb)','T/NK','Oligo','Astrocyte','Endothelial','Neuron']
H=np.log2((T.loc[rows]+1).div(T.loc[rows].median(1)+1,axis=0)).clip(-4,4)
im=a.imshow(H.values,cmap=LinearSegmentedColormap.from_list('d',['#1b64be','#efefef','#dc3c3d']),vmin=-4,vmax=4,aspect='auto')
a.set_xticks(range(14),S); a.set_yticks(range(len(rows)),rows)
for t,s in zip(a.get_xticklabels(),S): t.set_color(COL[grp[s]]); t.set_fontweight('bold')
for i in range(len(rows)):
    for j in range(14): a.text(j,i,int(T.loc[rows[i]].iloc[j]),ha='center',va='center',fontsize=5.5,color=INK)
a.set_title('E  Non-microglial marker panels (summed CPM)'); a.spines[:].set_visible(False)
cb=fig.colorbar(im,ax=a,fraction=0.04,pad=0.02); cb.set_label('log2 vs median sample',color=INK2); cb.outline.set_visible(False)
# F volcano Cd33 vs Luc (no S11)
r=pd.read_csv('DE_Cd33_vs_Luc_noS11.csv',index_col=0).dropna(subset=['padj'])
a=ax[1,2]; y=-np.log10(r.padj.clip(lower=1e-30)); sig=r.padj<0.05
a.scatter(r.log2FoldChange[~sig],y[~sig],s=6,color='#c8c8c8',lw=0)
a.scatter(r.log2FoldChange[sig],y[sig],s=22,color=COL['Cd33'],edgecolor='white',lw=1,zorder=3)
ids=r[sig].sort_values('padj').head(14).index
tx=[a.text(r.log2FoldChange[gi],y[gi],r.gene[gi],fontsize=7.5,color=INK) for gi in ids]
adjust_text(tx,x=list(r.log2FoldChange[ids]),y=list(y[ids]),ax=a,expand=(1.4,1.8),arrowprops=dict(arrowstyle='-',color=INK2,lw=0.5))
a.axhline(-np.log10(0.05),color=INK2,lw=0.8,ls='--'); a.set_xlabel('log2 fold change (Cd33 / Luc)'); a.set_ylabel('−log10 adjusted p'); a.set_title(f'F  Cd33 vs Luc, S11 excluded (DESeq2)\n{int(sig.sum())} genes at padj < 0.05'); a.set_xlim(-5,5); a.grid(color=GRID); a.set_axisbelow(True)
fig.tight_layout(); fig.savefig('/home/user/celloduet/rnaseq_overview.png')
