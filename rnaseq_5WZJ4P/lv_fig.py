import pandas as pd, numpy as np, glob, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from adjustText import adjust_text
INK,INK2,GRID='#191919','#666666','#eeeeee'
plt.rcParams.update({'font.size':9,'axes.edgecolor':INK2,'axes.labelcolor':INK2,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':INK,'axes.titleweight':'bold','axes.titlelocation':'left'})
COL={'Vehicle':'#257de0','Luc':'#f47230','Cd33':'#00b894'}; order=['Vehicle','Luc','Cd33']
S=[f'S{i}' for i in range(1,15)]; grp={**{f'S{i}':'Vehicle' for i in range(1,6)},**{f'S{i}':'Luc' for i in range(6,10)},**{f'S{i}':'Cd33' for i in range(10,15)}}
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6; lx=pd.read_pickle('lx.pkl')
n2i=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
G='/tmp/claude-0/s/475895541438/scratchpad/gmt/'
def readgmt(f): return {l.split('\t')[0]:l.rstrip('\n').split('\t')[2:] for l in open(f)}
H=readgmt(glob.glob(G+'mh.all*')[0])
nm=ann.gene_name.reindex(lx.index); Lg=lx.groupby(nm).mean(); Z=Lg.sub(Lg.mean(1),axis=0).div(Lg.std(1)+1e-9,axis=0)
cur=pd.read_pickle('curated_sets.pkl')
sets={'Homeostatic microglia':cur['CURATED_MICROGLIA_HOMEOSTATIC'],
 'MYC targets / biosynthesis':H['HALLMARK_MYC_TARGETS_V1'],'mTORC1 signaling':H['HALLMARK_MTORC1_SIGNALING'],'E2F / proliferation':H['HALLMARK_E2F_TARGETS'],
 'Type I IFN / ISGs':['Ifit1','Ifit2','Ifit3','Isg15','Irf7','Rsad2','Oasl1','Oasl2','Usp18','Ifi44','Mx1','Bst2','Stat1','Ifi27l2a','Xaf1','Zbp1'],
 'TNFα via NF-κB':H['HALLMARK_TNFA_SIGNALING_VIA_NFKB'],
 'BAM, Lyve1-hi':['Lyve1','Cd163','F13a1','Folr2','Cbr2','Mrc1','Pf4','Siglec1','Clec10a','Dab2','Cd38'],
 'Neutrophil (contam.)':['S100a8','S100a9','Lcn2','Retnlg','Ngp','Camp','Cxcr2','Lrg1','Il1r2','Mmp8','Mmp9','Chil3','Ltf','Ifitm6','Hp','Sell','Csf3r'],
 'Astrocyte (contam.)':['Gfap','Aqp4','Aldh1l1','Slc1a3','Slc1a2','Gja1','Gjb6','Atp1a2','Slc4a4','Aldoc','Gpr37l1','Slc6a11','Hepacam','Bcan','Sparcl1','Clu']}
SC=pd.DataFrame({k:Z.loc[Z.index.intersection(v)].mean() for k,v in sets.items()}).T[S]
GS=pd.read_csv('GSEA_Luc_vs_Vehicle.csv')
setterm={'Homeostatic microglia':'CURATED_MICROGLIA_HOMEOSTATIC','MYC targets / biosynthesis':'HALLMARK_MYC_TARGETS_V1','mTORC1 signaling':'HALLMARK_MTORC1_SIGNALING','E2F / proliferation':'HALLMARK_E2F_TARGETS','Type I IFN / ISGs':'CURATED_ISG_TYPE_I_IFN','TNFα via NF-κB':'HALLMARK_TNFA_SIGNALING_VIA_NFKB','BAM, Lyve1-hi':'CURATED_BAM_LYVE1HI','Neutrophil (contam.)':'CURATED_NEUTROPHIL','Astrocyte (contam.)':'CURATED_ASTROCYTE'}
fig=plt.figure(figsize=(17,11),dpi=200); gs=fig.add_gridspec(3,5,hspace=0.6,wspace=0.45)
for n,(k,v) in enumerate(sets.items()):
    a=fig.add_subplot(gs[n//3, n%3])
    for j,g in enumerate(order):
        ss=[x for x in S if grp[x]==g]; y=SC.loc[k,ss].values; xs=j+np.linspace(-0.16,0.16,len(ss))
        a.scatter(xs,y,s=40,color=COL[g],edgecolor='white',linewidth=1.5,zorder=3); a.hlines(np.median(y),j-0.3,j+0.3,color=INK,lw=1.5)
    a.set_xticks(range(3),order); a.grid(axis='y',color=GRID); a.set_axisbelow(True)
    t=setterm[k]; rr=GS[(GS.Term==t)&(GS.model=='raw')].iloc[0]; ra=GS[(GS.Term==t)&(GS.model=='adjusted')].iloc[0]
    st=lambda q:'***' if q<0.001 else '**' if q<0.01 else '*' if q<0.05 else ' ns'
    a.set_title(f"{k}\nLuc vs Veh NES {rr.NES:+.1f}{st(rr['FDR q-val'])} (adj {ra.NES:+.1f}{st(ra['FDR q-val'])})",fontsize=8.5)
    if n%3==0: a.set_ylabel('mean z-score',fontsize=8)
fig.text(0.075,0.935,'A  Per-sample program scores (bar = median). NES from GSEA Luc vs Vehicle; "adj" = contamination-adjusted model',fontsize=10,fontweight='bold',color=INK)
# B BAM genes per sample
a=fig.add_subplot(gs[0,3:]); genes=['Lyve1','Cd163','Cbr2','Folr2','F13a1','Mrc1','Pf4','Ms4a7']
M=np.log2(cpm.loc[[n2i[g] for g in genes],S]+1); M.index=genes; Mv=M[[s for s in S if grp[s]=='Vehicle']].mean(1)
for j,g in enumerate(genes):
    for k,grpn in enumerate(order):
        ss=[x for x in S if grp[x]==grpn]; y=(M.loc[g,ss]-Mv[g]).values; xs=j+(k-1)*0.25+np.linspace(-0.06,0.06,len(ss))
        a.scatter(xs,y,s=16,color=COL[grpn],edgecolor='white',linewidth=0.8,zorder=3)
a.axhline(0,color=INK2,lw=0.8); a.set_xticks(range(len(genes)),genes,rotation=0); a.set_ylabel('log2 vs Vehicle mean'); a.grid(axis='y',color=GRID); a.set_axisbelow(True)
a.set_title('B  BAM genes: Lyve1/Cd163/Cbr2 drop 3–5×, Mrc1/Pf4 barely change,\nMs4a7 rises → a BAM state shift, not loss of BAMs',fontsize=9)
a.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=COL[k],label=k) for k in order],frameon=False,fontsize=8,loc='lower left')
# C Cxcl13
a=fig.add_subplot(gs[1,3]); v=cpm.loc[n2i['Cxcl13'],S]
for j,g in enumerate(order):
    ss=[x for x in S if grp[x]==g]; xs=j+np.linspace(-0.16,0.16,len(ss)); a.scatter(xs,v[ss],s=40,color=COL[g],edgecolor='white',lw=1.5,zorder=3)
a.set_xticks(range(3),order); a.set_ylabel('Cxcl13 CPM'); a.grid(axis='y',color=GRID); a.set_axisbelow(True); a.set_title('C  Cxcl13: ~0 in Vehicle,\n3–53 CPM in all siRNA samples',fontsize=9)
# D Isg/siRNA sensing
a=fig.add_subplot(gs[1,4]); genes=['Isg15','Irf7','Rsad2','Ifit3','Tlr7','Tlr3']
M=np.log2(cpm.loc[[n2i[g] for g in genes],S]+1); M.index=genes; Mv=M[[s for s in S if grp[s]=='Vehicle']].mean(1)
for j,g in enumerate(genes):
    for k,grpn in enumerate(order):
        ss=[x for x in S if grp[x]==grpn]; y=(M.loc[g,ss]-Mv[g]).values; xs=j+(k-1)*0.25+np.linspace(-0.06,0.06,len(ss))
        a.scatter(xs,y,s=14,color=COL[grpn],edgecolor='white',lw=0.8,zorder=3)
a.axhline(0,color=INK2,lw=0.8); a.set_xticks(range(len(genes)),genes,rotation=45); a.set_ylabel('log2 vs Vehicle mean'); a.grid(axis='y',color=GRID); a.set_axisbelow(True)
a.set_title('D  No RNA-sensing / ISG induction\nby Luc siRNA',fontsize=9)
# E triage scatter
t=pd.read_csv('Cd33_vs_Luc_hits_vs_Vehicle.csv',index_col=0); t=t[~t.gene.isin(['Lyve1','Cxcl13'])]
a=fig.add_subplot(gs[2,3:]); cc={'Cd33-specific (Luc≈Veh)':'#00b894','Cd33 beyond both, Luc shifted opposite':'#6a4ce2','Luc deviates (Cd33≈Veh)':'#f47230','other':'#9c9c9c'}
for c,col in cc.items():
    s=t[t['class']==c]; a.scatter(s['L/V'],s['C/V'],s=40,color=col,edgecolor='white',lw=1.2,zorder=3,label=c)
lim=max(t[['L/V','C/V']].abs().max())*1.1; a.plot([-lim,lim],[-lim,lim],color=INK2,lw=0.6,ls=':'); a.axhline(0,color=INK2,lw=0.6); a.axvline(0,color=INK2,lw=0.6)
tx=[a.text(r['L/V'],r['C/V'],r.gene,fontsize=7,color=INK) for _,r in t.iterrows()]
a.set_xlim(-lim,lim); a.set_ylim(-lim,lim); adjust_text(tx,x=t['L/V'].tolist(),y=t['C/V'].tolist(),ax=a,expand=(1.6,1.9),arrowprops=dict(arrowstyle='-',color=INK2,lw=0.4))
a.set_xlabel('log2 Luc / Vehicle'); a.set_ylabel('log2 Cd33 / Vehicle'); a.grid(color=GRID); a.set_axisbelow(True); a.legend(frameon=False,fontsize=7,loc='upper left',bbox_to_anchor=(1.01,1))
a.set_title('E  Cd33-vs-Luc hits (S11 excl.) placed against Vehicle:\nvertical spread = Cd33 effect; horizontal = Luc moved away from Vehicle',fontsize=9)
fig.savefig('/home/user/celloduet/rnaseq_5WZJ4P/luc_vs_vehicle.png',bbox_inches='tight')
