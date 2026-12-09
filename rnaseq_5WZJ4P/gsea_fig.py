import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
INK,INK2,GRID='#191919','#666666','#eeeeee'
plt.rcParams.update({'font.size':9,'axes.edgecolor':INK2,'axes.labelcolor':INK2,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'axes.titlecolor':INK,'axes.titleweight':'bold','axes.titlelocation':'left'})
G=pd.read_pickle('gsea_all.pkl'); C=pd.read_csv('GSEA_curated_noCd33.csv')
keys={'DE_Cd33_vs_Luc_noS11.csv':'Cd33 vs Luc\n(S11 excl.)','DE_Cd33_vs_Luc.csv':'Cd33 vs Luc\n(all)','DE_Cd33_vs_Vehicle.csv':'Cd33 vs\nVehicle'}
SETS=[('HALLMARK_TNFA_SIGNALING_VIA_NFKB','TNFα signaling via NF-κB (H)'),('HALLMARK_INTERFERON_GAMMA_RESPONSE','IFN-γ response (H)'),('HALLMARK_INTERFERON_ALPHA_RESPONSE','IFN-α response (H)'),
('HALLMARK_IL6_JAK_STAT3_SIGNALING','IL6/JAK/STAT3 (H)'),('HALLMARK_INFLAMMATORY_RESPONSE','Inflammatory response (H)'),('HALLMARK_COMPLEMENT','Complement (H)'),
('GOBP_COMPLEMENT_ACTIVATION','Complement activation (GO)'),('REACTOME_INTERLEUKIN_1_SIGNALING','IL-1 signaling (R)'),
('GOBP_RESPONSE_TO_AMYLOID_BETA','Response to amyloid-β (GO)'),('GOBP_AMYLOID_BETA_CLEARANCE','Amyloid-β clearance (GO)'),
('GOBP_PHAGOCYTOSIS','Phagocytosis (GO)'),('GOBP_POSITIVE_REGULATION_OF_PHAGOCYTOSIS','Positive reg. of phagocytosis (GO)'),('REACTOME_FCGAMMA_RECEPTOR_FCGR_DEPENDENT_PHAGOCYTOSIS','FcγR-dependent phagocytosis (R)'),
('WP_MICROGLIA_PATHOGEN_PHAGOCYTOSIS_PATHWAY','Microglia pathogen phagocytosis (WP)'),('REACTOME_DAP12_SIGNALING','DAP12 signaling (R)'),('REACTOME_DAP12_INTERACTIONS','DAP12 interactions (R)'),
('WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA','TYROBP causal network, microglia (WP)'),('CURATED_ITAM_ITIM_SIGNALING_NODES','ITAM/ITIM signaling nodes (curated)'),
('CURATED_DAM_STAGE2_TREM2_DEPENDENT','DAM stage 2, TREM2-dependent (curated)'),('CURATED_DAM_STAGE1_TREM2_INDEPENDENT','DAM stage 1 (curated)'),('CURATED_MICROGLIA_HOMEOSTATIC','Homeostatic microglia (curated)')]
N=pd.DataFrame(index=[s for s,_ in SETS],columns=list(keys),dtype=float); Q=N.copy()
for k in keys:
    g=G[k].set_index('Term'); c=C[C.contrast==k].set_index('Term')
    for s,_ in SETS:
        src=c if s.startswith('CURATED') else g
        N.loc[s,k]=src.loc[s,'NES']; Q.loc[s,k]=src.loc[s,'FDR q-val']
fig=plt.figure(figsize=(15,8.5),dpi=200); gs=fig.add_gridspec(3,3,width_ratios=[1.15,1,1],hspace=0.55,wspace=0.35)
a=fig.add_subplot(gs[:,0]); cm=LinearSegmentedColormap.from_list('d',['#1b64be','#efefef','#dc3c3d'])
im=a.imshow(N.values.astype(float),cmap=cm,vmin=-3,vmax=3,aspect='auto')
a.set_yticks(range(len(SETS)),[l for _,l in SETS]); a.set_xticks(range(3),list(keys.values())); a.xaxis.tick_top(); a.spines[:].set_visible(False)
for i in range(len(SETS)):
    for j in range(3):
        q=Q.iloc[i,j]; st='***' if q<0.001 else '**' if q<0.01 else '*' if q<0.05 else ''
        a.text(j,i,f"{N.iloc[i,j]:.1f}{st}",ha='center',va='center',fontsize=7.5,color=INK)
for y in [7.5,13.5,17.5]: a.axhline(y,color='white',lw=3)
a.set_title('A  GSEA normalized enrichment score (NES)\n* FDR<0.05  ** <0.01  *** <0.001',pad=34)
cb=fig.colorbar(im,ax=a,fraction=0.035,pad=0.02,orientation='horizontal',location='bottom'); cb.set_label('NES  (red = higher in Cd33 siRNA)',color=INK2); cb.outline.set_visible(False)
# B per-sample scores
SC=pd.read_pickle('setscores.pkl')
grp={**{f'S{i}':'Vehicle' for i in range(1,6)},**{f'S{i}':'Luc' for i in range(6,10)},**{f'S{i}':'Cd33' for i in range(10,15)}}
COL={'Vehicle':'#257de0','Luc':'#f47230','Cd33':'#00b894'}; order=['Vehicle','Luc','Cd33']
panels=[('HALLMARK_TNFA_SIGNALING_VIA_NFKB','TNFα via NF-κB'),('CURATED_MICROGLIA_HOMEOSTATIC','Homeostatic microglia'),('CURATED_DAM_STAGE2_TREM2_DEPENDENT','DAM stage 2'),
        ('HALLMARK_INTERFERON_ALPHA_RESPONSE','IFN-α response'),('WP_TYROBP_CAUSAL_NETWORK_IN_MICROGLIA','TYROBP network'),('CURATED_ITAM_ITIM_SIGNALING_NODES','ITAM/ITIM nodes')]
for n,(s,lab) in enumerate(panels):
    a=fig.add_subplot(gs[n//2,1+n%2])
    for j,g in enumerate(order):
        ss=[x for x in SC.columns if grp[x]==g]; v=SC.loc[s,ss].values; xs=j+np.linspace(-0.16,0.16,len(ss))
        a.scatter(xs,v,s=40,color=COL[g],edgecolor='white',linewidth=1.5,zorder=3); a.hlines(np.median(v),j-0.3,j+0.3,color=INK,lw=1.5)
        if 'S11' in ss: i=ss.index('S11'); a.annotate('S11',(xs[i],v[i]),xytext=(6,-3),textcoords='offset points',fontsize=7,color=INK)
    a.set_xticks(range(3),order); a.set_title(lab,fontsize=9); a.grid(axis='y',color=GRID); a.set_axisbelow(True); a.set_ylabel('mean z-score',fontsize=8)
fig.text(0.43,0.975,'B  Per-sample program scores (mean z-score of set genes; bar = median)',fontsize=9,fontweight='bold',color=INK)
fig.savefig('/home/user/celloduet/rnaseq_5WZJ4P/gsea_cd33_pathways.png',bbox_inches='tight')
