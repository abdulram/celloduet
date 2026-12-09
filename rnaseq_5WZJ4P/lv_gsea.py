import pandas as pd, numpy as np, gseapy as gp, glob, warnings; warnings.filterwarnings('ignore')
G='/tmp/claude-0/s/475895541438/scratchpad/gmt/'
def readgmt(f): return {l.split('\t')[0]:l.rstrip('\n').split('\t')[2:] for l in open(f)}
lib={t:readgmt(glob.glob(G+f+'*.gmt')[0]) for f,t in [('mh.all','Hallmark'),('m2.cp.reactome','Reactome'),('m2.cp.wikipathways','WikiPathways'),('m5.go.bp','GO_BP')]}
cur=pd.read_pickle('curated_sets.pkl')
cur['CURATED_BAM_LYVE1HI']=['Lyve1','Cd163','F13a1','Folr2','Cbr2','Mrc1','Pf4','Siglec1','Clec10a','Dab2','Cd38','Ms4a7']
cur['CURATED_NEUTROPHIL']=['S100a8','S100a9','Lcn2','Retnlg','Ngp','Camp','Cxcr2','Lrg1','Il1r2','Mmp8','Mmp9','Chil3','Ltf','Ifitm6','Hp','Sell','Csf3r']
cur['CURATED_ASTROCYTE']=['Gfap','Aqp4','Aldh1l1','Slc1a3','Slc1a2','Gja1','Gjb6','Atp1a2','Slc4a4','Aldoc','Gpr37l1','Slc6a11','Hepacam','Bcan','Sparcl1','Clu']
cur['CURATED_ISG_TYPE_I_IFN']=['Ifit1','Ifit2','Ifit3','Isg15','Irf7','Rsad2','Oasl1','Oasl2','Usp18','Ifi44','Mx1','Bst2','Stat1','Ifi27l2a','Xaf1','Zbp1']
lib['Curated']=cur
out=[]
for f,tag in [('DE_Luc_vs_Vehicle.csv','raw'),('DE_Luc_vs_Vehicle_adjusted.csv','adjusted')]:
    r=pd.read_csv(f,index_col=0).dropna(subset=['stat','gene']); rnk=r.groupby('gene').stat.mean().sort_values(ascending=False)
    for c,gs in lib.items():
        res=gp.prerank(rnk=rnk,gene_sets=gs,permutation_num=1000,min_size=5 if c=='Curated' else 10,max_size=500,seed=42,threads=8,outdir=None,verbose=False).res2d
        res['collection']=c; res['model']=tag; out.append(res)
R=pd.concat(out)[['model','collection','Term','NES','NOM p-val','FDR q-val','Lead_genes']]
R[['NES','NOM p-val','FDR q-val']]=R[['NES','NOM p-val','FDR q-val']].astype(float); R.to_csv('GSEA_Luc_vs_Vehicle.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_colwidth',70)
for tag in ['raw','adjusted']:
    print(f"\n######## Luc vs Vehicle — {tag}")
    for c in ['Hallmark','Reactome','WikiPathways','GO_BP','Curated']:
        s=R[(R.model==tag)&(R.collection==c)].sort_values('NES',ascending=False); q=s[s['FDR q-val']<0.05]
        print(f"-- {c}: FDR<0.05 up {(q.NES>0).sum()} down {(q.NES<0).sum()}")
        show=s if c=='Curated' else pd.concat([q[q.NES>0].head(8),q[q.NES<0].tail(10)])
        print(show[['Term','NES','FDR q-val','Lead_genes']].assign(Lead_genes=lambda d:d.Lead_genes.str.split(';').str[:8].str.join(',')).round(3).to_string(index=False))
