import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
cnt=pd.read_pickle('cnt.pkl'); ann=pd.read_pickle('ann.pkl'); cpm=cnt.div(cnt.sum())*1e6
name2id=ann.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
panels={
'Microglia_homeo':['P2ry12','Tmem119','Cx3cr1','Sall1','Fcrls','Siglech','Gpr34','Olfml3','Hexb','Csf1r'],
'BAM (Lyve1/Mrc1)':['Lyve1','Mrc1','Pf4','Cd163','Ms4a7'],
'Monocyte':['Ccr2','Ly6c2','Plac8','Chil3'],
'Neutrophil':['S100a8','S100a9','Lcn2','Retnlg','Ngp','Camp'],
'B/plasma':['Cd79a','Cd19','Ms4a1','Jchain','Igkc','Mzb1'],
'T/NK':['Cd3e','Cd3g','Trac','Nkg7','Cd8a','Cd4'],
'Blood (Hb)':['Hbb-bs','Hba-a1','Hba-a2'],
'Neuron':['Snap25','Syt1','Rbfox3','Stmn2'],
'Astrocyte':['Gfap','Aqp4','Aldh1l1','Slc1a3'],
'Oligo':['Mbp','Plp1','Mog','Mobp'],
'Endothelial':['Cldn5','Flt1','Pecam1','Ly6a'],
'DAM/MGnD':['Apoe','Cst7','Lpl','Itgax','Spp1','Clec7a','Axl','Lgals3','Gpnmb','Igf1'],
'Interferon':['Ifit1','Ifit3','Isg15','Irf7','Rsad2','Oasl2','Ifi204','Usp18'],
'Proliferation':['Mki67','Top2a','Ccnb2','Cdk1','Birc5'],
'Dissociation/IEG':['Fos','Fosb','Jun','Egr1','Dusp1','Hspa1a','Hspa1b','Atf3'],
'Inflammatory':['Il1b','Tnf','Ccl2','Ccl3','Ccl4','Cxcl10','Nfkbia'],
'MHC-II':['H2-Aa','H2-Ab1','H2-Eb1','Cd74'],
}
rows={}
for p,gs in panels.items():
    ids=[name2id[g] for g in gs if g in name2id]
    rows[p]=cpm.loc[ids].sum()
T=pd.DataFrame(rows).T.round(0).astype(int); print("Summed CPM per panel:\n",T.to_string())
# Contamination relative to median-sample, log2
print("\nlog2 fold vs median sample:\n",np.log2((T+1).div(T.median(1)+1,axis=0)).round(1).to_string())
for g in ['P2ry12','Tmem119','Apoe','Cst7','Spp1','Itgax','Lyve1','Mrc1','Ms4a7','Ifit3','Fos','Mki67','Igkc','S100a8','Hbb-bs','Gfap','Plp1','Snap25','Cldn5','Trem2','Tyrobp']:
    pass
sel=['P2ry12','Tmem119','Apoe','Cst7','Spp1','Itgax','Clec7a','Lyve1','Mrc1','Ifit3','Fos','Hspa1a','Mki67','Igkc','S100a8','Hbb-bs','Plp1','Snap25','Gfap']
print("\nSelected gene CPM:\n",cpm.loc[[name2id[g] for g in sel]].set_axis(sel).round(0).astype(int).to_string())
T.to_pickle('panels.pkl')
