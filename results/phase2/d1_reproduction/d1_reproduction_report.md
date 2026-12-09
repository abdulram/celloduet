# D1 reproduction: ours (CytoSignal 0.2.1) vs authors' deposited object (0.2.1)
## R1 inputs and parameters
locations: ours 92644, authors 92644, identical set: TRUE
genes: ours 14941, authors 14941, identical set: FALSE
r.diffuse.scale ours 12.5 / authors 12.5; sigma.scale ours 3.363 / authors 3.363
## slot diffusion-Raw_smooth: interactions ours 597, authors 598, shared 597
high-quality interaction sets: authors 371, ours 371, Jaccard 1
## slot contact-Raw_smooth: interactions ours 78, authors 77, shared 77
high-quality interaction sets: authors 61, ours 61, Jaccard 1
## slot Raw-Raw_smooth: interactions ours 75, authors 74, shared 74
high-quality interaction sets: authors 60, ours 60, Jaccard 1
## R2/R3 Spp1-Cd44
Spp1-Cd44 not found by name; see inter.index
## R4 all interactions
diffusion-Raw_smooth: median score rho 1 (min 1); n-significant Spearman 0.9993; median significant-set Jaccard 0.992
contact-Raw_smooth: median score rho 1 (min 1); n-significant Spearman 0.9992; median significant-set Jaccard 0.9894
Raw-Raw_smooth: median score rho 1 (min 1); n-significant Spearman 0.9927; median significant-set Jaccard 0.9732

## Verdict against the pre-stated criteria (scripts/phase2/compare_d1_reproduction.R header)
- R1 PASS: identical post-QC location set (92,644); same parameters (r.diffuse.scale 12.5, sigma.scale 3.363). Gene sets have the same size (14,941); 4 names differ only because we de-duplicated repeated symbols with make.unique (Pakap.1, Fam220a.1, Aldoa.1, Pcdha11.1) whereas the authors kept one copy. No LR gene is affected.
- R2 PASS: Spp1-Cd44 (CPI-SS02AB0C3E0, diffusion-Raw_smooth) LRscore Spearman rho = 1, max |difference| = 4.2e-17.
- R3 PASS: Spp1-Cd44 significant bins: authors 7,409, ours 7,434, Jaccard 0.997. High-quality in both.
- R4 PASS: high-quality interaction sets identical in all three slots (371 / 61 / 60; Jaccard 1). Number of significant bins per interaction: Spearman 0.999 / 0.999 / 0.993. Median significant-set Jaccard 0.992 / 0.989 / 0.973.
- Differences: each slot has one interaction scored in only one run (NEU2-AVPR2 only in the authors' run; CTLA4-CD86 and SELE-SELPLG only in ours). All are low-expression pairs. The likely, but unverified, cause is the permutation-dependent removal of interactions whose null is empty (40 removed in diffusion-Raw).
- Not reproduced: the PLA concordance/AUC analysis (Fig. 4d-f). That needs image registration of the Zenodo 18625864 PLA images and Supplementary Note 3's classifier. We reproduced the computational output that the PLA comparison is built on, not the PLA benchmark itself.
- Environment: CytoSignal 0.2.1 (git 5704f985b74a84e3a601d3ac75e8a66054d4dc22), R 4.3.3 with a base-R-4.4 `%||%` shim, SPARK 1.1.1 (git a8b4bf2), seed 42, 4 cores. sessionInfo in /home/user/runs/d1_v021/sessionInfo.txt (copied here).
