# Signature provenance

Retrieved 2026-12-10 (first pass), with a retry the same day after pmc.ncbi.nlm.nih.gov, ars.els-cdn.com, www.cell.com and www.science.org were allowed. All gene lists in `signatures_long.tsv` were extracted programmatically
(python -I, pandas/openpyxl/xlrd) from the raw files in the subfolders, which are stored unmodified.
No gene was typed from memory or taken from secondary sources.

Access notes (apply to all entries):
- PMC article pages and `bin/` supplement URLs (`https://www.ncbi.nlm.nih.gov/pmc/articles/PMC.../`) 301-redirect to
  `pmc.ncbi.nlm.nih.gov`, which is blocked by the sandbox proxy (HTTP 403).
- The PMC OA service `https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC...` returned HTTP 404 (retired);
  `ftp.ncbi.nlm.nih.gov/pub/pmc/` legacy packages have been removed (readme: moved to PMC Cloud Service).
- Files were therefore fetched from the NLM PMC Cloud Service bucket `https://pmc-oa-opendata.s3.amazonaws.com/<PMCID>.<ver>/<file>`
  (the official PMC distribution) or from `https://static-content.springer.com/esm/art%3A<DOI>/MediaObjects/<file>`.
  For "author manuscript / TDM-only" articles the bucket holds only XML/TXT, not the supplements.
- Retry pass: ars.els-cdn.com served Elsevier supplements. pmc.ncbi.nlm.nih.gov `bin/` URLs returned a Google reCAPTCHA page instead of files. www.cell.com and www.science.org returned 403 with a Cloudflare challenge (a block by the site, not the proxy). No attempt was made to get around any challenge.
- First-pass blocked hosts (single attempt each, proxy 403): pmc.ncbi.nlm.nih.gov, www.cell.com, ars.els-cdn.com (Elsevier supplements),
  europepmc.org, www.ebi.ac.uk, www.biorxiv.org, compbio.mit.edu.

---

## 1. DAM — Keren-Shaul et al. 2017 Cell — PARTIAL (overall DAM obtained; stage 1/stage 2 UNAVAILABLE)
- DOI 10.1016/j.cell.2017.05.018; PMID 28602351; PII S0092-8674(17)30578-0; no PMCID.
- Retry 2026-12-10: `https://www.cell.com/cell/fulltext/S0092-8674(17)30578-0` returned 403 with a Cloudflare "Just a moment..." challenge page.
  This is a block by the site, not the proxy, so the main text, figures and table legends could not be read.
  The Elsevier CDN worked: I found mmc1–mmc7 (.xlsx) by probing `https://ars.els-cdn.com/content/image/1-s2.0-S0092867417305780-mmc<N>.<ext>` and downloaded all of them unmodified
  into `dam_kerenshaul2017/`. md5: mmc1 b51901b1b38ae7f974009a736b464bf7, mmc2 3467b44f5caae9a0721f58af694d4b67, mmc3 f6e1e591711e2adf07798135d75ced07,
  mmc4 1be5c22e134b688c8bf0b13b1df8e12d, mmc5 976b1fa388f10efc53bccc76b0f259f6, mmc6 fa979936fc1c1250b4a2460f8c51317f, mmc7 66636d3a8972de06537907d951530324.
  Sheets: mmc1 cluster average UMI counts; mmc2 'Diff.expression_mic3tomic1' (500 genes); mmc3 'Diff.exp_mic_toDAM' (full DE, 6,493 genes);
  mmc4 trajectory genes; mmc5/6 ALS data; mmc7 'Trem2_avg_expression' + 'FoldChange_Stage1DAM_to_Stage2'.
- **Obtained: `KerenShaul2017_DAM_TableS2_up` (471) / `_down` (29)** from `1-s2.0-S0092867417305780-mmc2.xlsx`, URL `https://ars.els-cdn.com/content/image/1-s2.0-S0092867417305780-mmc2.xlsx`.
  Rule: all 500 genes the authors list (Microglia1 [homeostatic] vs Microglia3 [DAM]). Direction is the authors' 'up/down' column
  (a cached `=SIGN(Microglia3 - Microglia1)` value; I checked all 500 against the averages and found no mismatch).
  Caveat: I could not read the table legend, so the authors' stated selection criterion for these 500 genes is unverified.
- **Stage 1 / stage 2: UNAVAILABLE.** mmc7 gives per-gene average expression for resting / stage 1 / stage 2 (Trem2+/+ and -/-) and stage1-to-stage2 fold change for all ~34k genes.
  It does not assign genes to stage 1 or stage 2. That assignment is in main Figure 6, which I couldn't reach, and I did not invent a threshold.
- Note: mmc3 has some gene names stored as Excel date serials (e.g. '36951'). That table was not used for extraction.

## 2. MGnD — Krasemann et al. 2017 Immunity — OBTAINED
- DOI 10.1016/j.immuni.2017.08.008; PMID 28930663; PMCID PMC5719893; PII S1074-7613(17)30366-7.
- Retry 2026-12-10, one attempt per URL:
  `https://pmc.ncbi.nlm.nih.gov/articles/PMC5719893/bin/NIHMS901481-supplement-3.xlsx` returned HTTP 200 but the body was a Google reCAPTCHA
  "Checking your browser" HTML page, not the file. I deleted it and did not try to get around the challenge.
  `https://www.cell.com/immunity/fulltext/S1074-7613(17)30366-7` returned 403 (Cloudflare challenge).
  Elsevier CDN worked: `https://ars.els-cdn.com/content/image/1-s2.0-S1074761317303667-mmc1.pdf` (md5 bc008abadc201195a37f16768b7b6d5a), `-mmc2.xlsx` = Table S1 (md5 636457911db8e4347790aeb5dd9e0c26),
  `-mmc3.xlsx` = Table S2 (md5 3b4cf9495beb4267205c769123e546b8) -> `mgnd_krasemann2017/`. Earlier XML file: md5 dec33fcde17ff9f39bab85800687810d.
- Rule: Table S1 (`1-s2.0-S1074761317303667-mmc2.xlsx`), sheet 'Common afected genes' (header "Common affected genes in disease"), 96 genes.
  The authors colour-code the gene names: red font gives `MGnD_up_Krasemann2017` (28) and blue font gives `MGnD_down_Krasemann2017` (68).
  These counts match the main text exactly: "Cluster 1 was associated with loss of 68 homeostatic microglial genes ... Cluster 2 was associated with upregulation of 28 inflammatory molecules ... We termed this microglial neurodegenerative phenotype as MGnD".
- Caveats: the membership comes from font colour, not a labelled column. Symbols are verbatim, including likely typos 'Lirb4' (probably Lilrb4) and 'il10rb'.
  The 'Fig.1A z-scores' sheet holds 95 genes in 4 k-means cluster labels that do not map onto the 68/28 split, so I did not use it.
  This is the multi-disease (APP-PS1/SOD1/EAE) Nanostring signature. The Clec7a+ APP-PS1 profiles (Table S2) are raw expression without DE calls and were not extracted.

## 3. ARM — Sala Frigerio et al. 2019 Cell Reports — UNAVAILABLE
- DOI 10.1016/j.celrep.2019.03.099; PMID 31018141; PMCID PMC7340153; PII S2211-1247(19)30438-3.
- Retry 2026-12-10: `https://www.cell.com/cell-reports/fulltext/S2211-1247(19)30438-3` returned 403 (Cloudflare challenge).
  Elsevier CDN: only `https://ars.els-cdn.com/content/image/1-s2.0-S2211124719304383-mmc1.pdf` (Figures S1–S6, Tables S1–S2; md5 a38f124707108149cf6976ea17b849eb) and
  `-mmc2.pdf` (the full published article PDF, 43 pages; md5 2e59df2d9bbbc9a5c0748a8833d98766) exist. Probes of mmc3–mmc8 (.xlsx/.xls/.pdf/.csv/.zip) all returned 404.
  Earlier files: XML md5 c2a40d00d972956189a417cfe513aedd; NIHMS supplement md5 49130f6584ae621eb641e490215f9317.
- Reason: the published supplement has only Table S1 (cell counts) and Table S2 (literature AD-gene list). The Methods define the ARM score as
  "top genes showing differential expression between ARM and homeostatic cells ... (n genes = 18)" but neither the text nor the supplements list those genes.
  The article PDF text was searched and has no ARM gene list. The genes the text names (e.g. "Ctsb and Ctsd, Trem2 and Tyrobp, H2-Eb1, Pld3, and Aplp2 ... upregulated in the ARMs cluster")
  are a subset of AD-risk genes, not the signature, so I did not extract them.
- Genes: 0.

## 4. HAM — Srinivasan et al. 2020 Cell Reports  — OBTAINED
- DOI 10.1016/j.celrep.2020.107843; PMID 32610143; PMCID PMC7422733.
- File: `ham_srinivasan2020/NIHMS1608497-supplement-4.xlsx` (= Data S3), URL
  `https://pmc-oa-opendata.s3.amazonaws.com/PMC7422733.1/NIHMS1608497-supplement-4.xlsx`, md5 d8ec850db7f1f837365b9be0bad0cd2a.
  The folder also holds supplements 1,2,3,5,7 and the XML (supplement-6.zip not downloaded); md5s are listed below.
- Rule: STAR Methods "Gene set analysis": *"Gene Sets can be found in Data S3 ... 'HAM-Up'/'HAM-Down' are the DE genes from this study, noted in column N."*
  I selected sheet 'Human Genes' (header row 13) with column N 'Human-AD-Myeloid' == 'Up' / == 'Down'. Gene = column A 'Gene Symbol'.
  One Up row has no symbol (Entrez 100133445, misc_RNA) and is recorded as `ENTREZ:100133445`.
- Genes: HAM_up 45, HAM_down 21. This matches the text: "45 genes increased and 21 genes decreased" (DESeq2, AD vs control SFG CD11b+ cells).
- Caveat: the list includes several LOC/pseudogene/ncRNA entries. The authors excluded APOE from HAM-Up for some analyses (Fig. 7); it is kept here.

## 5. Human microglial states — Sun et al. 2023 Cell — OBTAINED
- DOI 10.1016/j.cell.2023.08.037; PMID 37774678; PMCID PMC10644954; PII S0092-8674(23)00971-6.
- Retry 2026-12-10: `https://pmc.ncbi.nlm.nih.gov/articles/PMC10644954/bin/NIHMS1933479-supplement-11.xlsx` returned a reCAPTCHA HTML page instead of the file (deleted).
  `https://www.cell.com/cell/fulltext/S0092-8674(23)00971-6` returned 403 (Cloudflare challenge).
  Elsevier CDN: `https://ars.els-cdn.com/content/image/1-s2.0-S0092867423009716-mmc1.xlsx` = Table S1 (md5 cbdb1ece575cf1f2f8a63289321af280) -> `sun2023_microglia/`.
  It is the only mmc file found. Its table of contents matches the PMC description of supplement-11 ("Table S1 Metadata, markers and functions, antibodies, primers, DEGs, TWAS").
  Earlier XML md5 e9388a75f1dd08a49fa54eedad91c9e2.
- Rule: sheet 'Page 2.StateMarkers' ("Page 2 (Related to Figure 1). Microglial state marker genes."), grouped by column 'microgliaState'; gene = column 'gene'; all rows as given.
  Methods: "We used the Wilcoxon rank-sum test in Seurat with customized parameters (min.pct = 0.25, logfc.threshold = 0.25) to identify highly expressed genes for each cluster compared to all cells from other clusters."
- Genes per state, `Sun2023_<state>_markers`: MG0 89, MG1 41, MG2 181, MG3 148, MG4 179, MG5 179, MG6 241, MG7 360, MG8 133, MG10 239, MG11 73, MG12 365 (2,228 rows in total).
- Caveats: **MG9 has no rows in the authors' table.** 4 of 2,228 rows have p_val_adj >= 0.05 (1 in MG1, 3 in MG6); I kept them as the authors gave them.
  Genes can be markers of more than one state (704 duplicates across states).

## 6. Olah et al. 2020 Nat Commun — OBTAINED
- DOI 10.1038/s41467-020-19737-2; PMID 33257666; PMCID PMC7704703.
- File: `olah2020_microglia/41467_2020_19737_MOESM7_ESM.xls` (= Supplementary Data 5), URL
  `https://pmc-oa-opendata.s3.amazonaws.com/PMC7704703.1/41467_2020_19737_MOESM7_ESM.xls`, md5 d5ed62728ca6360b91a4701027400354.
  Also downloaded: MOESM1 (Suppl. Info, md5 07a9ee2aff51958a1de83a89f44fc1e7), MOESM2 (file descriptions, md5 a32414e4c6855302916a1060569a1bba),
  MOESM8 (Suppl. Data 6, PASTAA TF results only, md5 4432703508a424e6e30e441c5afb2152), XML (md5 a673541f0c1f3e455a5d3daa7366fcb5).
- Authors' definition (MOESM2): *"Cluster wise signature gene sets. Genes found to be upregulated in each cluster, ordered by the number of pairwise comparisons between clusters in which they came up as significantly upregulated. Importantly, for a gene to be included for a cluster, it must not be downregulated in that cluster with respect to any other clusters."*
  The authors' downstream analyses used *"top 50 gene for each cluster based on the list in Supplementary data 5"*.
- Rule: sheet 'degenes_pairwise_microglia_only', grouped by column 'up_type' (clusters 1–9).
  `Olah2020_clusterK_all` = all genes; `Olah2020_clusterK_top50` = first 50 rows in file order.
- Genes (all / top50): c1 57/50, c2 514/50, c3 208/50, c4 454/50, c5 575/50, c6 618/50, c7 318/50, c8 444/50, c9 1312/50.
- Caveat: only microglial clusters 1–9 are in this sheet. Within equal `num_down_types` the tie order is as the file gives it
  (the authors did not state a secondary sort), so the top-50 cut-off may differ from theirs at ties. Genes can appear in more than one cluster.

## 7a. BAM programs — Van Hove et al. 2019 Nat Neurosci — UNAVAILABLE
- DOI 10.1038/s41593-019-0393-4; PMID 31061494; no PMCID.
- None of the newly allowed hosts serves this Nature Neuroscience paper (nature.com is still not allowed), so there was nothing new to retry.
  First-pass result stands: all Springer ESM files (MOESM1–4) were fetched and none has a LYVE1+ / MHC-II BAM gene list.
  md5: MOESM1 0ea26fdfd697ce5f6bba9039e9973e77, MOESM2 4ad16e6848dc254111ef9022558a550a, MOESM3 6e30c1ccea9839c0464a79664ee3d03e, MOESM4 8139cb5bc09f8f8de7d616335072c46a.
- Genes: 0.

## 7b. BAM programs — Jordão et al. 2019 Science — UNAVAILABLE
- DOI 10.1126/science.aat7554; PMID 30679343; no PMCID.
- Retry 2026-12-10, one attempt each: `https://www.science.org/doi/10.1126/science.aat7554`,
  `https://www.science.org/doi/suppl/10.1126/science.aat7554`, and
  `https://www.science.org/doi/suppl/10.1126/science.aat7554/suppl_file/aat7554_jordao_sm.pdf` (a guessed file name) all returned 403 with a Cloudflare "Just a moment..." challenge page.
  The host is allowed by the proxy but the site blocks automated clients. No file was saved and no folder was created.
- Genes: 0.

## 8. Perivascular/parenchymal border macrophages — Drieu et al. 2022 Nature — PARTIAL (text examples only)
- DOI 10.1038/s41586-022-05397-3; PMID 36352225; PMCID PMC9899827 (author manuscript).
- Fetched: `.../PMC9899827.1/PMC9899827.1.xml` (md5 b2198d198382a693272e0db9801d5ab5) and
  `https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-05397-3/MediaObjects/41586_2022_5397_MOESM1_ESM.pdf`
  (Suppl. Info: original western blots only; md5 4d431afebbed5c5341200236b28a834f) -> `drieu2022_pvm/`.
  MOESM2 exists (reporting summary, not downloaded). No supplementary table or DE gene list exists in the retrievable files.
- Rule: verbatim gene names from the main-text sentence *"cluster 2 could be identified as professional scavenger cells (Cd163, Cd38, Lyve1, Msr1, Cd36) when compared to the other clusters, which expressed genes related to antigen presentation (H2-Ab1, Cd74, Cd83, Cd14, Nlrp3) (Extended Data Fig. 7c–e)"*, extracted from the XML by regex.
- Genes: Drieu2022_PBM_scavenger_text 5; Drieu2022_PBM_antigenpresentation_text 5.
- Caveat: these are **illustrative example genes, not a defined signature**. Use them only for annotation or sanity checks, not for scoring.

## 9. AD GWAS loci — Bellenguez et al. 2022 Nat Genet — OBTAINED
- DOI 10.1038/s41588-022-01024-z; PMID 35379992; PMCID PMC9005347.
- File: `bellenguez2022_gwas/41588_2022_1024_MOESM4_ESM.xlsx` (Supplementary Tables 1–47), URL
  `https://pmc-oa-opendata.s3.amazonaws.com/PMC9005347.1/41588_2022_1024_MOESM4_ESM.xlsx`, md5 4726c1a9d60d08965821a0eeed3f39ba
  (XML md5 d0fba9972bc202a017b5ba0b0fc019d2).
- `Bellenguez2022_AD_loci_nearest_gene`: sheet 'Supplementary Table 5', column 'Gene'. Footnote d: *"Nearest protein coding gene according to Gencode release 33"*.
  All 83 variant rows (44 labelled 'New' in column 'Known locus'), giving 77 unique entries.
  Entries are kept verbatim, including the non-symbol entry "IGH gene cluster". These are nearest genes, not causal nominations.
- `Bellenguez2022_newloci_tier1` / `_tier2`: sheet 'Supplementary Table 20', column 'Gene Prioritization Tier' == 'Tier 1' / 'Tier 2'.
  This is the authors' prioritization of **new loci only**; the scoring rules are quoted in the sheet caption and Suppl. Table 19.
  Tier 1: 31 genes; Tier 2: 24 genes.

---

## md5sums of all raw files
```
a38f124707108149cf6976ea17b849eb  arm_salafrigerio2019/1-s2.0-S2211124719304383-mmc1.pdf
2e59df2d9bbbc9a5c0748a8833d98766  arm_salafrigerio2019/1-s2.0-S2211124719304383-mmc2.pdf
49130f6584ae621eb641e490215f9317  arm_salafrigerio2019/NIHMS1596077-supplement-1.pdf
c2a40d00d972956189a417cfe513aedd  arm_salafrigerio2019/PMC7340153.1.xml
0ea26fdfd697ce5f6bba9039e9973e77  bam_vanhove2019/41593_2019_393_MOESM1_ESM.pdf
4ad16e6848dc254111ef9022558a550a  bam_vanhove2019/41593_2019_393_MOESM2_ESM.pdf
6e30c1ccea9839c0464a79664ee3d03e  bam_vanhove2019/41593_2019_393_MOESM3_ESM.xlsx
8139cb5bc09f8f8de7d616335072c46a  bam_vanhove2019/41593_2019_393_MOESM4_ESM.xlsx
4726c1a9d60d08965821a0eeed3f39ba  bellenguez2022_gwas/41588_2022_1024_MOESM4_ESM.xlsx
d0fba9972bc202a017b5ba0b0fc019d2  bellenguez2022_gwas/PMC9005347.1.xml
b51901b1b38ae7f974009a736b464bf7  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc1.xlsx
3467b44f5caae9a0721f58af694d4b67  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc2.xlsx
f6e1e591711e2adf07798135d75ced07  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc3.xlsx
1be5c22e134b688c8bf0b13b1df8e12d  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc4.xlsx
976b1fa388f10efc53bccc76b0f259f6  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc5.xlsx
fa979936fc1c1250b4a2460f8c51317f  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc6.xlsx
66636d3a8972de06537907d951530324  dam_kerenshaul2017/1-s2.0-S0092867417305780-mmc7.xlsx
4d431afebbed5c5341200236b28a834f  drieu2022_pvm/41586_2022_5397_MOESM1_ESM.pdf
b2198d198382a693272e0db9801d5ab5  drieu2022_pvm/PMC9899827.1.xml
bba132104f11a5e3397bbfa9e8eb8a47  ham_srinivasan2020/NIHMS1608497-supplement-1.pdf
bc3a4b9df5e7110155bf6750eea5df06  ham_srinivasan2020/NIHMS1608497-supplement-2.xlsx
87ccb35fac9167364fff2ece81551035  ham_srinivasan2020/NIHMS1608497-supplement-3.xlsx
d8ec850db7f1f837365b9be0bad0cd2a  ham_srinivasan2020/NIHMS1608497-supplement-4.xlsx
2bd7db63ab38d8a0d0553af939fb2bad  ham_srinivasan2020/NIHMS1608497-supplement-5.pdf
40efd79952259c44b2100d87623fa9eb  ham_srinivasan2020/NIHMS1608497-supplement-7.pdf
cea0a4e954495258fd56870d6cac2fa8  ham_srinivasan2020/PMC7422733.1.xml
bc008abadc201195a37f16768b7b6d5a  mgnd_krasemann2017/1-s2.0-S1074761317303667-mmc1.pdf
636457911db8e4347790aeb5dd9e0c26  mgnd_krasemann2017/1-s2.0-S1074761317303667-mmc2.xlsx
3b4cf9495beb4267205c769123e546b8  mgnd_krasemann2017/1-s2.0-S1074761317303667-mmc3.xlsx
dec33fcde17ff9f39bab85800687810d  mgnd_krasemann2017/PMC5719893.1.xml
07a9ee2aff51958a1de83a89f44fc1e7  olah2020_microglia/41467_2020_19737_MOESM1_ESM.pdf
a32414e4c6855302916a1060569a1bba  olah2020_microglia/41467_2020_19737_MOESM2_ESM.pdf
d5ed62728ca6360b91a4701027400354  olah2020_microglia/41467_2020_19737_MOESM7_ESM.xls
4432703508a424e6e30e441c5afb2152  olah2020_microglia/41467_2020_19737_MOESM8_ESM.xls
a673541f0c1f3e455a5d3daa7366fcb5  olah2020_microglia/PMC7704703.1.xml
21bb9b310dd0dc8eca65d72f3e72b7ee  olah2020_microglia/cluster_labels_from_text.tsv
cbdb1ece575cf1f2f8a63289321af280  sun2023_microglia/1-s2.0-S0092867423009716-mmc1.xlsx
e9388a75f1dd08a49fa54eedad91c9e2  sun2023_microglia/PMC10644954.319.xml
```
