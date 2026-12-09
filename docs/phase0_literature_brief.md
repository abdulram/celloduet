# Phase 0 Literature Brief: Border-Associated Macrophages (BAMs) in Alzheimer's Disease

**Scope:** Parenchymal perivascular macrophages (PVMs) and leptomeningeal macrophages (mouse and human), with dural and choroid plexus (CP) macrophages as brief context. Emphasis added per researcher: SPP1/osteopontin; and validated antibodies for multiplex protein imaging.

**Verification note:** Every citation below was confirmed against PubMed metadata (PMID + DOI + first author + year + journal). Claims are tagged **ESTABLISHED**, **CONTESTED**, or **SPECULATIVE**. Papers that could not be verified, or whose support for a specific claim could not be confirmed, are in the UNVERIFIED section. Source: data retrieved from PubMed; DOIs linked in the reference table.

Terminology: "BAM" (border-associated macrophage) = "CAM" (CNS-associated macrophage) = "PBM" (parenchymal border macrophage, Drieu usage). PVM = perivascular macrophage (a BAM subset). This brief treats PVMs and leptomeningeal macrophages as the primary BAM subsets of interest.

---

> **Editorial note (lead reviewer, 2026-12-09).** Six references were re-checked independently against PubMed (Brioschi 2026, Albertini 2026, Sanchez-Molina 2026, Bathini 2026, De Schepper 2023, Kearns 2023); all matched. Single-study findings were relabelled from ESTABLISHED to SINGLE STUDY. Pipeline implication: the SPP1 receptors De Schepper infer on microglia (αvβ1, αvβ5 integrins) are **not** SPP1 pairs in CellPhoneDB v2 or v5 — see decision log F1.

## 1. Origin & Turnover

**Embryonic/yolk-sac origin of BAMs — ESTABLISHED (mouse).**
Fate-mapping shows perivascular, subdural meningeal, and choroid plexus macrophages arise from hematopoietic precursors during embryonic development and, except for CP macrophages, establish stable, long-lived populations with low blood-monocyte input; their generation depends on PU.1 but not MYB/BATF3/NR4A1 [Goldmann 2016, Nat Immunol, PMID 27135602, 10.1038/ni.3423]. Early fate segregation is detectable in the yolk sac: BAMs derive mostly from early erythro-myeloid progenitors, and microglia vs BAM lineages separate early, with microglial (not BAM) development requiring TGF-β [Utz 2020, Cell, PMID 32259484, 10.1016/j.cell.2020.03.021].

**Postnatal specification of PVMs in defined niches — ESTABLISHED (mouse), refines the simple "all yolk-sac" model.**
Only meningeal macrophages and microglia share a common prenatal progenitor; PVMs originate from perinatal meningeal macrophages *after birth* in an integrin-dependent manner, and PVM establishment critically requires arterial vascular smooth muscle cells [Masuda 2022, Nature, PMID 35444273, 10.1038/s41586-022-04596-2; author correction PMID 36131025, 10.1038/s41586-022-05361-1]. This nuances the Goldmann/Utz picture: perivascular identity is specified locally and postnatally rather than being fixed in the yolk sac.

**Low monocyte replacement of PVM/leptomeningeal BAMs vs higher turnover in dura/CP — ESTABLISHED (mouse).**
BAMs show mixed ontogeny and subset-specific self-renewal; dural and CP macrophages turn over faster / are partially monocyte-replaced, whereas parenchymal perivascular and subdural leptomeningeal BAMs are comparatively stable [Van Hove 2019, Nat Neurosci, PMID 31061494, 10.1038/s41593-019-0393-4; Goldmann 2016, Nat Immunol, PMID 27135602]. Lineage tracing indicates adult Lyve1+ PVMs are replenished largely independently of bone marrow [Siret 2022, Nat Commun, PMID 36450771, 10.1038/s41467-022-35166-9].

**BAM stability is maintained during AD progression — ESTABLISHED (mouse); CONTESTED as a general rule.**
In AD models, CD206+ BAMs and microglia largely retain embryonic origin and are minimally replaced by bone-marrow-derived cells; turnover is not accelerated by AD, while most other myeloid cells are swiftly replenished [Wu 2021, eLife, PMID 34609281, 10.7554/eLife.71879]. Counterpoint (CONTESTED): under sustained niche availability or depletion, monocytes can efficiently replace *all* brain macrophages, including embryonal BAMs, and can engraft as long-lived macrophages; putative monocyte-derived macrophages are identifiable in human AD brains [Bastos 2025, Immunity, PMID 40311613, 10.1016/j.immuni.2025.04.006]. Thus BAM stability is the steady-state default but is not absolute.

**Maintenance signals — ESTABLISHED (mouse).** BAM embryonic development requires CSF-1, while IL-34 (from mural cells and perivascular fibroblasts) is critical for adult BAM maintenance; loss alters cerebrovascular function [Van Hove 2025, Immunity, PMID 40315842, 10.1016/j.immuni.2025.04.003]. cMAF is a key transcription factor for CD163+ PVM identity in mouse and human [Brioschi 2026, Cell, PMID 42600613, 10.1016/j.cell.2026.07.043]. IRF8 drives brain-macrophage maturation/diversity [Van Hove 2019, Nat Neurosci, PMID 31061494].

**Disease-specific myeloid dynamics — ESTABLISHED.** High-dimensional (CyTOF) mapping shows microglia, several BAM subsets, and DCs coexist at steady state and undergo disease-specific changes in aging, AD, and MS models [Mrdjen 2018, Immunity, PMID 29426702, 10.1016/j.immuni.2018.01.011]. During neuroinflammation, endogenous CNS macrophages self-renew and shift from random proliferation toward clonal expansion [Jordão 2019, Science, PMID 30679343, 10.1126/science.aat7554].

---

## 2. Markers Distinguishing BAMs from Microglia and Monocyte-Derived Macrophages

**Core mouse BAM vs microglia marker split — ESTABLISHED.**
BAMs (PVM/leptomeningeal): Mrc1/CD206, Lyve1, Cd163, Pf4, F13a1, Ms4a7, Cd38, Siglec1/CD169, FOLR2; with an MHC-II-high vs MHC-II-low BAM axis. Microglia: P2ry12, Tmem119, Sall1, Hexb, Cx3cr1 (plus Slc2a5/SLC2A5, Adgrg1/GPR56). Monocytes/monocyte-derived: Ly6c2, Ccr2. These distinctions were established by scRNA-seq/CyTOF/fate-mapping atlases [Van Hove 2019, Nat Neurosci, PMID 31061494; Mrdjen 2018, Immunity, PMID 29426702; Jordão 2019, Science, PMID 30679343]. CD163+ PVMs express high CD163/CD206/CD38/FOLR2/LYVE1 but not MHC-II and are enriched in perivascular spaces [Brioschi 2026, Cell, PMID 42600613].

**Lyve1+ PVM heterogeneity — ESTABLISHED (mouse).** Beyond canonical Lyve1+F4/80+CD206+CX3CR1+ PVMs, a CX3CR1− PVM population shares location/phagocytic function; parenchymal vasculature mostly hosts Lyve1+MHCII− PVMs with low–intermediate CD45 [Siret 2022, Nat Commun, PMID 36450771]. Lyve1+ PVM vascular coverage is vessel-type- and brain-region-dependent and developmentally dynamic [Karam 2022, J Cereb Blood Flow Metab, PMID 35751367, 10.1177/0271678X221101643].

**Human single-nucleus/protein evidence — ESTABLISHED.**
Human leptomeningeal snRNA-seq resolves BAMs distinct from microglia: BAM-enriched LYVE1, CD163, F13A1, COLEC12; microglia-enriched ADGRG1, SLC2A5, P2RY12, C3, SORL1; BAMs express AD GWAS risk genes [Kearns 2023, Nat Commun, PMID 37923721, 10.1038/s41467-023-42825-y]. Human brain vascular atlases capture a brain-barrier/perivascular macrophage cluster separate from microglia; notably, mouse perivascular-fibroblast Spp1 is instead expressed by human myeloid cells + oligodendrocytes (species difference) [Yang 2022, Nature, PMID 35165441, 10.1038/s41586-021-04369-3; Garcia 2022, Nature, PMID 35158371, 10.1038/s41586-022-04521-7]. The SEA-AD atlas groups myeloid cells as monocytes, CAMs/PVMs, and microglia, and uses a combined "Micro-PVM" supertype series (e.g., micro-PVM_3 disease-associated, micro-PVM_4 lipid/homeostatic) rather than cleanly separating PVM from microglia [Gabitto 2024, Nat Neurosci, PMID 39402379, 10.1038/s41593-024-01774-5]. Large human myeloid atlases (832,505 cells, 1,607 donors) delineate 13 myeloid subtypes incl. perivascular macrophages and a GPNMB disease-associated microglial subtype [Lee 2026, Nat Genet, PMID 42581323, 10.1038/s41588-026-02716-6].

**Pitfall — disease-associated microglia gain CD163/MRC1/MHC-II — ESTABLISHED/CONTESTED.**
In human AD, IBA1+ cells around Aβ plaques can express CD163 (a predominantly BAM marker), so CD163+ cells near plaques may be either infiltrated BAMs or microglia that acquired a BAM-like phenotype — marker overlap confounds classification [Sanchez-Molina 2026, Nat Neurosci, PMID 42151483, 10.1038/s41593-026-02267-3]. Spatial proteomics (CODEX-CNS) identifies a "BAM-like microglia" (BLM) cluster co-expressing CD163 and TMEM119 [Sanchez-Molina 2026]. This means CD163/MRC1 are **not** sufficient alone to call a cell a BAM in diseased human cortex.

**Pitfall — low BAM capture in snRNA-seq and dissociation bias — ESTABLISHED.** Taxonomies "have been difficult to reconcile," and many human snRNA-seq studies collapse PVM and microglia into a joint supertype because BAMs are sparse and hard to separate at the nucleus level [Gabitto 2024, Nat Neurosci, PMID 39402379]. Human leptomeningeal work explicitly notes limited workable antibodies/probes constrain spatial resolution of rare BAM subtypes [Kearns 2023, Nat Commun, PMID 37923721]. Monocyte-derived vs resident BAM/microglia cannot be separated by transcriptome alone once engrafted [Bastos 2025, Immunity, PMID 40311613].

---

## 3. Functions

**CSF flow / arterial motion & ECM remodeling — ESTABLISHED (mouse) with human correlate.**
Parenchymal border macrophages (PVM + leptomeningeal) regulate CSF flow dynamics; a LYVE1-high/CD163-high subset associated with the arterial tree regulates arterial motion driving CSF flow. Depletion causes ECM protein accumulation that obstructs perivascular CSF access and impairs clearance; aging-associated impairment is restored by intracisternal M-CSF. Human AD snRNA-seq points to altered phagocytosis/endocytosis/IFN-γ signaling on PBMs [Drieu 2022, Nature, PMID 36352225, 10.1038/s41586-022-05397-3].

**Vascular dysfunction / ROS via Nox2 in Aβ models — ESTABLISHED (mouse).**
PVMs are the principal source of ROS mediating Aβ-induced neurovascular dysfunction, acting via the innate receptor CD36 and a Nox2 NADPH oxidase; clodronate depletion of PVMs or bone-marrow chimerism abrogates the effect [Park 2017, Circ Res, PMID 28515043, 10.1161/CIRCRESAHA.117.311054]. BAM-specific CD36 deletion (bone-marrow chimera) suppresses ROS, rescues neurovascular function, and reduces CAA (Aβ1-40) and cognitive deficits without affecting parenchymal plaques [Uekawa 2023, Mol Neurodegener, PMID 37789345, 10.1186/s13024-023-00660-1].

**Hypertension — ESTABLISHED (mouse).** PVMs drive neurovascular and cognitive dysfunction in hypertension: BBB-permeant angiotensin II activates AT1 receptors on PVMs to generate ROS via NOX2 [Faraco 2016, J Clin Invest, PMID 27841763, 10.1172/JCI86950].

**Amyloid clearance & CAA regulation — ESTABLISHED (mouse); direction CONTESTED.**
Depleting PVMs increases vascular Aβ (thioflavin-S+ vessels, vascular Aβ42), whereas stimulating PVM turnover reduces CAA — i.e., PVMs physiologically limit CAA [Hawkes & McLaurin 2009, PNAS, PMID 19164591, 10.1073/pnas.0805453106]. BAMs take up more Aβ per cell than microglia in healthy brain; Maf-dependent BAM depletion (×5xFAD) worsens CAA and Aβ burden, and BAM number/endocytic capacity fall with AD progression in mouse and human [Adler 2026, bioRxiv preprint, PMID 41676677, 10.64898/2026.01.31.703045 — PREPRINT, not peer-reviewed]. BAMs rhythmically scavenge fluid-borne Aβ via CD206 under circadian (Bmal1) control; BAM Bmal1 deletion worsens perivascular/leptomeningeal plaque in AD mice [Barr 2026, Immunity, PMID 43044601, 10.1016/j.immuni.2026.10.014; related preprint Barr 2025, bioRxiv, PMID 41427288]. The tension with Park/Uekawa (PVMs harmful via CD36/Nox2) vs Hawkes/Adler/Barr (PVMs protective clearers) is a genuine open controversy (see §6).

**Antigen presentation / meningeal immunity / T cells — ESTABLISHED (mouse).** Endogenous CNS tissue macrophages are largely redundant for antigen presentation in neuroinflammation [Jordão 2019, Science, PMID 30679343]; however, in an α-synuclein PD model, BAMs (not microglia) are the essential MHC-II+ antigen-presenting cells initiating CD4 T-cell responses [Schonhoff 2023, Nat Commun, PMID 37365181, 10.1038/s41467-023-39060-w]. Human leptomeninges host mostly CD8+ tissue-resident-memory T cells alongside BAMs [Kearns 2023, Nat Commun, PMID 37923721]. Meningeal lymphatic function modulates microglial responses and anti-Aβ immunotherapy outcome [Da Mesquita 2021, Nature, PMID 33911285, 10.1038/s41586-021-03489-0].

**LYVE1+ PVM–vascular/smooth-muscle interactions — ESTABLISHED (mouse) + human.** LYVE1+ PVMs regulate arterial motion [Drieu 2022]; IL-34 from mural cells/perivascular fibroblasts maintains PVMs, and PVM loss increases arteriolar flow velocity/vasomotion [Van Hove 2025, Immunity, PMID 40315842]. cMAF-dependent IGF1 from CD163+ PVMs signals to endothelial/arterial cells to support vasodilation; conserved in human [Brioschi 2026, Cell, PMID 42600613]. PVM establishment itself depends on arterial smooth muscle cells [Masuda 2022, Nature, PMID 35444273].

---

## 4. AD-Specific Changes (mouse models and human AD; CAA; APOE; TREM2; complement)

**BAM changes in AD — ESTABLISHED.** BAM transcriptomic/number changes occur in AD models and human AD [Mrdjen 2018, Immunity, PMID 29426702; Drieu 2022, Nature, PMID 36352225]. Reviews synthesizing BAMs as AD players: [Sun 2024, J Neuroinflammation, PMID 38481312, 10.1186/s12974-024-03059-x; Zheng 2025, Exp Neurol, PMID 39461707, 10.1016/j.expneurol.2024.115021; Da Mesquita 2024, Trends Immunol, PMID 38632001, 10.1016/j.it.2024.03.007].

**DAM vs monocyte-derived "DIM" dual ontogeny — ESTABLISHED.** The DAM population in AD models comprises embryonic TREM2-dependent neuroprotective DAM plus monocyte-derived TREM2+ disease inflammatory macrophages (DIMs) accumulating with aging; conserved in human [Silvin 2022, Immunity, PMID 35931085, 10.1016/j.immuni.2022.07.004]. Canonical DAM defined in [Keren-Shaul 2017, Cell, PMID 28602351, 10.1016/j.cell.2017.05.018].

**Human microglial/myeloid states in AD — ESTABLISHED.** 12 microglial states incl. lipid-processing (MG4) and phagocytic (MG5) that is lower than BAM phagocytic enrichment; SPP1 marks an ACT2 epigenomic state [Sun 2023, Cell, PMID 37774678, 10.1016/j.cell.2023.08.037]. GPNMB disease-associated microglial subtype expands with AD and depends on TREM2; APOE-SORL1/APOE-TREM2 interactions prioritized [Lee 2026, Nat Genet, PMID 42581323].

**APOE4 and BAMs — ESTABLISHED (mouse) / emerging (human).** BAMs are both source and effector of ApoE4-mediated neurovascular dysfunction (via ROS); ApoE4 in BAMs alone confers susceptibility to oligemic white-matter injury and is sufficient to damage ApoE3 brains [Anfray 2024, Nat Neurosci, PMID 39294490, 10.1038/s41593-024-01757-6; preprint Iadecola 2023, Res Sq, PMID 37577565]. The protective cMAF–IGF1 PVM program is abrogated in APOE4 carriers [Brioschi 2026, Cell, PMID 42600613].

**TREM2 and CAA — ESTABLISHED (mouse).** Trem2 loss in CAA-prone Tg-SwDI mice markedly decreases CAA despite increased total brain Aβ — microglia/macrophage TREM2 promotes vascular amyloid association [Zhong 2024, Alzheimers Dement, PMID 39308178, 10.1002/alz.14222; preprint Zhong 2023, bioRxiv, PMID 37961542].

**Complement in CAA — ESTABLISHED (human neuropathology).** Capillary CAA (type 1) shows near-exclusive capillary C1q, C3d, macrophage scavenger receptor, and ApoE; arteriolar CAA shows intense C1q/C3d and weaker C5b-9/C6 [Matsuo 2017, Dement Geriatr Cogn Disord, PMID 29421784, 10.1159/000486091].

**Senescent BAMs — SPECULATIVE/emerging (mouse).** BAMs acquire senescence-associated features in early brain aging (possibly from Aβ exposure) and propagate senescence to microglia via migrasomes/AIM-CD16; blocking migrasomes (Tspan4 siRNA) improves cognition in aged mice [Hu 2025, Nat Aging, PMID 40931113, 10.1038/s43587-025-00956-5].

---

## 5. Anti-Amyloid Antibodies and ARIA (BAM/PVM involvement) — report only what is verified

**Mouse mechanistic (primary) — ESTABLISHED within model.**
Anti-Aβ (3D6, the bapineuzumab murine surrogate) forms immune complexes on vascular amyloid and activates CD169+ (Siglec1+) PVMs; activated PVMs (Fc-receptor/Fc signaling) upregulate Timp1 and MMP9, with increased vascular permeability, inflammatory monocyte recruitment, and microhemorrhages co-localizing with hemosiderin [Taylor 2023, Mol Neurodegener, PMID 37649100, 10.1186/s13024-023-00649-w]. CD206+/CD163+ PVMs associate with vascular amyloid in leptomeninges and penetrating cortical vessels of hTau-APP-KI / PDAPP mice after 3D6 treatment. Follow-up (digital spatial profiling) links peripheral immune responses + PVM activation to smooth-muscle-cell loss / vascular fibrosis, and identifies tissue-resident vs monocyte-derived Trem2+ macrophage subsets around vascular amyloid [Taylor 2024, Mol Neurodegener, PMID 39434125, 10.1186/s13024-024-00758-0].

**Complement as early ARIA driver — ESTABLISHED within model.** 3D6 binds CAA acutely → C1q binding and classical complement activation; short/long-term dosing elevates CAA/plaque complement, RBC extravasation, microhemorrhage, MMP-9, BBB disruption; C3 correlates with microhemorrhage severity; PVMs co-localize with complement-decorated CAA [Bathini 2026, Mol Neurodegener, PMID 42363270, 10.1186/s13024-026-00965-x; preprint Bathini 2026, bioRxiv, PMID 41867862].

**SPP1 induced by lecanemab — SINGLE STUDY (xenograft model; not yet replicated).** In a human-microglia xenograft mouse model, lecanemab clears Aβ via Fc-dependent microglial effector function; SPP1/osteopontin is identified as a major factor induced by treatment and promotes Aβ clearance. The paper also notes Fc/complement activation on BAMs by the lecanemab Fc moiety could trigger harmful vascular responses (raised as mechanism, not directly demonstrated here) [Albertini 2026, Nat Neurosci, PMID 41286448, 10.1038/s41593-025-02125-8].

**Human neuropathology of anti-amyloid therapy — ESTABLISHED (case-level); PVM-specific role CONTESTED/indirect.**
Autopsy after 3 lecanemab infusions: histiocytic vasculitis in CAA vessels, fragmentation/phagocytosis of vascular Aβ, suggesting ARIA may reflect an Aβ "phagocytic syndrome" in cerebral vasculature [Castellani 2023, J Alzheimers Dis, PMID 37125554, 10.3233/JAD-221305]. Fatal lecanemab-associated cerebral amyloid-related inflammation/arteritis with perivascular lymphocytic infiltrates, reactive macrophages, and fibrinoid vessel degeneration (APOE4/4) [Solopova 2023, Nat Commun, PMID 38086820, 10.1038/s41467-023-43933-5]. These describe macrophages/histiocytes in the vascular ARIA lesion but do not specifically lineage-trace resident PVMs/BAMs.

**Mechanistic review framing — context.** ARIA as a neurovascular-unit immune problem implicating PVMs/BBB [Foley 2023, Mol Neurodegener, PMID 37858154, 10.1186/s13024-023-00667-8]; perspective positioning PVMs within a multicellular Aβ-antibody clearance network [Zhan 2026, Mol Neurodegener review, PMID 42464289, 10.1186/s13024-026-00972-y].

**Caveat on CAA-ri as ARIA model (human) — note.** In CAA-related inflammation biopsies, CD68+ microglia/macrophage response was *not* disease-specific, while CD8+ T cells predominated — cautioning against attributing ARIA solely to macrophages [Norton 2026 abstract, Alzheimers Dement, PMID 43136970, 10.1002/alz71965_008679 — CONFERENCE ABSTRACT].

---

## 6. Open Questions & Controversies

- **Protective vs harmful PVMs in CAA — CONTESTED.** Harmful axis: CD36/Nox2 ROS, neurovascular dysfunction [Park 2017, PMID 28515043; Uekawa 2023, PMID 37789345; Faraco 2016, PMID 27841763]. Protective axis: PVMs clear vascular Aβ and limit CAA [Hawkes 2009, PMID 19164591; Adler 2026 preprint, PMID 41676677; Barr 2026, PMID 43044601]. Likely context/subset/stage dependent (CD36-driven ROS vs CD206-driven scavenging); unresolved.
- **Human vs mouse marker transfer — CONTESTED.** Spp1 is a perivascular-fibroblast gene in mouse but a myeloid/oligodendrocyte gene in human [Yang 2022, PMID 35165441]; De Schepper localizes SPP1 to PVMs in both (see §7). Transfer of mouse BAM markers (Lyve1, Cd163, F13a1) is validated in human leptomeninges [Kearns 2023, PMID 37923721] but DAM-microglia can co-opt CD163/MRC1 [Sanchez-Molina 2026, PMID 42151483].
- **Can microglia and PVM states be separated in snRNA-seq? — CONTESTED/largely NO at present.** Many human atlases merge them into Micro-PVM supertypes due to sparsity/dissociation bias [Gabitto 2024, PMID 39402379]; protein/spatial methods find hybrid "BAM-like microglia" [Sanchez-Molina 2026, PMID 42151483].
- **BAM depletion-tool specificity — ESTABLISHED caveats.** Clodronate ICV (Park 2017) and CSF1R inhibitors are not BAM-specific. Single-promoter Cre lines (Lyz2, Cx3cr1, Mrc1) lack specificity; a binary complementation Cre system (Sall1^nCre^:Cx3cr1^cCre^ for microglia; Lyve1^nCre^:Cx3cr1^cCre^ for vasculature-associated macrophages) improves targeting [Kim 2021, Immunity, PMID 33333014, 10.1016/j.immuni.2020.11.007]. Mrc1^Cre^ (CD206) used to delete PVMs [Van Hove 2025, PMID 40315842]. Pf4(Cx3cr1)-Cre is widely used for meningeal/BAM reporters (e.g., intravital Ca2+ imaging) but also labels megakaryocytes/platelets and is not CNS-specific [Carneiro-Nascimento 2026, eLife, PMID 42126091, 10.7554/eLife.109888; megakaryocyte Pf4-Cre context: Lan 2024, EMBO J, PMID 38580775]. **Recommendation:** combine a BAM-Cre with a reporter + marker confirmation; avoid attributing clodronate/CSF1R phenotypes to BAMs alone.

### Recent (2023–2026) spatial transcriptomics / spatial proteomics on BAMs/PVMs in AD or CAA
- **CODEX-CNS multiplex protein imaging (human AD frontal cortex):** BAM-like microglia (CD163+TMEM119+) associate with dense Aβ plaques/ApoE/astrocytes [Sanchez-Molina 2026, Nat Neurosci, PMID 42151483]. **Directly relevant to the planned multiplex imaging follow-up.**
- **Spatial atlas of human brain vasculature (temporal cortex + hippocampus):** vascular cell "ensembles" include PVM subsets aligned to arteriovenous axis; disease susceptibility mapping [Wang 2026, Cell, PMID 42537647, 10.1016/j.cell.2026.07.007].
- **Human choroid plexus (CONTEXT, snRNA-seq + spatial):** BAMs shift inflammatory→stress states in AD [Philippe 2025, bioRxiv, PMID 41394664, 10.1101/2025.11.23.690014 — PREPRINT]; expansion of TTN+ perivascular/stromal macrophages in AD CP [Bhatta 2026, Cell Rep, PMID 42599802, 10.1016/j.celrep.2026.117859].
- **Human AD leptomeninges (snRNA-seq + RNAscope/IHC):** BAM/fibroblast AD DEGs; AD-exclusive APP, SPP1, MHC-I, TGFβ signaling involving BAMs [Kearns 2023, Nat Commun, PMID 37923721].
- **CAA spatial (human, Xenium + 4i, ROSMAP calcarine cortex):** CAA-associated glial molecular signatures [Taga 2026 abstract, Alzheimers Dement, PMID 43136282, 10.1002/alz71965_001020 — CONFERENCE ABSTRACT].

---

## 7. SPP1 (Osteopontin) in BAMs / Perivascular Cells in AD *(researcher focus)*

**Perivascular SPP1 drives microglial phagocytic states / synaptic engulfment — SINGLE STUDY, strong (mouse, genetic loss-of-function) + human IHC localization.**
In App^NL-F^ and other AD models, SPP1/osteopontin is upregulated predominantly by perivascular macrophages (and, less, by perivascular fibroblasts), region-specifically in the hippocampal perivascular space. Perivascular SPP1 is required for microglia to engulf synapses and upregulate phagocytic markers (C1qa, Grn, Ctsb) in the presence of Aβ oligomers; Spp1 deletion prevents synaptic loss. CLEM + mRNA in situ identify PVMs as the SPP1 source in mice, translating to human: SPP1 immunoreactivity lines hippocampal vasculature in postmortem AD, occasionally overlaying CD206+ cells [De Schepper 2023, Nat Neurosci, PMID 36747024, 10.1038/s41593-023-01257-z]. Inferred microglial SPP1 receptors affected: Itgav, Itgb1, Itgb5 (integrins) plus Tgfbr1/Tgfbr2.

**SPP1 in human AD microglia/macrophage states — ESTABLISHED.** SPP1 marks an AD-associated microglial epigenomic/transcriptional state (ACT2) [Sun 2023, Cell, PMID 37774678]; cortical SPP1/osteopontin protein and expression associate with faster cognitive decline and greater odds of common neuropathologies, with an ITGAX+ microglial subpopulation linked to AD and CAA [Lopes 2024, Alzheimers Dement, PMID 37727065, 10.1002/alz.13474]. SPP1 recurs in cross-disease neurodegeneration microglial programs and as a biomarker [Palma 2026, Glia, PMID 42011986, 10.1002/glia.70163]. CSF osteopontin is elevated in AD and correlates with MMSE/decline [Comi 2010, J Alzheimers Dis, PMID 20308780, 10.3233/JAD-2010-1309].

**SPP1 receptors — ESTABLISHED (general)/ partially verified in brain.** OPN/SPP1 engages CD44 (and CD44 splice variants) and integrins (via RGD and SVVYGLR motifs: αvβ1/β3/β5, α4β1, α9β1, α8β1, α5β1); brain OPN signaling reviewed [Yim 2022, Immunol Rev, PMID 35451082, 10.1111/imr.13081]. In primate cortex, microglial SPP1 co-localizes with CD44; neuronal SPP1 with integrin αV [Sugiyama 2019, Brain Res, PMID 30790559, 10.1016/j.brainres.2019.02.021]. The specific De Schepper AD mechanism implicates microglial αvβ1/β5 integrins + TGFBR (not CD44) [De Schepper 2023, PMID 36747024]. Note: the full αvβ1/β3/β5, α4β1, α9β1, α8β1, α5β1 receptor list is established OPN biology generally; receptor usage *specifically by BAM-derived SPP1 in AD brain* beyond αv-integrins/CD44 is **not individually verified** (see UNVERIFIED).

**SPP1 in CAA / vascular contexts — ESTABLISHED (human IHC) + biomarker.** Osteopontin and phospho-SMAD2/3 topographically associate with and precede calcification in CAA-laden vessels in hereditary (Dutch-type) CAA; OPN correlates with CAA severity [Grand Moursel 2019, Brain Pathol, PMID 30868685, 10.1111/bpa.12721]. Plasma osteopontin associates with lobar microbleeds/CAA proxies [Ersözlü 2026, Neurobiol Aging, PMID 42033997, 10.1016/j.neurobiolaging.2026.04.004; preprint PMID 40950503]. OPN is upregulated with cerebrovascular remodeling after transient hypertension in AD rats [Lai 2021, Brain Res, PMID 33582120, 10.1016/j.brainres.2021.147369]. Monocyte/macrophage-derived OPN also promotes Aβ clearance in AD models (protective axis) [Rentsendorj 2018, Brain Behav Immun, PMID 28860067, 10.1016/j.bbi.2017.08.019].

**SPP1 and anti-amyloid therapy — SINGLE STUDY (model).** SPP1 is a major lecanemab-induced factor in human-microglia xenografts and promotes Aβ clearance [Albertini 2026, Nat Neurosci, PMID 41286448].

**Context-dependence — note.** OPN is protective (phagocytic clearance, remyelination) or detrimental (neuron engulfment, chronic inflammation) depending on source, cleavage, receptor, location, and stage; CSF/plasma OPN rises prodromal→symptomatic in AD [Huang 2026 review, J Int Med Res, PMID 42684942, 10.1177/03000605261476190; Li 2024 review, J Integr Neurosci, PMID 39344228, 10.31083/j.jin2309169].

---

## Operational Marker Sets for Wet-Lab (multiplex protein imaging focus)

**Mouse — sc/snRNA-seq & spatial:**
- PVM/leptomeningeal BAM (core): Mrc1/CD206, Lyve1, Cd163, Pf4, F13a1, Ms4a7, Cd38, Siglec1/CD169, Folr2. MHC-II axis: H2-Aa/Cd74 (MHC-II-hi subset, more juxta-arterial/aging) vs MHC-II-lo (LYVE1-hi, perivascular).
- Microglia: P2ry12, Tmem119, Sall1, Hexb, Cx3cr1, Slc2a5, Adgrg1/Gpr56.
- Monocyte/monocyte-derived: Ly6c2, Ccr2, Plac8; (Mac387/S100A8-9 for infiltrating).
- SPP1 axis: Spp1 (PVM/fibroblast source); microglial receptors Itgav/Itgb1/Itgb5 + Tgfbr1/2.

**Human — snRNA-seq & spatial:**
- BAM/PVM: LYVE1, CD163, F13A1, MRC1/CD206, COLEC12, FOLR2, CD38, MS4A7, cMAF (MAF), SIGLEC1/CD169.
- Microglia: P2RY12, TMEM119, CX3CR1, ADGRG1, SLC2A5, C3, SORL1; DAM/activated: GPNMB, SPP1, ITGAX, CD74/HLA-DR, APOE, TREM2.
- Monocyte: CCR2, CD14, S100A8/9.
- Caution: CD163/MRC1 alone insufficient in diseased human cortex (BAM-like microglia); require microglia-exclusive marker (P2RY12/TMEM119) co-stain and vascular/perivascular localization (laminin/CD31/COL4) to disambiguate.

**Validated antibodies used in human brain IHC/multiplex (as reported in papers I read):**
- **SPP1/osteopontin:** De Schepper 2023 human AD frontal cortex & hippocampus IHC/IF used **anti-SPP1** (clone not stated for the human-reactive reagent in the excerpt; mouse-tissue reagent was R&D/Bio-Techne **AF808**, goat anti-SPP1 — AF808 is anti-mouse, verify human cross-reactivity before use), DAB + TSA-Cy3 amplification; co-stained with **CD206 (Bio-Rad MCA2235, clone MR5D3)** [PMID 36747024].
- **CD206:** Bio-Rad MCA2235 clone MR5D3 (De Schepper, mouse); Thermo Fisher NC9751189 (Taylor 2023, mouse) [PMID 36747024; 37649100].
- **CD163:** Thermo Fisher clone 10D6 and 50-198-4796; human FFPE IHC/IF (Brioschi human frontal cortex; Taylor) [PMID 42600613; 37649100].
- **LYVE1:** Abcam ab14917 (De Schepper, mouse) [PMID 36747024].
- **CD169/Siglec1:** Novus NB600-534; Thermo MA1-80164, PIPA5115898 (Taylor, mouse) [PMID 37649100].
- **F13A1 (human BAM IHC):** chromogenic IHC on human leptomeninges (Kearns; specific vendor/clone not given in the excerpt — confirm from their methods table) [PMID 37923721].
- **cMAF:** Abcam clone EPR16484 (human FFPE IHC/IF) [PMID 42600613].
- **MHC-II (human):** HLA-DP/DR/DQ Santa Cruz clone PdV5.2 (Brioschi, human IF) [PMID 42600613].
- **CODEX-CNS 32-plex (human FFPE, with autofluorescence/lipofuscin reduction):** includes CD163, TMEM119, IBA1, HLA-DR, CD14 among immune/vascular/neuropathology modules [Sanchez-Molina 2026, PMID 42151483] — the most directly applicable validated multiplex panel for human brain.

(Antibody clones/catalog numbers are transcribed from the methods of the papers read; the researcher should re-confirm each vendor/clone and human reactivity against the primary methods tables before purchase.)

---

## Verified Reference Table

| # | First author, Year | Journal | PMID | DOI |
|---|---|---|---|---|
| 1 | Goldmann, 2016 | Nat Immunol | 27135602 | 10.1038/ni.3423 |
| 2 | Utz, 2020 | Cell | 32259484 | 10.1016/j.cell.2020.03.021 |
| 3 | Masuda, 2022 | Nature | 35444273 | 10.1038/s41586-022-04596-2 |
| 4 | Masuda (correction), 2022 | Nature | 36131025 | 10.1038/s41586-022-05361-1 |
| 5 | Van Hove, 2019 | Nat Neurosci | 31061494 | 10.1038/s41593-019-0393-4 |
| 6 | Jordão, 2019 | Science | 30679343 | 10.1126/science.aat7554 |
| 7 | Mrdjen, 2018 | Immunity | 29426702 | 10.1016/j.immuni.2018.01.011 |
| 8 | Wu, 2021 | eLife | 34609281 | 10.7554/eLife.71879 |
| 9 | Bastos, 2025 | Immunity | 40311613 | 10.1016/j.immuni.2025.04.006 |
| 10 | Van Hove, 2025 | Immunity | 40315842 | 10.1016/j.immuni.2025.04.003 |
| 11 | Siret, 2022 | Nat Commun | 36450771 | 10.1038/s41467-022-35166-9 |
| 12 | Karam, 2022 | J Cereb Blood Flow Metab | 35751367 | 10.1177/0271678X221101643 |
| 13 | Kearns, 2023 | Nat Commun | 37923721 | 10.1038/s41467-023-42825-y |
| 14 | Yang, 2022 | Nature | 35165441 | 10.1038/s41586-021-04369-3 |
| 15 | Garcia, 2022 | Nature | 35158371 | 10.1038/s41586-022-04521-7 |
| 16 | Gabitto, 2024 | Nat Neurosci | 39402379 | 10.1038/s41593-024-01774-5 |
| 17 | Lee, 2026 | Nat Genet | 42581323 | 10.1038/s41588-026-02716-6 |
| 18 | Sanchez-Molina, 2026 | Nat Neurosci | 42151483 | 10.1038/s41593-026-02267-3 |
| 19 | Drieu, 2022 | Nature | 36352225 | 10.1038/s41586-022-05397-3 |
| 20 | Park, 2017 | Circ Res | 28515043 | 10.1161/CIRCRESAHA.117.311054 |
| 21 | Uekawa, 2023 | Mol Neurodegener | 37789345 | 10.1186/s13024-023-00660-1 |
| 22 | Faraco, 2016 | J Clin Invest | 27841763 | 10.1172/JCI86950 |
| 23 | Hawkes & McLaurin, 2009 | PNAS | 19164591 | 10.1073/pnas.0805453106 |
| 24 | Adler, 2026 (PREPRINT) | bioRxiv | 41676677 | 10.64898/2026.01.31.703045 |
| 25 | Barr, 2026 | Immunity | 43044601 | 10.1016/j.immuni.2026.10.014 |
| 26 | Barr, 2025 (PREPRINT) | bioRxiv | 41427288 | (preprint; see record) |
| 27 | Schonhoff, 2023 | Nat Commun | 37365181 | 10.1038/s41467-023-39060-w |
| 28 | Da Mesquita, 2021 | Nature | 33911285 | 10.1038/s41586-021-03489-0 |
| 29 | Brioschi, 2026 | Cell | 42600613 | 10.1016/j.cell.2026.07.043 |
| 30 | Silvin, 2022 | Immunity | 35931085 | 10.1016/j.immuni.2022.07.004 |
| 31 | Keren-Shaul, 2017 | Cell | 28602351 | 10.1016/j.cell.2017.05.018 |
| 32 | Sun N, 2023 | Cell | 37774678 | 10.1016/j.cell.2023.08.037 |
| 33 | Anfray, 2024 | Nat Neurosci | 39294490 | 10.1038/s41593-024-01757-6 |
| 34 | Zhong, 2024 | Alzheimers Dement | 39308178 | 10.1002/alz.14222 |
| 35 | Zhong, 2023 (PREPRINT) | bioRxiv | 37961542 | 10.1101/2023.11.04.565659 |
| 36 | Matsuo, 2017 | Dement Geriatr Cogn Disord | 29421784 | 10.1159/000486091 |
| 37 | Hu, 2025 | Nat Aging | 40931113 | 10.1038/s43587-025-00956-5 |
| 38 | Taylor, 2023 | Mol Neurodegener | 37649100 | 10.1186/s13024-023-00649-w |
| 39 | Taylor, 2024 | Mol Neurodegener | 39434125 | 10.1186/s13024-024-00758-0 |
| 40 | Bathini, 2026 | Mol Neurodegener | 42363270 | 10.1186/s13024-026-00965-x |
| 41 | Bathini, 2026 (PREPRINT) | bioRxiv | 41867862 | 10.64898/2026.03.04.709591 |
| 42 | Albertini, 2026 | Nat Neurosci | 41286448 | 10.1038/s41593-025-02125-8 |
| 43 | Castellani, 2023 | J Alzheimers Dis | 37125554 | 10.3233/JAD-221305 |
| 44 | Solopova, 2023 | Nat Commun | 38086820 | 10.1038/s41467-023-43933-5 |
| 45 | Foley, 2023 | Mol Neurodegener | 37858154 | 10.1186/s13024-023-00667-8 |
| 46 | Zhan, 2026 (review) | Mol Neurodegener | 42464289 | 10.1186/s13024-026-00972-y |
| 47 | Kim, 2021 | Immunity | 33333014 | 10.1016/j.immuni.2020.11.007 |
| 48 | Carneiro-Nascimento, 2026 | eLife | 42126091 | 10.7554/eLife.109888 |
| 49 | Lan, 2024 | EMBO J | 38580775 | 10.1038/s44318-024-00079-4 |
| 50 | Wang, 2026 | Cell | 42537647 | 10.1016/j.cell.2026.07.007 |
| 51 | Philippe, 2025 (PREPRINT) | bioRxiv | 41394664 | 10.1101/2025.11.23.690014 |
| 52 | Bhatta, 2026 | Cell Rep | 42599802 | 10.1016/j.celrep.2026.117859 |
| 53 | De Schepper, 2023 | Nat Neurosci | 36747024 | 10.1038/s41593-023-01257-z |
| 54 | Lopes, 2024 | Alzheimers Dement | 37727065 | 10.1002/alz.13474 |
| 55 | Palma, 2026 | Glia | 42011986 | 10.1002/glia.70163 |
| 56 | Comi, 2010 | J Alzheimers Dis | 20308780 | 10.3233/JAD-2010-1309 |
| 57 | Yim, 2022 (review) | Immunol Rev | 35451082 | 10.1111/imr.13081 |
| 58 | Sugiyama, 2019 | Brain Res | 30790559 | 10.1016/j.brainres.2019.02.021 |
| 59 | Grand Moursel, 2019 | Brain Pathol | 30868685 | 10.1111/bpa.12721 |
| 60 | Ersözlü, 2026 | Neurobiol Aging | 42033997 | 10.1016/j.neurobiolaging.2026.04.004 |
| 61 | Ersözlü, 2025 (PREPRINT) | medRxiv | 40950503 | 10.1101/2025.09.03.25334994 |
| 62 | Lai, 2021 | Brain Res | 33582120 | 10.1016/j.brainres.2021.147369 |
| 63 | Rentsendorj, 2018 | Brain Behav Immun | 28860067 | 10.1016/j.bbi.2017.08.019 |
| 64 | Huang, 2026 (review) | J Int Med Res | 42684942 | 10.1177/03000605261476190 |
| 65 | Li, 2024 (review) | J Integr Neurosci | 39344228 | 10.31083/j.jin2309169 |
| 66 | Sun R, 2024 (review) | J Neuroinflammation | 38481312 | 10.1186/s12974-024-03059-x |
| 67 | Zheng, 2025 (review) | Exp Neurol | 39461707 | 10.1016/j.expneurol.2024.115021 |
| 68 | Da Mesquita, 2024 (review) | Trends Immunol | 38632001 | 10.1016/j.it.2024.03.007 |
| 69 | Norton, 2026 (ABSTRACT) | Alzheimers Dement | 43136970 | 10.1002/alz71965_008679 |
| 70 | Taga, 2026 (ABSTRACT) | Alzheimers Dement | 43136282 | 10.1002/alz71965_001020 |

Conference abstracts (#69, #70) and preprints (#24, #26, #35, #41, #51, #61) are flagged as not peer-reviewed; weight accordingly.

---

## UNVERIFIED / Could Not Confirm

- **Full SPP1 integrin receptor panel in AD brain BAMs.** The complete list αvβ1/αvβ3/αvβ5, α4β1, α9β1, α8β1, α5β1 is established general OPN receptor biology [Yim 2022, PMID 35451082], but I could **not** verify a primary paper showing each of these specific integrins as the receptor for *BAM/PVM-derived SPP1 in AD brain*. De Schepper verified only microglial αv-integrins (Itgav/Itgb1/Itgb5) + TGFBR and (general) CD44 [PMID 36747024]. Treat the broader receptor list as candidate, not demonstrated in this context.
- **Mrc1-CreERT2 specificity details.** Mrc1^Cre^ was used to delete PVMs [Van Hove 2025, PMID 40315842]; a dedicated primary study quantifying Mrc1-CreERT2 off-target labeling in brain was not separately retrieved/verified here.
- **Human SPP1-reactive antibody clone in De Schepper.** The excerpt confirmed anti-SPP1 IHC on human tissue but the specific human-validated clone/catalog was not explicit (mouse reagent = Bio-Techne AF808). Re-check their key resources table.
- **Dedicated human AD CAA Xenium/MERFISH PVM paper (peer-reviewed).** Only a conference abstract [Taga 2026, PMID 43136282] and a general human cerebrovascular spatial atlas [Wang 2026, PMID 42537647] were verified; a peer-reviewed spatial-transcriptomics study focused specifically on PVMs in human CAA was not confirmed.
- **"Pf4-Cre specificity" primary quantitation in brain.** Pf4(Cxcl4)-Cre labels megakaryocytes/platelets [Lan 2024, PMID 38580775] and is used for meningeal macrophages [Carneiro-Nascimento 2026, PMID 42126091]; a brain-specific specificity-validation primary paper was not separately verified.
- Siret, Karam, and several reviews are cited from abstracts/partial full text; their headline claims were confirmed but not every sub-claim was read in full text.
