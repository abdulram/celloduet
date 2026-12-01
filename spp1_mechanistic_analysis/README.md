# SPP1-dependent microglial signaling, lipid metabolism and amyloid pathology

> Analysis brief from the PI's lab (written by the user, 2026-12-01). Read `CONTEXT.md` in this folder first: it records the verified study design, where the data are, what earlier analyses found, and environment limits.

## 1. Project background
We have a bulk RNA-seq dataset comparing microglia from Spp1-targeted treatment and non-targeting control (NTC) treatment groups.
Our motivating pathological observation is that Spp1 silencing reduced diffuse amyloid deposition without an apparent corresponding reduction in compact amyloid.
The objective is to identify molecular mechanisms that could explain this phenotype, with particular emphasis on:

* Intracellular and extracellular SPP1 signaling.
* Lipid metabolism and lipid-mediated signaling.
* Microglial phagocytosis and substrate recognition.
* Endosomal and lysosomal trafficking.
* Amyloid degradation, aggregation, deposition and clearance.
* Changes in microglial functional states.
* Potentially novel connections between established SPP1 interactions and AD-associated pathways.

This is a hypothesis-driven discovery analysis, not simply a conventional differential expression and pathway enrichment exercise.
Do not assume that Spp1 silencing necessarily increases amyloid clearance. Reduced diffuse amyloid could also result from reduced production, reduced seeding, altered plaque remodeling or changes in extracellular Aβ turnover.

## 2. Biological framework
SPP1, also called osteopontin (OPN), exists in secreted and intracellular forms with distinct biological functions.

### Extracellular SPP1 (sOPN)
Established or reported receptor interactions include:

* Integrins: αVβ3, αVβ5, αVβ1, α5β1, α4β1, α4β7 and α9β1.
* CD44, including context-dependent splice variants.
* Extracellular matrix components.

Relevant downstream pathways include:

* FAK/PYK2/Src.
* PI3K/AKT/mTOR.
* ERK, JNK and p38 MAPK.
* Rac1, RhoA and CDC42.
* NF-κB.
* Cell adhesion, migration and cytoskeletal remodeling.
* Matrix remodeling and extracellular proteolysis.

SPP1 activity is influenced by thrombin and MMP cleavage, phosphorylation and other post-translational modifications.

### Intracellular SPP1 (iOPN)
Reported intracellular protein associations or signaling complexes include:

* MyD88.
* IRAK1.
* TRAF2.
* TRAF3.
* SYK.
* TLR2–CLEC7A–mannose receptor signaling complexes.
* PI3K regulatory subunit p85α.
* Vimentin.
* BCL6.
* HIF2α.
* p53-associated nuclear signaling.

Many of these interactions were established outside the CNS. Their relevance to AD microglia must be investigated rather than assumed.
Distinguish direct physical interactions, receptor-mediated signaling, downstream transcriptional responses and speculative mechanistic connections throughout the analysis.

## 3. Initial dataset assessment
Before conducting biological analyses:

1. Inspect all existing data, scripts, metadata, annotations and previous analysis outputs.
2. Determine species, experimental model, biological replicates, treatment identity, intervention duration, age, sex, batch and sample preparation.
3. Establish whether the Spp1 treatment represents silencing, knockout, recombinant protein treatment or another intervention. The working assumption is silencing, but verify this from metadata.
4. Determine whether the available expression data are raw counts, normalized counts or differential expression results.
5. Verify gene identifiers and annotation versions.
6. Assess sample-level quality, sequencing depth, sample relationships and potential confounders.
7. Examine microglial identity and potential contamination by other cell populations.
8. Evaluate Spp1 expression and knockdown efficiency, if applicable.
9. Check whether treatment and batch are confounded.
10. Document missing information and analytical limitations.

Do not invent missing metadata or silently exclude samples.
Preserve all existing source files. Write new results to a separate analysis directory.

## 4. Differential expression analysis
Define the principal contrast as:
Spp1-targeted treatment versus NTC.
Positive log2 fold changes must consistently represent higher expression in the Spp1-targeted group.
If raw counts and metadata are available, use an appropriate count-based differential expression method such as DESeq2 or edgeR.
Include relevant covariates only when supported by the experimental design and available degrees of freedom.
Use biological replicates as the unit of inference.
Generate:

* PCA and sample correlation plots.
* Sample-level quality assessments.
* MA and volcano plots.
* Complete differential expression results.
* Normalized expression heatmaps.
* Upregulated and downregulated gene lists.
* Ranked gene lists using signed statistical test statistics.
* Effect sizes, uncertainty estimates and adjusted p-values.

Use FDR < 0.05 as the primary gene-level significance threshold, but retain all tested genes for ranked enrichment and hypothesis-driven analyses.
Avoid restricting biological interpretation to individually significant genes.

## 5. Core mechanistic hypotheses
Gene lists below use human-style uppercase symbols for readability. Convert them to the correct species-specific identifiers. Treat these lists as seed modules to be expanded using curated pathway databases and primary literature.

### H1. SPP1 regulates receptor coupling through SYK-dependent signaling
**Hypothesis.** SPP1 silencing reorganizes intracellular immune receptor signaling or extracellular integrin signaling, altering the microglial response to amyloid.
Intracellular SPP1 associates with SYK-containing immune complexes. Extracellular SPP1 activates integrin-associated pathways. These pathways could converge with TREM2 and CLEC7A signaling.
Do not assume direct SPP1–TREM2 binding or direct competition for SYK.

**Pathways to investigate**
* TREM2–TYROBP–SYK.
* CLEC7A–SYK–CARD9.
* Integrin–FAK–Src signaling.
* ITAM-dependent signaling.
* PI3K–AKT signaling.
* PLCG2-dependent calcium signaling.
* Inhibitory receptor signaling and phosphatases.

**Candidate genes:** TREM2, TYROBP, SYK, CLEC7A, CARD9, BCL10, MALT1, FCER1G, LYN, HCK, FYN, SRC, PTK2, PTK2B, PLCG2, PIK3CA, PIK3CB, PIK3CD, PIK3CG, PIK3R1, PIK3R2, PIK3R5, INPP5D, PTPN6, PTPN11, SHIP2/INPPL1.

**Supporting transcriptomic evidence**
* Coordinated alteration of receptor signaling modules.
* Changes in TREM2-dependent transcriptional programs.
* Differential regulation of activating and inhibitory signaling components.
* Agreement between receptor-associated modules and downstream phagocytic or metabolic pathways.

**Alternative interpretation:** changes may reflect altered proportions of microglial states rather than direct regulation of receptor signaling.

**Experimental validation:** pSYK, pAKT, receptor-specific stimulation, co-immunoprecipitation, proximity ligation and phosphoproteomics.

### H2. SPP1 regulates phosphoinositide-dependent endolysosomal trafficking
**Hypothesis.** SPP1 silencing alters membrane signaling and endosomal routing, improving productive Aβ processing or receptor recycling independently of initial uptake.
Potential mechanisms involve PI3K-dependent phosphoinositide metabolism, INPP5D/SHIP1, endosomal maturation and noncanonical LC3 lipidation.

**Pathways to investigate**
* Phosphoinositide metabolism.
* Early-to-late endosome maturation.
* Endosomal recycling.
* Retromer and ESCRT trafficking.
* Lysosomal acidification.
* Lysosomal proteolysis.
* Canonical autophagy.
* LC3-associated phagocytosis.
* LC3-associated endocytosis (LANDO).
* Lysosomal lipid processing.

**Candidate genes:** PIK3C3, PIK3R4, PIKFYVE, FIG4, VAC14, INPP5D, PTEN, MTM1, MTMR2, SYNJ1, RAB5A, RAB7A, RAB11A, EEA1, VPS35, VPS26A, VPS29, VPS39, VPS41, HGS, TSG101, CHMP4B, LAMP1, LAMP2, CTSB, CTSD, CTSL, CTSS, ATP6V1A, ATP6V0D1, ATP6V1H, TFEB, TFE3, MCOLN1, ATG5, ATG7, ATG16L1, RUBCN, BECN1, MAP1LC3B, SQSTM1, ULK1, RB1CC1, NPC1, NPC2, LIPA, GRN.

**Supporting transcriptomic evidence**
* Coordinated changes in lysosomal and trafficking machinery.
* Increased expression of degradative machinery following silencing.
* Changes in receptor recycling without corresponding changes in initial uptake programs.
* Altered TFEB/TFE3 target signatures.
* Differential regulation of canonical versus noncanonical autophagy modules.

**Important distinction:** analyze engulfment, trafficking, degradation and recycling as separate gene modules. They are not interchangeable biological processes.

**Experimental validation:** Aβ pulse-chase degradation assays, lysosomal pH, cathepsin activity, autophagic flux, receptor recycling and targeted phosphoinositide measurements.

### H3. SPP1 regulates microglial lipid metabolic remodeling
**Hypothesis.** SPP1 silencing changes lipid synthesis, storage, trafficking or oxidation, altering the capacity of microglia to process amyloid.
Potential signaling routes include integrin–PI3K–AKT–mTOR, SYK-dependent signaling and downstream SREBP, LXR, PPAR and TFEB programs.
These metabolic branches should be analyzed separately rather than collapsed into one general lipid metabolism score.

* **H3a. Cholesterol biosynthesis:** SREBF2, HMGCR, HMGCS1, MVK, PMVK, MVD, FDFT1, SQLE, LSS, DHCR7, DHCR24, SC5D, MSMO1, INSIG1, INSIG2, SCAP.
* **H3b. Cholesterol uptake, storage and efflux:** APOE, ABCA1, ABCG1, LDLR, LRP1, LPL, VLDLR, SCARB1, SOAT1, NCEH1, LIPE, NR1H3, NR1H2, RXRA.
* **H3c. Fatty-acid synthesis and triglyceride storage:** SREBF1, ACACA, ACACB, FASN, ACLY, ACSS2, SCD, SCD1, ELOVL5, ELOVL6, ACSL1, ACSL3, DGAT1, DGAT2, GPAM, AGPAT2, LPIN1, PLIN2, PLIN3, CIDEC, PNPLA2, ABHD5.
* **H3d. Phospholipid metabolism and remodeling:** CHKA, PCYT1A, PCYT2, CHPT1, CEPT1, LPCAT1, LPCAT2, LPCAT3, LPCAT4, PLA2G4A, PLA2G6, PLD1, PLD2, PTDSS1, PTDSS2, PISD, MBOAT7, LPIN1.
* **H3e. Sphingolipid and ganglioside metabolism:** SPTLC1, SPTLC2, CERS2, CERS5, CERS6, DEGS1, SMPD1, SMPD3, ASAH1, GBA1, UGCG, GALC, B4GALNT1, ST3GAL5, ST8SIA1.
* **H3f. Lysosomal lipid processing and lipophagy:** LIPA, NPC1, NPC2, GRN, PSAP, SMPD1, GBA1, ASAH1, TFEB, MCOLN1, ATG5, ATG7, LAMP2. Include BMP/LBPA-associated lysosomal lipid metabolism, but do not infer BMP abundance directly from RNA expression.
* **H3g. Fatty-acid oxidation and lipid utilization:** PPARA, PPARD, PPARG, PPARGC1A, CPT1A, CPT2, ACADM, ACADVL, HADHA, HADHB, ACOX1, ACOT family genes.
* **H3h. Lipid peroxidation and ferroptosis-associated metabolism:** GPX4, ACSL4, LPCAT3, SLC7A11, ALOX5, ALOX15, FTH1, FTL, HMOX1, NFE2L2, AIFM2.

**Supporting transcriptomic evidence.** Identify coherent metabolic changes, including:
* Synthesis versus storage.
* Storage versus mobilization.
* Intracellular retention versus efflux.
* Fatty-acid synthesis versus oxidation.
* Lipid accumulation versus lysosomal processing.
* Changes in specific lipid classes rather than generic lipid metabolism.

Evaluate whether altered lipid pathways are associated with changes in endolysosomal and phagocytic programs.

**Experimental validation:** targeted lipidomics, isotope tracing, cholesterol efflux, lipid droplet imaging, APOE lipidation, lysosome-enriched lipidomics and lipid pathway perturbations.

### H4. SPP1 regulates phagocytic substrate selection and plaque architecture
**Hypothesis.** SPP1 silencing alters the substrates recognized and processed by microglia or changes microglial interactions with amyloid plaques.
This may explain reduced diffuse amyloid without corresponding changes in compact deposits.
Potential mechanisms include integrin-dependent signaling, phosphatidylserine recognition, complement-mediated engulfment and TAM receptor activity.
One exploratory possibility is that SPP1 alters αVβ3/αVβ5-dependent signaling used by MFG-E8-mediated recognition of phosphatidylserine-containing substrates.
Treat direct competition between SPP1 and MFG-E8 as an untested hypothesis.

**Pathways to investigate**
* Integrin and focal adhesion signaling.
* CD44 signaling.
* Actin cytoskeleton dynamics.
* Phagocytic cup formation.
* Efferocytosis.
* Phosphatidylserine recognition.
* TAM receptor signaling.
* Complement-mediated phagocytosis.
* Synaptic engulfment.
* Plaque-associated microglial barrier formation.
* Cell migration and chemotaxis.

**Candidate genes:** ITGAV, ITGB1, ITGB3, ITGB5, ITGA4, ITGA5, ITGA9, ITGB7, CD44, PTK2, PTK2B, SRC, VCL, TLN1, PXN, FERMT3, RAC1, RAC2, RHOA, CDC42, ROCK1, ROCK2, DOCK1, DOCK2, ELMO1, ABI3, WAS, WASF2, ARPC1B, CORO1A, CD2AP, VIM, EZR, MSN, RDX, MFGE8, GAS6, PROS1, AXL, MERTK, TYRO3, HAVCR2, TIMD4, TREM2, ITGAM, ITGB2, C1QA, C1QB, C1QC, C3, C3AR1, CR1, P2RY12, CX3CR1.

**Supporting transcriptomic evidence**
* Differential regulation of distinct substrate-recognition pathways.
* Divergent changes in complement-mediated versus TAM-mediated engulfment.
* Changes in cytoskeletal organization and plaque engagement signatures.
* Changes in phagocytic receptor expression associated with altered lipid handling.

General phagocytosis enrichment cannot identify which substrates are preferentially engulfed.

**Experimental validation:** compare Aβ, synaptosome, myelin and apoptotic-cell uptake. Quantify plaque coverage, diffuse-to-core ratio and peri-plaque dystrophic neurites. Test SPP1 and MFG-E8 signaling through shared integrin receptors.

### H5. SPP1 regulates inflammatory amyloid seeding through TLR and inflammasome pathways
**Hypothesis.** SPP1 silencing alters innate immune signaling and extracellular release of aggregation-promoting material, reducing the formation of diffuse amyloid deposits without removing existing mature plaques.
Intracellular SPP1 associations with MyD88, IRAK1 and TRAF2 provide a proximal signaling rationale.
The relationship between SPP1 and inflammatory signaling can be inhibitory or stimulatory depending on cellular context.

**Pathways to investigate**
* TLR2/TLR4 signaling.
* TLR7/TLR9 signaling.
* MyD88–IRAK–TRAF signaling.
* CD40 signaling.
* NF-κB.
* MAPK signaling.
* NLRP3 inflammasome.
* Pyroptosis.
* TNF and interleukin signaling.
* Extracellular ASC-dependent amyloid seeding.

**Candidate genes:** TLR2, TLR4, TLR7, TLR9, MYD88, TIRAP, TICAM1, IRAK1, IRAK2, IRAK4, TRAF2, TRAF6, CD40, MAP3K7, CHUK, IKBKB, NFKB1, RELA, NFKBIA, TNFAIP3, MAPK14, MAPK8, MAPK1, MAPK3, NLRP3, PYCARD, CASP1, GSDMD, IL1B, IL18, IL6, TNF, IL10, IL27, P2RX7, NEK7.

**Supporting transcriptomic evidence**
* Reduced inflammasome priming signatures.
* Reduced inflammatory transcription factor activity.
* Changes in cytokine and stress-response programs.
* Concordant changes in lipid-associated inflammasome activation pathways.

Inflammasome assembly, ASC speck release and caspase cleavage cannot be established from transcription alone.

**Experimental validation:** extracellular ASC specks, mature IL-1β, cleaved caspase-1, GSDMD cleavage and conditioned-media Aβ seeding assays.

### H6. Intracellular SPP1 regulates interferon-dependent sterol metabolism
**Hypothesis.** SPP1 silencing alters TRAF3–IRF3/IRF7 signaling and downstream type I interferon responses, modifying cholesterol and oxysterol metabolism.
A candidate pathway is:
iOPN → TRAF3/IRF3/IRF7 → IFNAR/JAK/STAT → CH25H → 25-hydroxycholesterol.
This complete signaling chain has not been established in AD microglia.
Changes in interferon signaling could also influence amyloid production through IFITM3-associated mechanisms in relevant cell types.

**Pathways to investigate**
* TRAF3-associated innate immunity.
* Type I interferon production.
* IFNAR signaling.
* JAK/STAT signaling.
* cGAS–STING signaling as an alternative source of interferon responses.
* CH25H and oxysterol metabolism.
* SREBP2 regulation.
* Interferon-dependent amyloid production and synaptic pathology.

**Candidate genes:** TRAF3, TBK1, IKBKE, IRF3, IRF7, IRF9, IFNB1, IFNAR1, IFNAR2, JAK1, TYK2, STAT1, STAT2, ISG15, IFIT1, IFIT2, IFIT3, IFITM3, MX1, OAS family genes, USP18, RSAD2, MB21D1, TMEM173, CH25H, CYP7B1, HSD3B7, CYP27A1, NR1H3, NR1H2, SREBF2.

**Supporting transcriptomic evidence**
* Coordinated interferon-stimulated gene expression.
* Altered inferred STAT1/STAT2 or IRF activity.
* Concordant changes in CH25H and cholesterol biosynthesis.
* Association between interferon and lipid modules.

Do not infer actual oxysterol concentrations from CH25H expression alone.

**Experimental validation:** pSTAT1, interferon secretion, CH25H protein, targeted 25-hydroxycholesterol measurements and IFNAR or CH25H perturbation.

### H7. Extracellular SPP1 regulates matrix remodeling and extracellular Aβ turnover
**Hypothesis.** SPP1 silencing alters extracellular matrix organization, protease expression or extracellular lipid-associated processes, reducing Aβ retention or increasing extracellular clearance.
This mechanism could preferentially affect accessible or diffuse Aβ.

**Pathways to investigate**
* CD44–hyaluronan signaling.
* Extracellular matrix remodeling.
* Matrix metalloproteinases.
* Extracellular Aβ proteolysis.
* Plasminogen activation.
* Lipoprotein uptake and secretion.
* Extracellular vesicle biogenesis.
* Perivascular clearance-associated pathways.

**Candidate genes:** CD44, HAS1, HAS2, HAS3, HYAL1, HYAL2, TMEM2, MMP2, MMP3, MMP9, MMP12, MMP14, TIMP1, TIMP2, ADAM10, ADAM17, MME, IDE, ECE1, ECE2, PLAT, PLAU, PLAUR, SERPINE1, CTSB, CTSD, APOE, ABCA1, LRP1, SDC1, SDC4, SDCBP, SMPD3, RAB27A, RAB27B, PDCD6IP, TSG101.

**Supporting transcriptomic evidence**
* Coordinated extracellular protease and inhibitor changes.
* Altered extracellular matrix-remodeling modules.
* Changes in APOE/lipoprotein-associated pathways.
* Changes in extracellular vesicle-related transcription.

Microglial RNA-seq cannot directly measure glymphatic transport, perivascular flow or astrocytic Aβ degradation.

**Experimental validation:** conditioned-media Aβ degradation, protease activity, extracellular lipid particle characterization, extracellular vesicle analysis and full-length versus cleaved SPP1 measurements.

### H8. SPP1 regulates mitochondrial fitness, hypoxia and oxidative lipid damage
**Hypothesis.** SPP1 silencing alters microglial energetic capacity, mitochondrial function or oxidative stress, allowing more efficient handling of phagocytic cargo and reducing lipid-associated dysfunction.
Potential upstream pathways include HIF signaling, AKT/mTOR, AMPK and inflammatory metabolic reprogramming.
The reported iOPN–HIF2α interaction is established in other cellular contexts and should be treated as exploratory in microglia.

**Pathways to investigate**
* Glycolysis.
* TCA cycle.
* Oxidative phosphorylation.
* Mitochondrial fatty-acid oxidation.
* HIF1α and HIF2α separately.
* AMPK and mTOR signaling.
* Mitophagy.
* Reactive oxygen species generation.
* NRF2 antioxidant responses.
* Lipid peroxidation and ferroptosis-associated pathways.

**Candidate genes:** HIF1A, EPAS1, EGLN1, EGLN3, SLC2A1, HK2, PFKFB3, PKM, LDHA, PDK1, PDHA1, CS, IDH2, SDHA, NDUF family genes, ATP5 family genes, PRKAA1, PRKAA2, MTOR, RPTOR, RICTOR, TSC1, TSC2, RHEB, PPARGC1A, CPT1A, PINK1, PRKN, BNIP3, BNIP3L, CYBB, NCF1, NCF2, NFE2L2, KEAP1, HMOX1, NQO1, SOD2, GPX4, ACSL4.

**Supporting transcriptomic evidence**
* Coherent differences in glycolytic and mitochondrial programs.
* Changes in fatty-acid oxidation and energetic adaptation.
* Reduced oxidative lipid damage-associated signatures.
* Concordance with lysosomal and lipid metabolic modules.

**Experimental validation:** mitochondrial respiration, glycolytic flux, ATP, mitochondrial membrane potential, lipid peroxidation and isotope-based metabolic tracing.

### H9. Alternative intracellular SPP1 interactions and signaling pathways
**Hypothesis.** Additional intracellular SPP1 interactions may influence transcriptional regulation, cytoskeletal organization, proteostasis or cell stress, revealing mechanisms not captured by the primary hypotheses.
This is an exploratory analysis.

**Investigate**
* BCL6-associated transcriptional regulation.
* p53 signaling and cellular senescence.
* Vimentin and intermediate filament organization.
* Ubiquitin–proteasome pathways.
* SUMOylation.
* Caspase signaling.
* TGF-β/SMAD.
* NOTCH.
* Wnt/β-catenin.
* YAP/TAZ mechanotransduction.
* JAK/STAT pathways not captured in H6.

**Candidate genes:** BCL6, TP53, CDKN1A, CDKN2A, MDM2, VIM, UCHL1, UBE2I, SUMO1, SUMO2, SUMO3, SENP1, SENP2, NEDD4, TRIM family genes, CASP3, CASP9, TGFB1, TGFBR1, TGFBR2, SMAD2, SMAD3, SMAD4, SMAD7, NOTCH1, NOTCH2, HES1, HEY1, CTNNB1, GSK3B, YAP1, WWTR1, TEAD family genes.

Distinguish documented SPP1 interactions from more remote downstream signaling connections.
Do not prioritize these pathways solely because SPP1 has been associated with them in cancer or fibrosis studies.

## 6. Alternative explanations for reduced diffuse amyloid
Conduct dedicated analyses that distinguish the following biological models.

* **Model A: Enhanced amyloid uptake.** Look for changes in recognition receptors, engulfment machinery and actin dynamics.
* **Model B: Enhanced post-uptake degradation.** Look for lysosomal proteolysis, acidification, endosomal maturation and cargo-processing programs.
* **Model C: Altered plaque compaction or barrier function.** Look for changes in TREM2, SYK, TAM receptors, migration, adhesion and cytoskeletal organization.
* **Model D: Reduced amyloid nucleation or aggregation.** Look for changes in inflammasome activity, extracellular ASC-associated pathways, extracellular matrix components, APOE and lipid particle metabolism.
* **Model E: Reduced amyloid production.** Investigate APP, BACE1, BACE2, ADAM10, PSEN1, PSEN2, NCSTN, APH1A, APH1B, PSENEN, IFITM3 and APP trafficking-related genes. Recognize that neuronal Aβ production cannot be adequately evaluated using microglial RNA-seq alone.
* **Model F: Improved extracellular amyloid clearance.** Look for extracellular proteases, transport receptors and lipid particle-associated pathways.
* **Model G: Altered phagocytic substrate preference.** Investigate whether complement, synaptic engulfment, efferocytosis, myelin uptake and amyloid-associated programs change in different directions.

Do not collapse these models into a single conclusion about amyloid clearance.

## 7. Pathway analysis strategy
Perform complementary unbiased and hypothesis-driven analyses.

### 7.1 Unbiased enrichment
Use suitable versions of:

* GO Biological Process, Molecular Function and Cellular Component.
* Reactome.
* KEGG.
* MSigDB Hallmark.
* WikiPathways, where relevant.

Conduct ranked gene set enrichment as the primary approach.
Perform overrepresentation analysis of upregulated and downregulated genes separately as a secondary analysis.
Use the expressed and tested genes as the enrichment background where appropriate.
Report:

* Pathway name and database.
* Normalized enrichment score or appropriate effect statistic.
* Nominal p-value and FDR.
* Gene set size and coverage.
* Leading-edge genes.
* Direction of enrichment.
* Relevant biological interpretation.

### 7.2 Custom hypothesis-driven gene sets
Generate separate gene sets for each hypothesis and subhypothesis.
Do not combine entire signaling cascades into excessively broad modules.
Each custom gene set should contain:

* Hypothesis ID.
* Module name.
* Gene symbols.
* Species and identifier mapping.
* Biological rationale.
* Source database or primary reference.
* Evidence classification.
* Expected direction if justified.

Evidence classifications:

* A: Established SPP1 interaction or receptor.
* B: Established downstream SPP1 pathway in a defined biological context.
* C: Established AD-associated pathway with an indirect SPP1 connection.
* D: Exploratory mechanistic hypothesis.

Freeze the initial hypothesis gene sets before inspecting enrichment results. Clearly label any modules developed after observing the data.
Test these modules using ranked enrichment and, where sample numbers permit, sample-level scoring.
Use methods such as CAMERA, ROAST, fgsea, GSVA or related approaches as appropriate for the data and experimental design.
Correct for multiple testing across the hypothesis family.
Consider gene-set overlap and inter-gene correlation when interpreting significance.

### 7.3 Pathway directionality
Do not equate upregulation of pathway components with activation of the pathway.
Separate:

* Activating components.
* Inhibitory components.
* Transcriptional targets.
* Feedback regulators.
* Structural or trafficking components.

Where appropriate, use validated pathway-response footprints or transcription factor regulons.
For example, increased MTOR expression does not demonstrate mTORC1 activation.

### 7.4 Proximal signaling analysis
Create a dedicated expression panel for reported SPP1 receptors and intracellular partners.
Include:
ITGAV, ITGB1, ITGB3, ITGB5, ITGA4, ITGA5, ITGA9, ITGB7, CD44, MYD88, IRAK1, TRAF2, TRAF3, SYK, PIK3R1, VIM, BCL6, EPAS1 and TP53.
For each partner, report:

* Baseline expression.
* Expression across individual samples.
* Log2 fold change.
* Adjusted p-value.
* Associated downstream pathway changes.
* Whether the interaction was established in microglia or another cell type.

Lack of differential expression in a proximal partner is not evidence against regulation of its protein activity.

## 8. Microglial state analysis
Investigate whether treatment induces a broad microglial state transition or selectively modifies functional pathways.
Analyze published signatures representing:

* Homeostatic microglia.
* Disease-associated microglia (DAM).
* TREM2-dependent and independent DAM programs.
* MGnD.
* Lipid-droplet-accumulating microglia.
* ACSL1-positive lipid-associated microglia.
* Interferon-responsive microglia.
* Plaque-associated microglia.
* Proliferative microglia.
* Phagocytic microglia.
* Stress-associated microglia.
* Border-associated macrophages.

Include representative homeostatic genes:
P2RY12, TMEM119, SALL1, CX3CR1, HEXB and GPR34.
Include representative disease-associated genes:
APOE, TREM2, LPL, CST7, CLEC7A, ITGAX, AXL, CD9, GPNMB and SPP1.
Inspect potential contamination or altered admixture using neuronal, astrocytic, oligodendrocytic, endothelial and peripheral myeloid marker panels.
Remove SPP1 itself from relevant state signatures in a sensitivity analysis to prevent the targeted gene from artificially driving enrichment.
Where possible, determine whether treatment selectively uncouples lipid, interferon, inflammatory and phagocytic components of DAM-like programs.
Bulk RNA-seq cannot establish distinct cellular populations or prove changes in microglial subpopulation abundance.

## 9. Transcription factor and signaling activity inference
Where supported by the dataset, infer transcription factor activity using suitable regulon-based tools such as decoupleR and CollecTRI or DoRothEA.
Prioritize:

* NF-κB/RELA.
* STAT1, STAT2, STAT3.
* IRF3, IRF7, IRF8.
* SPI1/PU.1.
* SREBF1, SREBF2.
* LXR/NR1H3.
* PPAR family members.
* TFEB and TFE3.
* HIF1A and EPAS1.
* NFE2L2/NRF2.
* BCL6.
* TP53.
* SMAD family members.
* AP-1.
* CEBP family members.
* MITF.

Use pathway-footprint approaches where validated.
Treat inferred transcription factor and pathway activities as indirect evidence, not biochemical measurements.

## 10. Network and integrative analysis
Construct an integrated mechanistic network connecting:
SPP1 → proximal molecular partner → signaling pathway → transcriptional response → cellular function → potential amyloid phenotype.
For each connection, identify:

* Whether the interaction is documented or hypothetical.
* Whether the evidence comes from AD, another CNS disease or a peripheral disease context.
* Whether the RNA-seq data support the downstream transcriptional response.
* Whether the mechanistic direction is established.
* Which experiments could establish causality.

Identify shared leading-edge genes driving enrichment across multiple hypotheses.
Identify independent versus redundant pathways.
If sample size is sufficient, investigate associations between lipid, phagocytic, lysosomal and inflammatory module scores.
Do not interpret correlations driven solely by treatment-group separation as evidence of pathway mediation.
Use within-group relationships or appropriate covariate-adjusted analyses where feasible.
Avoid unstable coexpression network analysis in small cohorts.
If matched lipidomics or histological measurements become available, integrate them at the biological-replicate level.
Do not infer sample-level relationships using unmatched group averages.

## 11. Literature-guided signature analysis
Compare the dataset against published AD-related transcriptional signatures wherever accessible.
Prioritize actual supplementary gene tables or public datasets rather than reconstructing signatures from a few marker genes.
Potential reference studies:

1. Lin et al., International Immunology, 2023. Osteopontin biochemistry and intracellular versus extracellular signaling. DOI: 10.1093/intimm/dxac060.
2. Qiu et al., PNAS, 2023. Osteopontin-producing CD11c-positive microglia in AD. DOI: 10.1073/pnas.2218915120.
3. De Schepper et al., Nature Neuroscience, 2023. Perivascular SPP1-dependent microglial phagocytic states. DOI: 10.1038/s41593-023-01257-z.
4. Wang et al., Cell, 2022. TREM2-dependent and SYK-dependent microglial responses to amyloid.
5. Huang et al., Nature Immunology, 2021. TAM receptor-mediated amyloid engulfment and plaque organization. DOI: 10.1038/s41590-021-00913-5.
6. Nugent et al., Neuron, 2020. TREM2-dependent cholesterol metabolism following chronic phagocytic challenge. DOI: 10.1016/j.neuron.2019.12.007.
7. Haney et al., Nature, 2024. APOE4-associated lipid droplets in AD microglia. DOI: 10.1038/s41586-024-07185-7.
8. Ulland et al., Cell, 2017. TREM2-dependent microglial metabolic fitness.
9. Marschallinger et al., Nature Neuroscience, 2020. Lipid-droplet-accumulating microglia. DOI: 10.1038/s41593-019-0566-1.
10. Heckmann et al., Cell, 2019. LC3-associated endocytosis and amyloid clearance.
11. Venegas et al., Nature, 2017. Microglial ASC specks and amyloid cross-seeding. DOI: 10.1038/nature25158.
12. Heneka et al., Nature, 2013. NLRP3 inflammasome activation in AD. DOI: 10.1038/nature11729.
13. Roy et al., Immunity, 2022. Type I interferon signaling in amyloid-associated pathology.
14. INPP5D regulates inflammasome activation in human microglia, Nature Communications, 2023. PMID: 38016942.
15. Drieu et al., Nature, 2022. Border macrophages and CSF flow dynamics. DOI: 10.1038/s41586-022-05397-3.
16. Condello et al., Nature Communications, 2015. Microglial plaque barriers and protofibrillar Aβ42 hotspots. DOI: 10.1038/ncomms7176.
17. Yuan et al., Neuron, 2016. TREM2-dependent plaque compaction and microglial barrier function.
18. Human microglial mechanisms associated with amyloid clearance following AD immunotherapy, Nature Medicine, 2025. DOI: 10.1038/s41591-025-03574-1.
19. Microglia-specific regulation of lipid metabolism following depletion in 5xFAD mice, Nature Communications, 2025. DOI: 10.1038/s41467-025-64161-z.

Verify bibliographic details before citing these references. Search for additional recent high-impact studies that provide relevant mechanistic or transcriptomic signatures.
For each published signature:

* Identify the original experimental contrast.
* Preserve directionality.
* Record species, model and experimental context.
* Map orthologs transparently.
* Test concordance or discordance with the Spp1 treatment contrast.
* Avoid treating signatures from different models as biologically interchangeable.

Particularly investigate whether Spp1 silencing resembles increased TREM2 signaling, reduced inflammatory priming, restoration of lysosomal function, altered lipid storage or successful human amyloid clearance.

## 12. Hypothesis prioritization
For each hypothesis, assign an ordinal evidence assessment based on:

1. Expression of relevant proximal SPP1 partners.
2. Strength and coherence of pathway enrichment.
3. Consistency across analytical methods.
4. Supporting downstream transcription factor activity.
5. Relevance to the observed diffuse-versus-compact amyloid phenotype.
6. Strength of supporting literature.
7. Distinctiveness from other hypotheses.
8. Availability of experimentally testable predictions.
9. Contradictory evidence.
10. Sensitivity to sample composition, covariates and analytical decisions.

Classify hypotheses as:

* Strong transcriptomic support.
* Moderate transcriptomic support.
* Weak transcriptomic support.
* Contradictory transcriptomic evidence.
* Indeterminate with RNA-seq.

Do not classify a mechanism as disproven simply because its transcriptional signature is absent. Protein-level regulation and metabolic flux may change without detectable RNA alterations.
Avoid interpreting heuristic prioritization scores as statistical probabilities or independent biological evidence.

## 13. Required figures
Produce publication-quality figures with legible labels, consistent contrast direction and appropriate statistical annotations.

* **Figure 1. Dataset overview.** PCA, sample relationships, Spp1 expression and differential expression overview.
* **Figure 2. Global pathway landscape.** Directional enrichment of major biological pathways.
* **Figure 3. SPP1 mechanistic hypothesis landscape.** Heatmap of enrichment results across H1–H9 and their submodules. Show enrichment direction, effect size and FDR.
* **Figure 4. Proximal SPP1 interactome.** Network showing reported SPP1 receptors, intracellular partners and downstream pathways. Overlay gene expression changes and separately identify documented versus hypothetical interactions.
* **Figure 5. Lipid metabolism landscape.** Organize differential expression and enrichment by: cholesterol synthesis; cholesterol efflux; cholesterol storage; triglyceride synthesis; lipid droplet mobilization; phosphoinositide signaling; phospholipid remodeling; sphingolipid metabolism; lysosomal lipid processing; oxysterol metabolism; fatty-acid oxidation; lipid peroxidation.
* **Figure 6. Amyloid handling landscape.** Compare recognition, uptake, receptor recycling, lysosomal degradation, extracellular proteolysis, aggregation and plaque-associated remodeling modules.
* **Figure 7. Published microglial signature comparison.** Directional comparison with published AD, lipid-associated, interferon-responsive and amyloid clearance-associated signatures.
* **Figure 8. Integrated mechanistic model.** Construct the most strongly supported mechanistic models. Use solid edges for established interactions and dashed edges for hypotheses. Clearly distinguish mechanisms supported by the current RNA-seq dataset from mechanisms inferred from literature.

Export all figures as PDF and PNG, with underlying plotting tables.

## 14. Required output files
Use an organized directory structure such as:

```
spp1_mechanistic_analysis/
    README.md
    metadata/
    scripts/
    gene_sets/
    results/
        differential_expression/
        global_enrichment/
        hypothesis_enrichment/
        lipid_metabolism/
        spp1_interactome/
        microglial_states/
        transcription_factor_activity/
        literature_signatures/
    figures/
    reports/
    logs/
```

Required result tables:

* complete_differential_expression.tsv
* global_pathway_enrichment.tsv
* hypothesis_gene_sets.tsv
* hypothesis_enrichment.tsv
* hypothesis_prioritization.tsv
* spp1_interaction_evidence.tsv
* proximal_spp1_partner_expression.tsv
* lipid_metabolism_modules.tsv
* amyloid_handling_modules.tsv
* microglial_state_signatures.tsv
* transcription_factor_activity.tsv
* published_signature_comparison.tsv
* candidate_validation_targets.tsv
* contradictory_and_negative_findings.tsv

Provide reproducible scripts, parameter settings, software versions, database versions, random seeds and session information.
Record analyses that could not be performed and the reasons.

## 15. Final interpretation report
Write a comprehensive report answering:

1. What are the dominant transcriptional consequences of Spp1 treatment?
2. Which proximal SPP1-associated pathways are implicated?
3. Which intracellular versus extracellular SPP1 mechanisms are compatible with the results?
4. Which particular lipid classes and metabolic processes are implicated?
5. Is lipid synthesis, storage, mobilization, oxidation or efflux most strongly affected?
6. Is there evidence for altered uptake versus altered post-uptake processing?
7. Are inflammatory amyloid-seeding pathways altered?
8. Are interferon and oxysterol-associated pathways altered?
9. Does treatment globally suppress DAM-like states or selectively modify their functional components?
10. Which mechanisms could explain reduced diffuse amyloid with preserved compact amyloid?
11. Which observations contradict the preferred mechanisms?
12. Which additional experiments would most efficiently discriminate between competing hypotheses?

For the three to five best-supported mechanisms, provide:

* A concise mechanistic hypothesis.
* The proposed molecular signaling chain.
* Supporting genes and enrichment statistics.
* Relevant primary literature.
* Contradictory findings.
* Alternative explanations.
* Predicted protein-level and lipid-level changes.
* A falsifiable experimental prediction.
* The most informative validation experiment.

Also provide a one-page executive summary suitable for discussion with a PI.

## 16. Experimental prioritization
Recommend experiments based on observed data rather than following a predetermined preferred mechanism.
Potential validation strategies include:

* Extracellular recombinant SPP1 rescue.
* Extracellular SPP1 neutralization.
* Silencing-resistant intracellular SPP1 rescue.
* Compartment-specific SPP1 expression.
* Receptor-specific perturbations.
* Targeted phosphoproteomics.
* Aβ uptake and degradation pulse-chase.
* Lysosomal activity and pH.
* Receptor recycling.
* Targeted lipidomics.
* Oxysterol measurements.
* Cholesterol efflux.
* APOE lipidation.
* Extracellular amyloid seeding assays.
* Microglial plaque coverage.
* Sequential biochemical Aβ extraction.
* Longitudinal plaque imaging.

For each recommended experiment, state what outcome would support the hypothesis, what outcome would weaken it and which competing mechanism it would distinguish.
Discriminate pathway involvement from causal mediation through rescue or epistasis experiments wherever feasible.

## 17. Interpretation rules

* Remain hypothesis-driven but do not force the dataset to fit the hypotheses.
* Report unexpected and negative findings.
* Do not cherry-pick individual genes without considering wider pathway behavior.
* Do not treat pathway enrichment as proof of pathway activation.
* Do not infer protein phosphorylation from transcript abundance.
* Do not infer metabolic flux or lipid concentrations directly from RNA-seq.
* Do not infer physical protein interactions from coexpression.
* Do not infer cell-state abundance directly from bulk expression.
* Do not equate reduced plaque staining with increased amyloid clearance.
* Do not assume that reduced diffuse amyloid necessarily represents reduced soluble Aβ.
* Do not assume that intracellular and extracellular SPP1 have identical functions.
* Distinguish established mechanisms from novel hypotheses.
* Prefer mechanistically discriminating predictions over descriptive pathway summaries.

## 18. Overall objective
The ultimate goal is to identify a mechanistic explanation for how Spp1 silencing alters amyloid pathology, particularly through lipid-dependent signaling, cargo processing or extracellular amyloid remodeling.
The most valuable outcome is not a long list of altered pathways.
The most valuable outcome is a small number of mechanistically coherent, experimentally falsifiable models that explain the selective diffuse amyloid phenotype and provide a rationale for subsequent molecular and lipidomic experiments.
Begin by inspecting the dataset and reporting the available inputs, experimental design and analytical limitations. Then proceed with the analysis using the framework above. Do not stop after generating a proposed analysis plan if the required data and computational resources are available.
