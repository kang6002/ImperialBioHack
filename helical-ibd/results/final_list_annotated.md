# Final top 100 (KEEP, outputs 50e6887), annotated

*`pipeline/features_build/annotate_final_list.py`. Function = UniProt (reviewed human) summary, first sentence.*

> **How the order was made:** the learner's out-of-fold score from atlas + Geneformer features only, after Harrish's filters. Open Targets
> is used ONLY to choose the ~34 training examples (circularity test passes). **The status labels below are a POST-HOC description
> added after ranking; the model never sees them.** They are not a justification for the ranking.

**Status labels:**
- **Known IBD drug target:** a programmatic clinical label, i.e. a training example.
- **Literature co-mention:** Open Targets text-mined literature ≥ 0.3 or genetics ≥ 0.5 for CD/IBD. It means "mentioned with IBD in
  papers", not validated.
- **Weak literature co-mention:** any lower non-zero score.
- **Novel:** none.

**Summary:** Literature co-mention with IBD (post-hoc check): 58, Weak literature co-mention (post-hoc check): 28, Known IBD drug target, a training example (phase 2): 7, NOVEL: no IBD literature/genetic co-mention (post-hoc check): 4, Known IBD drug target, a training example (phase 3): 2, Known IBD drug target, a training example (approved): 1

**Summary:** Literature co-mention with IBD (post-hoc check): 58, Weak literature co-mention (post-hoc check): 28, Known IBD drug target, a training example (phase 2): 7, NOVEL: no IBD literature/genetic co-mention (post-hoc check): 4, Known IBD drug target, a training example (phase 3): 2, Known IBD drug target, a training example (approved): 1

| rank | gene | Ensembl ID | function / post-hoc literature status |
|---|---|---|---|
| 1 | PLAUR | ENSG00000011422 | GPI-anchored receptor that recruits and activates the urokinase-type plasminogen activator (uPA) at the cell surface. **Literature co-mention with IBD (post-hoc check)** |
| 2 | CXCR1 | ENSG00000163464 | Receptor to interleukin-8, which is a powerful neutrophils chemotactic factor. **Known IBD drug target, a training example (phase 2)** |
| 3 | IL1RN | ENSG00000136689 | Anti-inflammatory antagonist of interleukin-1 family of pro-inflammatory cytokines such as interleukin-1beta/IL1B and interleukin-1alpha/IL1A. Protects from immune dysreg… **Literature co-mention with IBD (post-hoc check)** |
| 4 | CXCR2 | ENSG00000180871 | Receptor for interleukin-8 which is a powerful neutrophil chemotactic factor. **Known IBD drug target, a training example (phase 2)** |
| 5 | TLR2 | ENSG00000137462 | Cooperates with LY96 to mediate the innate immune response to bacterial lipoproteins and other microbial cell wall components. **Literature co-mention with IBD (post-hoc check)** |
| 6 | FPR2 | ENSG00000171049 | Pattern recognition G protein-coupled receptor (GPCR) that recognizes peptides with N-terminal formyl methionine, which are derived from invading pathogens or host mitoch… **Literature co-mention with IBD (post-hoc check)** |
| 7 | LILRB2 | ENSG00000131042 | Receptor for class I MHC antigens. **Weak literature co-mention (post-hoc check)** |
| 8 | CCR1 | ENSG00000163823 | Chemokine receptor that plays a crucial role in regulating immune cell migration, inflammation, and immune responses. **Literature co-mention with IBD (post-hoc check)** |
| 9 | OSM | ENSG00000099985 | Functions as a cytokine that uses both type I OSM receptor (heterodimers composed of LIFR and IL6ST) and type II OSM receptor (heterodimers composed of OSMR and IL6ST). **Literature co-mention with IBD (post-hoc check)** |
| 10 | PLAU | ENSG00000122861 | Serine protease that cleaves the inactive precursor plasminogen at a specific Arg-Val peptide bond, converting it into active plasmin. **Literature co-mention with IBD (post-hoc check)** |
| 11 | IL27 | ENSG00000197272 | Associates with EBI3 to form the IL-27 interleukin, a heterodimeric cytokine which functions in innate immunity. **Literature co-mention with IBD (post-hoc check)** |
| 12 | B2M | ENSG00000166710 | Component of the class I major histocompatibility complex (MHC). **Literature co-mention with IBD (post-hoc check)** |
| 13 | FPR1 | ENSG00000171051 | Pattern recognition G protein-coupled receptor (PRR/GPCR) involved in innate recognition of N-formyl-methionyl peptides derived from invading microbes and host mitochondr… **Literature co-mention with IBD (post-hoc check)** |
| 14 | ITGAM | ENSG00000169896 | Integrin ITGAM/ITGB2 is implicated in various adhesive interactions of monocytes, macrophages and granulocytes as well as in mediating the uptake of complement-coated par… **Literature co-mention with IBD (post-hoc check)** |
| 15 | ICAM1 | ENSG00000090339 | Cell adhesion molecule that functions as a receptor ligand of the signaling receptor ITGAL:ITGB2/LFA-1 (lymphocyte-function associated (LFA) molecule 1) ensuring leukocyt… **Known IBD drug target, a training example (phase 3)** |
| 16 | LILRB1 | ENSG00000104972 | Receptor for class I MHC antigens. **Weak literature co-mention (post-hoc check)** |
| 17 | CD93 | ENSG00000125810 | Cell surface receptor that plays a role in various physiological processes including inflammation, phagocytosis, and cell adhesion. **Weak literature co-mention (post-hoc check)** |
| 18 | MMP12 | ENSG00000262406 | May be involved in tissue injury and remodeling. **Literature co-mention with IBD (post-hoc check)** |
| 19 | SCARF1 | ENSG00000074660 | Mediates the binding and degradation of acetylated low density lipoprotein (Ac-LDL). **NOVEL: no IBD literature/genetic co-mention (post-hoc check)** |
| 20 | C1QA | ENSG00000173372 | Core component of the complement C1 complex, a multiprotein complex that initiates the classical pathway of the complement system, a cascade of proteins that leads to pha… **Weak literature co-mention (post-hoc check)** |
| 21 | ITGAX | ENSG00000140678 | Integrin alpha-X/beta-2 is a receptor for fibrinogen. **Literature co-mention with IBD (post-hoc check)** |
| 22 | CCR5 | ENSG00000160791 | Receptor for a number of inflammatory CC-chemokines including CCL3/MIP-1-alpha, CCL4/MIP-1-beta and RANTES and subsequently transduces a signal by increasing the intracel… **Literature co-mention with IBD (post-hoc check)** |
| 23 | IL1B | ENSG00000125538 | Potent pro-inflammatory cytokine. **Known IBD drug target, a training example (phase 2)** |
| 24 | IL15 | ENSG00000164136 | Cytokine that plays a major role in the development of inflammatory and protective immune responses to microbial invaders and parasites by modulating immune cells of both… **Literature co-mention with IBD (post-hoc check)** |
| 25 | FPR3 | ENSG00000187474 | May function as a pattern recognition G protein-coupled receptor (PRR/GPCR) involved in innate recognition of peptides derived from a specific set of bacterial pathogens … **Weak literature co-mention (post-hoc check)** |
| 26 | GNAI2 | ENSG00000114353 | Guanine nucleotide-binding proteins (G proteins) function as transducers downstream of G protein-coupled receptors (GPCRs) in numerous signaling cascades. **Weak literature co-mention (post-hoc check)** |
| 27 | LTF | ENSG00000012223 | Transferrins are iron binding transport proteins which can bind two Fe(3+) ions in association with the binding of an anion, usually bicarbonate..; [Lactotransferrin]: Ma… **Literature co-mention with IBD (post-hoc check)** |
| 28 | IL2RG | ENSG00000147168 | Common subunit for the receptors for a variety of interleukins. **Weak literature co-mention (post-hoc check)** |
| 29 | KLRD1 | ENSG00000134539 | Immune receptor involved in self-nonself discrimination. **Literature co-mention with IBD (post-hoc check)** |
| 30 | MMP9 | ENSG00000100985 | Matrix metalloproteinase that plays an essential role in local proteolysis of the extracellular matrix and in leukocyte migration. **Known IBD drug target, a training example (phase 2)** |
| 31 | IL1A | ENSG00000115008 | Cytokine constitutively present intracellularly in nearly all resting non-hematopoietic cells that plays an important role in inflammation and bridges the innate and adap… **Known IBD drug target, a training example (phase 2)** |
| 32 | KLRC2 | ENSG00000205809 | Immune activating receptor involved in self-nonself discrimination. **Weak literature co-mention (post-hoc check)** |
| 33 | KLRC1 | ENSG00000134545 | Immune inhibitory receptor involved in self-nonself discrimination. **Literature co-mention with IBD (post-hoc check)** |
| 34 | ITGB2 | ENSG00000160255 | Integrin ITGAL:ITGB2 is a receptor for ICAM1, ICAM2 and ICAM3. **Literature co-mention with IBD (post-hoc check)** |
| 35 | LYZ | ENSG00000090382 | Lysozymes have primarily a bacteriolytic function; those in tissues and body fluids are associated with the monocyte-macrophage system and enhance the activity of immunoa… **Literature co-mention with IBD (post-hoc check)** |
| 36 | C3 | ENSG00000125730 | Precursor of non-enzymatic components of the classical, alternative, lectin and GZMK complement pathways, which consist in a cascade of proteins that leads to phagocytosi… **Literature co-mention with IBD (post-hoc check)** |
| 37 | TNFRSF10C | ENSG00000173535 | Acts as a receptor for the cytotoxic ligand TRAIL but does not contain the intracellular death domain required to initiate apoptosis. **NOVEL: no IBD literature/genetic co-mention (post-hoc check)** |
| 38 | IL6 | ENSG00000136244 | Cytokine with a wide variety of biological functions in immunity, tissue regeneration, and metabolism. **Known IBD drug target, a training example (phase 2)** |
| 39 | PTPRC | ENSG00000081237 | Protein tyrosine-protein phosphatase required for T-cell activation through the antigen receptor. **Literature co-mention with IBD (post-hoc check)** |
| 40 | CD1B | ENSG00000158485 | Antigen-presenting protein that binds self and non-self lipid and glycolipid antigens and presents them to T-cell receptors on natural killer T-cells. **Weak literature co-mention (post-hoc check)** |
| 41 | ADRB2 | ENSG00000169252 | G protein-coupled receptor for catecholamines that couples to both G(s) and G(i) proteins, activating bifurcated signaling pathways. **Weak literature co-mention (post-hoc check)** |
| 42 | ADGRE2 | ENSG00000127507 | Cell surface receptor that binds to the chondroitin sulfate moiety of glycosaminoglycan chains and promotes cell attachment. **Weak literature co-mention (post-hoc check)** |
| 43 | CD44 | ENSG00000026508 | Cell-surface receptor that plays a role in cell-cell interactions, cell adhesion and migration, helping them to sense and respond to changes in the tissue microenvironmen… **Literature co-mention with IBD (post-hoc check)** |
| 44 | SERPINE1 | ENSG00000106366 | Serine protease inhibitor. **Literature co-mention with IBD (post-hoc check)** |
| 45 | SELL | ENSG00000188404 | Calcium-dependent lectin that mediates cell adhesion by binding to glycoproteins on neighboring cells. **Literature co-mention with IBD (post-hoc check)** |
| 46 | TLR1 | ENSG00000174125 | Participates in the innate immune response to microbial agents. **Weak literature co-mention (post-hoc check)** |
| 47 | VTN | ENSG00000109072 | Vitronectin is a cell adhesion and spreading factor found in serum and tissues. **Literature co-mention with IBD (post-hoc check)** |
| 48 | ACKR1 | ENSG00000213088 | Atypical chemokine receptor that controls chemokine levels and localization via high-affinity chemokine binding that is uncoupled from classic ligand-driven signal transd… **Weak literature co-mention (post-hoc check)** |
| 49 | SPP1 | ENSG00000118785 | Major non-collagenous bone protein that binds tightly to hydroxyapatite. **Literature co-mention with IBD (post-hoc check)** |
| 50 | CCRL2 | ENSG00000121797 | Receptor for CCL19 and chemerin/RARRES2. **Literature co-mention with IBD (post-hoc check)** |
| 51 | ADRA2A | ENSG00000150594 | Alpha-2 adrenergic receptors are G protein-coupled receptors for catecholamines that activate the G(i/o) protein pathway, thereby promoting adenylyl cyclase inhibition, E… **Weak literature co-mention (post-hoc check)** |
| 52 | CD8B2 | ENSG00000254126 | Identifies cytotoxic/suppressor T-cells that interact with MHC class I bearing targets. **NOVEL: no IBD literature/genetic co-mention (post-hoc check)** |
| 53 | CCR3 | ENSG00000183625 | G protein-coupled receptor (GPCR) that plays a key role in the immune system by regulating the migration and activation of white blood cells in response to chemokines. **Weak literature co-mention (post-hoc check)** |
| 54 | FLT1 | ENSG00000102755 | Tyrosine-protein kinase that acts as a cell-surface receptor for VEGFA, VEGFB and PGF, and plays an essential role in the development of embryonic vasculature, the regula… **Weak literature co-mention (post-hoc check)** |
| 55 | CD209 | ENSG00000090659 | Pathogen-recognition receptor expressed on the surface of immature dendritic cells (DCs) and involved in initiation of primary immune response. **Weak literature co-mention (post-hoc check)** |
| 56 | COL4A1 | ENSG00000187498 | Type IV collagen is the major structural component of glomerular basement membranes (GBM), forming a 'chicken-wire' meshwork together with laminins, proteoglycans and ent… **Literature co-mention with IBD (post-hoc check)** |
| 57 | MRC1 | ENSG00000260314 | Mediates the endocytosis of glycoproteins by macrophages. **Literature co-mention with IBD (post-hoc check)** |
| 58 | CCR2 | ENSG00000121807 | Key functional receptor for CCL2 but can also bind CCL7, and CCL12. **Literature co-mention with IBD (post-hoc check)** |
| 59 | TNFRSF13B | ENSG00000240505 | Receptor for TNFSF13/APRIL and TNFSF13B/TALL1/BAFF/BLYS that binds both ligands with similar high affinity. **Literature co-mention with IBD (post-hoc check)** |
| 60 | TNFRSF17 | ENSG00000048462 | Receptor for TNFSF13B/BLyS/BAFF and TNFSF13/APRIL. Promotes B-cell survival and plays a role in the regulation of humoral immunity. **Weak literature co-mention (post-hoc check)** |
| 61 | GZMB | ENSG00000100453 | Abundant protease in the cytosolic granules of cytotoxic T-cells and NK-cells which activates caspase-independent pyroptosis when delivered into the target cell through t… **Literature co-mention with IBD (post-hoc check)** |
| 62 | TNFRSF10D | ENSG00000173530 | Receptor for the cytotoxic ligand TRAIL. Contains a truncated death domain and hence is not capable of inducing apoptosis but protects against TRAIL-mediated apoptosis. **NOVEL: no IBD literature/genetic co-mention (post-hoc check)** |
| 63 | TNFRSF10A | ENSG00000104689 | Receptor for the cytotoxic ligand TNFSF10/TRAIL. The adapter molecule FADD recruits caspase-8 to the activated receptor. **Weak literature co-mention (post-hoc check)** |
| 64 | ITGAL | ENSG00000005844 | Integrin ITGAL/ITGB2 is a receptor for ICAM1, ICAM2, ICAM3 and ICAM4. **Literature co-mention with IBD (post-hoc check)** |
| 65 | IL2 | ENSG00000109471 | Cytokine produced by activated CD4-positive helper T-cells and to a lesser extend activated CD8-positive T-cells and natural killer (NK) cells that plays pivotal roles in… **Literature co-mention with IBD (post-hoc check)** |
| 66 | KIR3DL2 | ENSG00000240403 | Receptor on natural killer (NK) cells and T cells for MHC class I molecules. **Weak literature co-mention (post-hoc check)** |
| 67 | IL13 | ENSG00000169194 | Cytokine that plays important roles in allergic inflammation and immune response to parasite infection. **Known IBD drug target, a training example (phase 2)** |
| 68 | CSF3 | ENSG00000108342 | Granulocyte/macrophage colony-stimulating factors are cytokines that act in hematopoiesis by controlling the production, differentiation, and function of 2 related white … **Literature co-mention with IBD (post-hoc check)** |
| 69 | VSIR | ENSG00000107738 | Immunoregulatory receptor which inhibits the T-cell response. **Weak literature co-mention (post-hoc check)** |
| 70 | HBEGF | ENSG00000113070 | Growth factor that mediates its effects via EGFR, ERBB2 and ERBB4. **Weak literature co-mention (post-hoc check)** |
| 71 | C5AR1 | ENSG00000197405 | Receptor for the chemotactic and inflammatory peptide anaphylatoxin C5a, stimulating chemotaxis, granule enzyme release, intracellular calcium release and superoxide anio… **Weak literature co-mention (post-hoc check)** |
| 72 | IL4 | ENSG00000113520 | Cytokine secreted primarily by mast cells, T-cells, eosinophils, and basophils that plays a role in regulating antibody production, hematopoiesis and inflammation, and th… **Literature co-mention with IBD (post-hoc check)** |
| 73 | ITGA5 | ENSG00000161638 | Integrin alpha-5/beta-1 (ITGA5:ITGB1) is a receptor for fibronectin and fibrinogen. **Literature co-mention with IBD (post-hoc check)** |
| 74 | IL2RA | ENSG00000134460 | Receptor for interleukin-2. **Literature co-mention with IBD (post-hoc check)** |
| 75 | TLR4 | ENSG00000136869 | Transmembrane receptor that functions as a pattern recognition receptor recognizing pathogen- and damage-associated molecular patterns (PAMPs and DAMPs) to induce innate … **Literature co-mention with IBD (post-hoc check)** |
| 76 | CALR | ENSG00000179218 | Calcium-binding chaperone that promotes folding, oligomeric assembly and quality control in the endoplasmic reticulum (ER) via the calreticulin/calnexin cycle. **Weak literature co-mention (post-hoc check)** |
| 77 | VLDLR | ENSG00000147852 | Multifunctional cell surface receptor that binds VLDL and transports it into cells by endocytosis and therefore plays an important role in energy metabolism. **Literature co-mention with IBD (post-hoc check)** |
| 78 | TGFB1 | ENSG00000105329 | Transforming growth factor beta-1 proprotein: Precursor of the Latency-associated peptide (LAP) and Transforming growth factor beta-1 (TGF-beta-1) chains, which constitut… **Literature co-mention with IBD (post-hoc check)** |
| 79 | S1PR1 | ENSG00000170989 | G protein-coupled receptor for the bioactive lysosphingolipid sphingosine 1-phosphate (S1P) that seems to be coupled to the G(i) subclass of heteromeric G proteins. **Known IBD drug target, a training example (phase 3)** |
| 80 | ENG | ENSG00000106991 | Vascular endothelium glycoprotein that plays an important role in the regulation of angiogenesis. **Literature co-mention with IBD (post-hoc check)** |
| 81 | CXCL8 | ENSG00000169429 | Chemotactic factor that mediates inflammatory response by attracting neutrophils, basophils, and T-cells to clear pathogens and protect the host from infection. **Literature co-mention with IBD (post-hoc check)** |
| 82 | PGLYRP1 | ENSG00000008438 | Innate immunity protein that plays several important functions in antimicrobial and antitumor defense systems. **Literature co-mention with IBD (post-hoc check)** |
| 83 | CCL3L3 | ENSG00000276085 | No reviewed UniProt function summary. **Weak literature co-mention (post-hoc check)** |
| 84 | CD247 | ENSG00000198821 | Part of the TCR-CD3 complex present on T-lymphocyte cell surface that plays an essential role in adaptive immune response. **Weak literature co-mention (post-hoc check)** |
| 85 | INSR | ENSG00000171105 | Receptor tyrosine kinase which mediates the pleiotropic actions of insulin. **Literature co-mention with IBD (post-hoc check)** |
| 86 | KCNN4 | ENSG00000104783 | Intermediate conductance calcium-activated potassium channel that mediates the voltage-independent transmembrane transfer of potassium across the cell membrane through a … **Literature co-mention with IBD (post-hoc check)** |
| 87 | CD1A | ENSG00000158477 | Antigen-presenting protein that binds self and non-self lipid and glycolipid antigens and presents them to T-cell receptors on natural killer T-cells. **Literature co-mention with IBD (post-hoc check)** |
| 88 | CD55 | ENSG00000196352 | This protein recognizes C4b and C3b fragments that condense with cell-surface hydroxyl or amino groups when nascent C4b and C3b are locally generated during C4 and c3 act… **Literature co-mention with IBD (post-hoc check)** |
| 89 | PDCD1 | ENSG00000188389 | Inhibitory receptor on antigen activated T-cells that plays a critical role in induction and maintenance of immune tolerance to self. **Literature co-mention with IBD (post-hoc check)** |
| 90 | CXCR3 | ENSG00000186810 | [Isoform 1]: Receptor for the C-X-C chemokines CXCL9, CXCL10 and CXCL11, and mediates the proliferation, survival and angiogenic activity of human mesangial cells (HMC) t… **Literature co-mention with IBD (post-hoc check)** |
| 91 | TLR6 | ENSG00000174130 | Participates in the innate immune response to Gram-positive bacteria and fungi. **Literature co-mention with IBD (post-hoc check)** |
| 92 | LIF | ENSG00000128342 | Functions as a cytokine that binds to the LIF receptor complex. **Literature co-mention with IBD (post-hoc check)** |
| 93 | NCF2 | ENSG00000116701 | Subunit of the phagocyte NADPH oxidase complex that mediates the transfer of electrons from cytosolic NADPH to O2 to produce the superoxide anion (O2(-)). **Literature co-mention with IBD (post-hoc check)** |
| 94 | FST | ENSG00000134363 | Multifunctional regulatory protein whose primary function is to antagonize members of the transforming growth factor beta (TGF-beta) superfamily including activin, myosta… **Weak literature co-mention (post-hoc check)** |
| 95 | LTB | ENSG00000227507 | Cytokine that binds to LTBR/TNFRSF3. **Literature co-mention with IBD (post-hoc check)** |
| 96 | CCR8 | ENSG00000179934 | G protein-coupled receptor that can bind a variety of chemokines, such as CCL1, CCL8, CCL16, CCL18. **Literature co-mention with IBD (post-hoc check)** |
| 97 | CCR4 | ENSG00000183813 | High affinity receptor for the C-C type chemokines CCL17/TARC, CCL22/MDC and CKLF isoform 1/CKLF1. **Literature co-mention with IBD (post-hoc check)** |
| 98 | SPN | ENSG00000197471 | Predominant cell surface sialoprotein of leukocytes which regulates multiple T-cell functions, including T-cell activation, proliferation, differentiation, trafficking an… **Literature co-mention with IBD (post-hoc check)** |
| 99 | ASGR1 | ENSG00000141505 | Transmembrane protein predominantly expressed on hepatocytes that plays a key role in endocytosis of plasma glycoproteins that lack terminal sialic acid residues. **Weak literature co-mention (post-hoc check)** |
| 100 | TNF | ENSG00000232810 | Cytokine that binds to TNFRSF1A/TNFR1 and TNFRSF1B/TNFBR, activating the tumor necrosis factor-mediated (TNF) signaling pathway. **Known IBD drug target, a training example (approved)** |
