# Multi-omics integration for human longevity genes

Prioritising novel pro- and anti-longevity human genes by integrating human genetics, transcriptomics,
epigenomics, plasma proteomics, functional-genomic constraint and the interactome, anchored to
experimentally manipulated longevity genes from model organisms.

**Author:** Prashorst (Eric) Meas

---

## Summary

| Question | Answer (this run, 17/10/2026) |
|---|---|
| Can the integrated model find longevity genes? | AUROC 0.77 ± 0.01 (gene-level CV); **0.71 ± 0.02 when whole network communities are held out** (vs 0.63 ± 0.02 for omics-only). AUPRC 0.23 at 6.6% prevalence. |
| Which layers carry the signal? | Mostly the interactome (guilt-by-association), then LoF/missense constraint. Human ageing omics layers add little *for predicting model-organism labels* (permutation ΔAUROC ≤ 0.009). |
| Do human ageing signals align with model-organism longevity genes? | Only weakly, and **in proportion to evolutionary distance**: label-free human evidence AUROC 0.578 (mouse) > 0.566 (fly) > 0.517 (worm) > 0.493 (yeast). |
| Can pro vs anti direction be predicted? | Within CV 0.75, but 0.60 with communities held out and **0.52 (95% CI 0.41–0.61) when transferring invertebrate labels to mouse**. Direction calls are low-confidence hypotheses. |
| Do novel candidates validate on held-out evidence? | Yes for "longevity-relevant", not direction. On GenAge-human genes with mammal/human/cell evidence (never used for training), the convergence ranking puts 5 in its top 500 versus 0.66 expected (AUROC 0.81). |
| Are the leads robust to which evidence layer is included? | 22 of the top 100 stay in the top 100 whichever of the four human evidence layers is dropped; 52 survive at least three of the four drops. |

The main output is a ranked list of **convergent novel candidates**
([results/novel_candidates_convergent_top100.csv](results/novel_candidates_convergent_top100.csv)).
Each candidate scores highly on both a conserved-mechanism prior and independent human ageing multi-omics evidence. Each is absent from GenAge (human and models), GenDR, CellAge and LongevityMap, and is not in a gene family whose members are already labelled.

![Convergent evidence](figures/fig5_convergence.png)

## Design

```
                 LABELS (training)                          FEATURES (human, genome-wide)
GenAge models (yeast/worm/fly/mouse)        Genomics       GWAS Catalog: longevity family (parental lifespan,
  pro / anti-longevity                                     longevity, healthspan) and ageing family (epigenetic
        │  Alliance orthology                              age acceleration, frailty, telomere length, ...).
        ▼  (best score, >= 3 algorithms)                   Loci assigned to genes by Open Targets L2G fine-mapping
1,172 human genes: 420 pro, 719 anti,                      (82 of 107 studies); positional fallback for the rest
  33 conflicting                            Transcriptome  GTEx v8: per-tissue age regression, 46 tissues
Universe: 17,849 conserved genes                           Palmer 2021 cross-species ageing signature
  (could have been labelled)                               CellAge senescence signature
                                            Epigenome      Genes carrying CpGs of 11 DNAm clocks
                                                           (chronological / mortality / Ying CausAge, DamAge, AdaptAge);
                                                           EWAS Catalog adult age EWAS (16 analyses, p < 1e-7)
                                            Proteome       Lehallier 2019 SomaScan age effects (2,752 genes);
                                                           Argentieri 2024 UKB ProtAge proteins
                                            Constraint     gnomAD v4.1 LOEUF, pLI, missense z
                                            Interactome    STRING v12 with text-mining REMOVED (score >= 0.7);
                                                           RWR propagation from training-fold seeds only
```

**Task A (longevity gene vs unlabelled)** is positive-unlabelled learning. Unlabelled genes are mostly untested, so AUROC and AUPRC are lower bounds. **Task B** is pro vs anti among labelled genes. The model is histogram gradient boosting, with a penalised logistic regression as an interpretable comparator. Validation uses 5-fold × 3 repeated stratified CV, and every gene gets an out-of-fold score.

### Leakage controls (the part that matters most)

1. **Fold-safe and group-safe network propagation.** Random-walk-with-restart scores are recomputed in every outer fold from training seeds only. Training genes get their own scores from an inner 5-fold split (matching the outer grouping when communities are held out, so training genes see the same seed-free neighbourhood as test genes), so a gene's label or held-out module never seeds its own feature. Unit tests enforce this ([tests/test_core.py](tests/test_core.py)).
2. **No literature-derived edges.** STRING combined scores are rebuilt from the non-text-mining channels, using STRING's own prior-correction formula. Co-mention in the ageing literature would otherwise leak "already studied" into a novelty search.
3. **Curated candidate-gene resources are excluded from the primary model.** LongevityMap and CellAge rest on hypothesis-driven studies, and their gene choice was often informed by model-organism results. They appear only in a sensitivity analysis, where they added just +0.005 AUROC.
4. **Training universe restricted to conserved genes.** Without this, the model would learn "has an orthologue" rather than "regulates longevity".
5. **Community-held-out CV.** Louvain communities on the network are held out whole in both outer and inner RWR folds. This exposes how much performance comes from shared complexes, such as the cytosolic ribosome.
6. **Cross-species transfer test.** Train on yeast/worm/fly only, test on mouse-supported genes.

### Candidate selection

- `convergence_score` = √(model-score percentile × label-free human-evidence percentile).
- Candidates must have top-decile human evidence in at least one layer.
- Proteomic evidence is ranked within the 2,752 SomaScan-measured proteins, and proteins with |z| < 1.96 score 0, so platform coverage alone earns no credit. ProtAge membership is a model feature but is not part of the label-free score.
- `family_already_labelled` flags genes in an HGNC group where ≥ 2 members and ≥ 20% of members are labelled. These are excluded from the convergent list. In the unfiltered model-only top 100, 50 genes had this flag (mostly ribosomal proteins and Pol II subunits).
- `robust_loo_top100` (0–4) counts how many leave-one-evidence-layer-out rankings keep the gene in the top 100. Each variant drops genomics, transcriptomics, epigenomics or proteomics from the label-free score and recomputes the convergence score.
- `pubmed_gene_context_ageing` counts PubMed records with the symbol, an ageing term **and** a gene-context word (gene, protein, expression, mutation, variant, knockout, knockdown). `pubmed_symbol_ambiguous` flags symbols where fewer than 30% of hits have gene context (ASL, CAD, CS, ACD, AMT, MRAS), whose counts are unreliable.

## Results

![Phylogenetic gradient](figures/fig1_species_gradient.png)

**Human ageing omics and model-organism longevity genes are largely different gene sets.** Genes that change with age in human tissues, plasma or methylation are barely enriched for genes whose manipulation changes lifespan. The weak enrichment that does exist decays with evolutionary distance (mouse > fly > worm > yeast), which is consistent with lineage-specific longevity biology. The flip side is a caution: integration mostly helps when labels come from species close to humans, and most GenAge labels come from yeast and worm. Adding fine-mapped GWAS and a genome-wide age EWAS (below) did not change this picture.

![CV performance](figures/fig2_cv_performance.png) ![Layer importance](figures/fig3_layer_importance.png)

The supervised signal is dominated by the interactome. Holding out whole Louvain communities drops the full model from AUROC 0.77 to 0.71, and omics-only models from 0.65 to 0.63. The interactome therefore adds 0.13 AUROC with gene-level CV and 0.09 with communities held out. About a third of its contribution is within-community guilt-by-association (shared complexes such as the ribosome); the rest is cross-community connectivity. The omics-only signal is most likely carried by constraint and breadth of expression, which mark broadly expressed, essential-like genes.

Within labelled genes, pro-longevity genes have lower network degree and are more often **up**-regulated with age in GTEx (Mann-Whitney AUC 0.56, q = 0.01). They also carry slightly stronger fine-mapped ageing-GWAS signals (AUC 0.53, q = 0.01). That pattern fits compensatory up-regulation of protective pathways.

![Direction transfer](figures/fig4_direction_transfer.png)

### Fine-mapping the GWAS layer (Open Targets L2G)

`MAPPED_GENE` in the GWAS Catalog is positional. The genomics layer now uses Open Targets locus-to-gene (L2G) scores for every selected study that has fine-mapped credible sets: 82 of 107 studies and 1,360 genome-wide-significant loci, covering 97% of longevity and 71% of ageing-trait associations. The remaining associations fall back to positional genes, with the weight split across them. L2G changes *which* gene is credited, even though Task A AUROC is unchanged (0.770 vs 0.769 positional), because genomics carries little of the supervised signal:

- **APOE locus:** APOE L2G 0.98, versus TOMM40 0.29 and APOC1 0.36.
- **6q26:** LPA 0.92, versus PLG 0.41.
- **9p21:** CDKN2B 0.53, versus CDKN2A 0.22.
- **12q24:** SH2B3 0.98, versus ATXN2 0.07 for longevity. This resolves the pleiotropic SH2B3/ATXN2 region that the positional mapping left open.
- **Only 26 of the 87 positional longevity genes** reach L2G ≥ 0.5.
- **Candidates that lost their genetic support:** MAPK6's frailty-index hit gets no L2G support (it left the top 100). DNAJB4's telomere hit gets L2G 0.12 (it fell from the top 20 to rank 79). KLHL6 keeps L2G 0.78.

### Age EWAS layer

The 11 clocks give only a few hundred genes. The EWAS Catalog's adult chronological-age EWAS (16 analyses: whole blood, monocytes, T cells, colon, breast, liver, lung; childhood and fetal analyses excluded) add 3,601 genes with at least one CpG at p < 1e-7. Sanity check: the canonical age-hypermethylated genes ELOVL2, FHL2, KLF14 and TRIM59 replicate in 10–14 analyses, and EDARADD is hypomethylated.

### Top convergent novel candidates

- **`rank`:** position by `convergence_score`. The table lists the top 20, skipping ambiguous symbols.
- **`robust`:** leave-one-layer-out survival in the top 100 (k of 4).
- **`p_long`:** the out-of-fold model score, with its genome-wide percentile in brackets. Because the positive-unlabelled base rate is 6.6%, `p_long` above about 0.23 is already in the top 5%.
- **`human pct`:** the percentile of the label-free human evidence.
- **Direction:** the Task B lean, with P(pro) in brackets; the prior P(pro) is 0.37. Treat it as a hypothesis (see the transfer test above).
- **`PubMed`:** the gene-context ageing count. Bold marks ≤ 3 papers.

| Gene | rank | robust | p_long (pct) | human pct | Direction lean | Human omics evidence | Lead GWAS trait (gene weight) | PubMed |
|---|---|---|---|---|---|---|---|---|
| RUNX2 | 1 | 4/4 | 0.63 (0.999) | 1.000 | pro (0.88) | GTEx z=+9.2 (6 ↑, 0 ↓); 4 age-EWAS CpGs; 1 mortality-clock CpG | Youthful appearance (p=2e-9, L2G 0.70) | 431 |
| FST | 2 | 4/4 | 0.53 (0.997) | 0.980 | pro (0.56) | GTEx z=+9.2 (8 ↑, 0 ↓); 1 age-EWAS CpG; down in senescence | Youthful appearance (p=3e-12, L2G 0.62) | 55 |
| SLIT2 | 3 | 4/4 | 0.31 (0.974) | 0.996 | pro (0.76) | GTEx z=+3.4 (7 ↑, 3 ↓); 1 age-EWAS CpG; down in senescence | Frailty, metabolic (p=1e-9, L2G 0.64) | 12 |
| PIK3R2 | 4 | 4/4 | 0.38 (0.986) | 0.984 | pro (0.59) | 3 age-EWAS CpGs (3 analyses); 1 mortality-clock CpG | – | 5 |
| **PLPP3** | 5 | 3/4 | 0.40 (0.989) | 0.980 | uncertain (0.32) | 2 age-EWAS CpGs; 1 chrono-clock CpG | Frailty, multimorbidity (p=9e-9, L2G 0.72) | **2** |
| **VPS26B** | 6 | 4/4 | 0.39 (0.987) | 0.981 | anti (0.01) | 1 chrono-clock CpG | Frailty, metabolic (p=4e-10, L2G 0.12) | **0** |
| PER3 | 8 | 3/4 | 0.33 (0.979) | 0.981 | pro (0.58) | 1 age-EWAS CpG | – | 19 |
| ASPA | 9 | 4/4 | 0.24 (0.955) | 0.996 | anti (0.17) | 2 age-EWAS CpGs; chrono + mortality clock CpGs; Palmer ↑ | DNAm PhenoAge acceleration (p=3e-15, L2G 0.25) | 12 |
| THRB | 10 | 4/4 | 0.26 (0.961) | 0.987 | uncertain (0.48) | 4 age-EWAS CpGs | Telomere length (p=6e-14, L2G 0.86) | 14 |
| **HOXD3** | 11 | 4/4 | 0.23 (0.948) | 0.999 | pro (0.59) | GTEx z=+4.8; 6 age-EWAS CpGs (4 analyses); 1 mortality-clock CpG | Frailty, multimorbidity (p=2e-10, L2G 0.30) | **1** |
| GPR158 | 12 | 3/4 | 0.34 (0.981) | 0.964 | anti (0.02) | GTEx z=−5.9 (0 ↑, 2 ↓); 6 age-EWAS CpGs (7 analyses) | – | 6 |
| SOCS3 | 13 | 3/4 | 0.41 (0.990) | 0.954 | pro (0.66) | Plasma protein z=+10.1; 3 mortality-clock CpGs; Palmer ↑ | – | 74 |
| **NCALD** | 14 | 4/4 | 0.23 (0.949) | 0.993 | pro (0.57) | GTEx z=−4.9 (2 ↑, 5 ↓); Palmer ↓ | Frailty, multimorbidity (p=5e-9, L2G 0.90) | **2** |
| NLGN1 | 15 | 3/4 | 0.35 (0.981) | 0.958 | anti (0.02) | GTEx z=−5.5 (0 ↑, 4 ↓) | Frailty index (p=2e-9, L2G 0.94) | 4 |
| PLCB1 | 16 | 4/4 | 0.22 (0.946) | 0.993 | uncertain (0.52) | GTEx z=−4.9 (2 ↑, 5 ↓) | Frailty, multimorbidity (p=4e-26, L2G 0.67) | 5 |
| **SYNE2** | 17 | 3/4 | 0.28 (0.967) | 0.969 | pro (0.83) | Plasma protein z=+5.6; 1 age-EWAS CpG | Youthful appearance (p=3e-14, L2G 0.56) | **2** |
| FKBP5 | 18 | 2/4 | 0.32 (0.976) | 0.960 | uncertain (0.47) | GTEx z=+7.7; Palmer ↑; down in senescence; 1 mortality-clock CpG | – | 40 |
| LPL | 19 | 3/4 | 0.25 (0.957) | 0.976 | uncertain (0.27) | 1 age-EWAS CpG | Parental longevity (p=8e-10, L2G 0.98) | 92 |
| **FIGN** | 20 | 4/4 | 0.20 (0.933) | 1.000 | pro (0.81) | GTEx z=+8.6 (5 ↑, 0 ↓); 1 age-EWAS CpG; 1 chrono-clock CpG | Biological age, BioAge (p=2e-17, L2G 0.92) | **2** |
| USP10 | 21 | 3/4 | 0.32 (0.977) | 0.954 | uncertain (0.26) | GTEx z=−5.6 (0 ↑, 7 ↓); chrono + mortality clock CpGs | – | 13 |

**Leads.** The strongest novel leads are robust (4/4), barely studied (≤ 3 papers) and genetically supported at a fine-mapped locus (L2G ≥ 0.5):

- **FIGN:** BioAge GWAS (L2G 0.92); up with age in 5 tissues; three evidence layers.
- **NCALD:** frailty GWAS (L2G 0.90); down with age.
- **HIVEP3** (rank 22): frailty GWAS (L2G 0.58); 11 age-EWAS CpGs, the most of any candidate.
- **ZFPM2** (rank 30): frailty GWAS (L2G 0.87 and 0.68).

**HSD17B12** (rank 31, 3/4) is still the only novel candidate with a fine-mapped **longevity** association (p = 4e-9, L2G 0.45), alongside frailty loci (L2G 0.81 and 0.58) and consistent up-regulation with age (GTEx z = +5.6, 5 ↑ 0 ↓). LPL (parental longevity, L2G 0.98) is a well-studied lipid gene and serves as a positive control rather than a novel lead. Other under-studied genes with at least two layers of human evidence include FANCE, RIPOR2, SAMD4B, OXCT1, TBR1, NDUFS5, ATXN2L, RHOC, NR0B2, DNAJB4, PIPOX and SDCCAG8.

### Literature check of the leads (PubMed, 17/10/2026)

Based on articles retrieved from PubMed (titles and abstracts read; full texts not read):

- **HSD17B12.** No study of HSD17B12 in ageing, longevity or frailty was found. It is the 3-ketoacyl-CoA reductase of long-chain fatty-acid elongation, including ω-3/ω-6 PUFA synthesis ([Tsachaki et al. 2019](https://doi.org/10.1007/s00018-019-03227-w); the mammalian reductase was first characterised by [Moon & Horton 2003](https://doi.org/10.1074/jbc.M211684200), whose abstract does not name the gene). That puts it in the same elongation cycle as **ELOVL2**, whose promoter methylation is among the most robust age markers (replicated in 14 analyses here). ELOVL2 has a functional role in ageing: Elovl2 loss of function accelerates retinal ageing in mice, and restoring its expression rescues age-related visual decline ([Chen et al. 2020](https://doi.org/10.1111/acel.13100); review [Chao & Skowronska-Krawczyk 2020](https://doi.org/10.1016/j.tma.2020.06.004)). Other HSD17B12 reports: a candidate LINE-1 regulator from an eQTL screen ([PLoS Genet 2024](https://doi.org/10.1371/journal.pgen.1011311)), a fatty-acid-metabolism role in an ischaemic-stroke knockout study ([Mol Ther Nucleic Acids 2025](https://doi.org/10.1016/j.omtn.2025.102633)), and a lung-function (FVC) GWAS locus ([Nat Genet 2014](https://doi.org/10.1038/ng.3011)). **Hypothesis:** HSD17B12 links human longevity genetics to the PUFA-elongation axis already implicated in ageing through ELOVL2. Direction is unresolved (P(pro) = 0.30).
  - **Model-organism orthologues (checked 17/10/2026).** None of the HSD17B12 orthologues is in GenAge, GenDR or CellAge, so it is genuinely unlabelled rather than filtered out.
    - **Fly *spidey*** (reciprocal best hit, 9/9 algorithms). Adult-only knockdown caused oenocyte loss and **shortened lifespan**, with reduced cuticular hydrocarbons and desiccation resistance ([Chiang et al. 2016](https://doi.org/10.1371/journal.pgen.1006126)). That is the only orthologue lifespan result found. It points towards *pro*-longevity, against the model's lean, but shortened lifespan after knocking down a near-essential gene can reflect general sickness rather than ageing regulation.
    - **Worm co-orthologues *stdh-1*/*dod-8* and *stdh-2*/*dod-10*** (best hits both ways, 8/9 algorithms). Both are DAF-16-induced "class 1" genes in [Murphy et al. 2003](https://doi.org/10.1038/nature01789), and their RNAi **shortened the extended lifespan of *daf-2* mutants**. *stdh-1*: 25.2 vs 28.8 days, −12.4%, log-rank p = 0.009. *stdh-2*: 25.5 vs 28.8 days, −11.4%, p = 0.016. *stdh-2* RNAi also slightly shortened wild-type lifespan (−4.6%, p = 0.015) (supplementary Table 2s, read directly). *stdh-1* is also up-regulated in long-lived germline-ablated worms in a gonad-dependent way ([Sinha & Rae 2014](https://doi.org/10.1371/journal.pone.0101970), Tables S2/S5; expression, not lifespan). **GenAge does not list either gene**, although it lists *sip-1* as pro-longevity from the same panel on weaker evidence (p = 0.020). So HSD17B12's unlabelled status partly reflects a curation gap. Under GenAge's own rules it would probably be a pro-longevity orthologue, and then it would not count as "novel" in this pipeline.
      - **Caveats:** effects are modest; panel c tests about 35 genes without multiple-testing correction; the strains are sterile *fer-15;fem-1*; and RNAi against tandem/similar paralogues (*stdh-1*/*stdh-3* sit together on cosmid C06B3) may knock down more than one gene (not verified).
    - **Worm *let-767*** (best hit from the worm side only). The main *C. elegans* 3-ketoacyl-CoA reductase; it rescues the yeast reductase mutant ([Entchev et al. 2008](https://doi.org/10.1074/jbc.M800965200)). It is essential for development ([Kuervers et al. 2003](https://doi.org/10.1007/s00438-003-0900-9)). RNAi blocks the ER unfolded protein response and severely reduces survival on tunicamycin ([Garcia et al. 2023](https://doi.org/10.7554/eLife.83884); full text read, no unstressed lifespan). It is not among the reported hits of Hansen 2005, Curran & Ruvkun 2007, Murphy 2003 or Sinha 2014. Those are hits-only tables, so "tested negative" and "not tested" cannot be told apart.
    - **Yeast *IFA38*.** Viable deletion with fitness and growth defects; no lifespan phenotype annotated in Alliance/SGD.
    - **Mouse *Hsd17b12*.** Knockout is embryonic lethal (Alliance/MGI), so no adult lifespan data exist.
    - **Direction across orthologues.** Fly and worm knockdowns both shorten lifespan, pointing to **pro-longevity**. That is against the model's lean (P(pro) = 0.30), the second lead after NLGN1 where independent evidence contradicts a direction call. Summary table: [results/hsd17b12_orthologue_evidence.csv](results/hsd17b12_orthologue_evidence.csv).
    - **Not checked:** WormBase phenotype curation (API blocked by a Cloudflare challenge), Hamilton et al. 2005 (supplement not retrievable; GenAge curates its 89 hits and lists none of these genes), and Lee et al. 2003 (supplement not found).
- **HIVEP3.** The top hypertension-associated differentially methylated region in 1,528 Korean adults, discussed as an NF-κB inhibitor linked to the chronic-inflammation hallmark of ageing ([GeroScience 2026](https://doi.org/10.1007/s11357-026-02433-2)). This is consistent with its 11 age-EWAS CpGs here.
- **NLGN1.** Lifelong calorie restriction up-regulates NLGN1 in an oligodendrocyte subpopulation of the ageing rhesus brain ([Aging Cell 2025](https://doi.org/10.1111/acel.70298)). That points towards *pro*-longevity, against the model's anti lean (P(pro) = 0.02). It is one more reason to treat direction calls as hypotheses.
- **PLPP3.** Up-regulated in aged pig ovaries, where it promotes granulosa-cell senescence, oxidative stress and ferroptosis ([Cells 2024](https://doi.org/10.3390/cells13171421)). That is anti-longevity-like; the model lean is uncertain (P(pro) = 0.32).
- **FIGN, ZFPM2, NCALD.** No direct ageing literature found beyond passing mentions in expression screens.

Searches: symbol(s) AND (aging OR ageing OR longevity OR lifespan OR frailty [OR senescence]) in title/abstract, plus targeted searches for HSD17B12 enzymology and ELOVL2–ageing. This is a screen, not a systematic review.

**Pathways** (Reactome, hypergeometric, BH q < 0.05; [results/reactome_enrichment.csv](results/reactome_enrichment.csv)):

- **Anti-leaning convergent candidates:** respiratory electron transport (q = 1e-6) and complex I biogenesis (q = 8e-4). This echoes the extension of worm lifespan by electron-transport-chain knockdown.
- **Pro-leaning candidates:** RUNX2 regulation (q = 4e-4), CRY/PER degradation, nuclear-receptor transcription and HIF prolyl-hydroxylation.
- **All convergent candidates:** circadian CRY:PER complex phosphorylation and degradation (q = 0.01–0.03), driven in part by PER3.
- **Model-only top 200:** dominated by the cytosolic ribosome (q ~ 1e-44). This is the known "reduced translation extends lifespan" axis rehashed through paralogues, which is why the convergence and family filters exist.

### GenAge label-curation audit (18/10/2026)

The worm labels come from GenAge, so I audited GenAge against the full result tables of four published *C. elegans* RNAi lifespan screens whose supplements are accessible: [Murphy et al. 2003](https://doi.org/10.1038/nature01789) (DAF-16 targets), [Hansen et al. 2005](https://doi.org/10.1371/journal.pgen.0010017) (genome-wide), [Curran & Ruvkun 2007](https://doi.org/10.1371/journal.pgen.0030056) (essential genes, adult-onset RNAi) and [Sinha & Rae 2014](https://doi.org/10.1371/journal.pone.0101970) (germline-less longevity).

**Extraction and checking.**
- Every tested clone (549 rows, including non-significant ones) was transcribed into [data/curation/](data/curation/) with the verbatim source row. Each table has a script in [scripts/curation/](scripts/curation/) that regenerates it from the raw supplement and fails if any number is not in its source row.
- Each extraction was checked independently: verbatim rows against the source text, Curran Table 1 rows against the original table image, and Hansen's cells against the .doc string table.
- Excluded:
  - Murphy panel f, which duplicates panel k;
  - Sinha Table S8, a pathogen-survival assay rather than lifespan;
  - combined-clone RNAi;
  - the *daf-2*/*daf-16*/*eri-1* controls;
  - Hansen's "appeared unhealthy" trials.
- Clones were mapped to WormBase genes through NCBI gene_info. 9 rows did not resolve (combined clones, retired or typo'd names such as ZK355.E).

**Extraction validity.** Where a gene *is* in GenAge, the extracted direction agrees with GenAge for 101 of 106 genes (95%). The 5 disagreements (*fat-4*, *ins-18*, *mdl-1* pro vs GenAge anti; *inf-1*, *mcm-2* anti vs GenAge pro) are context-dependent effects in different backgrounds, not transcription errors.

**What GenAge leaves out** ([results/genage_audit_summary.json](results/genage_audit_summary.json), [results/genage_audit_worm_genes.csv](results/genage_audit_worm_genes.csv)):

| Significant RNAi effect (p < 0.05) | Genes | In GenAge | Missing |
|---|---|---|---|
| Extends lifespan ("anti-longevity") | 109 | 99 | **10 (9%)** |
| Shortens lifespan ("pro-longevity") | 47 | 9 | **38 (81%)** |
| Both, in different trials | 8 | 7 | 1 |

- **The gap is direction-biased and concentrated in Murphy 2003.** All 25 DAF-16 class-2 genes whose RNAi extended lifespan are listed. 52 of the 59 significant class-1 results, where RNAi *shortened* *daf-2* longevity, are not.
- **Likely reason:** curators discount "RNAi shortens lifespan" because it can reflect general sickness. That is a defensible policy, but it means GenAge's pro-longevity labels are under-sampled relative to its anti-longevity labels, and the pro/anti model (Task B) learns from that skew.

**Impact on this project** ([results/genage_audit_human_impact.csv](results/genage_audit_human_impact.csv)):
- **New labels:** 49 missing worm genes map to 45 human orthologues. 25 of those are already labelled via other orthologues; **20 would become newly labelled** (14 with strong worm evidence, i.e. significant in ≥ 2 trials or p ≤ 0.001). Several come in paralogue families from one worm gene: *aqp-1* → AQP3/7/9/10, and *cyp-35B1* → five CYP2 genes at only 3/9 orthology algorithms.
- **Hold-out ranking:** the current model never saw these 20 genes as labels, so they are a natural hold-out set. It ranks them only weakly above other unlabelled genes: AUROC 0.58 (95% CI 0.44–0.72), Mann-Whitney p = 0.09, 1 in the top 500 vs 0.6 expected. The label-free human evidence does not separate them at all (AUROC 0.46).
- **Hold-out direction:** 15 of the 20 are pro-longevity by the worm evidence, but the model's direction score runs backwards (AUROC 0.32, 95% CI 0.05–0.65). The interval is wide, but the sign matches the HSD17B12 and NLGN1 cases. Direction calls trained on GenAge are likely biased towards "anti".
- **Novel candidates:** of the 100 convergent novel candidates, only **HSD17B12** is an uncurated positive (worm *stdh-1*/*stdh-2*, pro). Everything else on the list remains novel with respect to these four screens.

**Scope.** Four screens with accessible full tables. Hamilton et al. 2005 and Lee et al. 2003 supplements could not be retrieved, and GenAge also curates many single-gene papers not covered here, so these numbers describe these screens, not GenAge as a whole.

#### Retraining with audit-augmented labels (18/10/2026)

**Setup.** The 48 audit worm genes missing from GenAge (38 pro, 10 anti; the one conflicting gene excluded) were added as GenAge-style labels, and the whole pipeline was rerun into [results/augmented/](results/augmented/) (`LMO_RESULTS=results/augmented uv run python scripts/run_pipeline.py --augment-labels`). The baseline rerun from the same code reproduced every committed metric exactly. Comparison: [scripts/compare_labels.py](scripts/compare_labels.py) → [results/augmented/comparison.json](results/augmented/comparison.json).

**Label changes.**
- 20 human genes became newly labelled.
- 20 existing *anti* labels became *conflicts*, because an audit "pro" orthologue tied them, and so dropped out of direction training.
- Net: pro 420 → 435, anti 719 → 704; the pro share of direction labels went from 0.37 to 0.38.

| Metric | Baseline | Augmented |
|---|---|---|
| Task A AUROC, gene-level / community CV | 0.770 / 0.711 | 0.772 / 0.710 |
| Task A, invertebrate → mouse transfer | 0.653 (0.60–0.70) | 0.673 (0.62–0.72) |
| **Direction on the same 1,119 genes** (out-of-fold) | 0.769 (0.74–0.80) | 0.774 (0.75–0.80) |
| Direction on the same 120 mouse-supported genes | 0.635 (0.53–0.73) | 0.640 (0.53–0.74) |
| Direction, community CV | 0.602 ± 0.036 | 0.556 ± 0.042 |
| Direction, invertebrate → mouse transfer | 0.515 (0.41–0.61) | 0.468 (0.37–0.57) |
| Audit genes' direction | 0.32 zero-shot | 0.68 out-of-fold |

**Reading.**
- **No measurable effect.** Adding 20 genes (+1.7%) does not change performance on any like-for-like comparison: all differences sit well inside the intervals.
- **The audit-gene jump is expected.** They are now training labels. It is partly inflated, because paralogue families (four aquaporins, five CYP2s) put a sibling in each training fold.
- **The direction problem is not fixed.** The skew GenAge's curation introduces is still there.
- **Direction calls shift slightly towards pro.** Mean P(pro) over unlabelled genes rises from 0.397 to 0.416. Contested leads move towards pro: HSD17B12 0.30 → 0.45, PLPP3 0.32 → 0.50, NLGN1 0.02 → 0.10.

**Candidates.**
- **Overlap:** 75 of the top 100 are shared. HSD17B12 leaves the list (it is now a labelled pro-longevity gene).
- **Who moves:** most of the 25 swaps involve genes that were already fragile (robustness 2–3 of 4).
- **The leads hold:** FIGN, NCALD, HIVEP3 and ZFPM2 stay in the top 100 and survive all four layer drops in both runs. HIVEP3 rises from rank 22 to 4; ZFPM2 falls from 30 to 72.

**Decision.** The GenAge-only run stays primary: its labels have a single documented provenance, and the augmentation does not change model quality. The augmented outputs are kept as a sensitivity analysis. HSD17B12 should be described as "pro-longevity in worm screens but uncurated", not as novel. Correcting the pro/anti imbalance would need more than these 20 genes, e.g. re-weighting or a curation pass over many more screens.

### Class reweighting for the direction model (18/10/2026)

GenAge direction labels are 37% pro, mouse-supported genes are 62% pro, and the audit found pro results under-curated. So I retrained Task B with `class_weight="balanced"`, for both gradient boosting and logistic regression, and evaluated four ways:
- gene-level CV;
- community-held-out CV;
- invertebrate → mouse transfer;
- a zero-shot hold-out of the 20 audit-only genes (15 pro).

Script: [scripts/direction_reweighting.py](scripts/direction_reweighting.py); results: [results/direction_reweighting/](results/direction_reweighting/).

| Setting (n, observed pro share) | AUROC, unweighted → balanced | Balanced accuracy at 0.5 | Mean P(pro) |
|---|---|---|---|
| Gene-level CV (1,139, 0.37) | 0.770 → 0.772 | 0.667 → 0.690 | 0.35 → 0.40 |
| Community CV (1,139, 0.37) | 0.606 → 0.609 | 0.548 → 0.558 | 0.36 → 0.42 |
| Invertebrate → mouse (120, 0.62) | 0.515 → 0.515 | 0.522 → 0.480 | 0.42 → 0.49 |
| Audit hold-out (20, 0.75) | 0.440 → 0.400 | 0.600 → 0.633 | 0.29 → 0.36 |

(Gradient boosting shown; logistic regression behaves the same way. Mouse transfer balanced accuracy 0.564 → 0.464; audit 0.433 → 0.300.)

**Reading.**
- **Reweighting moves probabilities, not ranking.** AUROC is unchanged in every setting, and candidate P(pro) ranks correlate at Spearman 0.97 between the weighted and unweighted models.
- **It helps only within the GenAge label distribution.** It shifts P(pro) towards pro and slightly improves balanced accuracy there, but not on the two out-of-distribution tests. On mouse transfer and the audit hold-out the ranking is at or below chance, so no recalibration can produce correct calls.
- **The failure is a transfer problem, not imbalance.** The features carry little direction signal that generalises across species and curation sources.

**Decision.** Keep the unweighted model. The candidate `direction_lean` already uses a threshold relative to the label prior (±0.15), which achieves the same shift without pretending the classes are balanced in nature. Reweighted P(pro) for the leads is in `results/direction_reweighting/candidate_p_pro_by_variant.csv`. RUNX2, FIGN, HIVEP3 and ZFPM2 are pro under every variant. NLGN1 stays anti, contradicting its calorie-restriction literature. HSD17B12 and NCALD cross 0.5 only under balanced weighting.

### eQTL colocalisation direction evidence for the leads (18/10/2026)

**Method.** Direction from ageing omics and model organisms does not transfer (above), so I asked human genetics directly. At a lead's GWAS locus, Open Targets reports colocalising QTLs and `betaRatioSignAverage` = sign(β_GWAS / β_QTL): +1 means the trait-raising allele also raises the gene's expression. Combined with the trait's orientation (+1 if higher is better, e.g. longevity; −1 if worse, e.g. frailty), this gives a direction:
- **Pro:** the allele that improves ageing *raises* expression.
- **Anti:** the allele that improves ageing *lowers* expression.

**Rules.**
- Only eQTL, single-cell eQTL and pQTL colocalisations count, with H4 ≥ 0.8 and a non-zero sign. Splicing and transcript-usage QTLs don't say whether more of the product is better.
- A lead gets a call when ≥ 80% of its usable colocalisations agree.

Code: [src/lmo/coloc.py](src/lmo/coloc.py), [scripts/run_coloc.py](scripts/run_coloc.py); results: `results/coloc_*.csv`.

**Checking trait orientation.** This is where a sign error would silently invert every call, so each GWAS study's coding was checked against anchor variants with a known harmful allele ([results/coloc_orientation.csv](results/coloc_orientation.csv)):
- **Direct anchors:** APOE ε4 (rs429358, or its tag rs769449-A), APOE ε2 (rs7412), MC1R red-hair alleles (photo-ageing).
- **Exposure anchors:** GWAS-Catalog alleles that raise BMI, lower education, or raise coronary artery disease or type 2 diabetes risk. The pleiotropic APOE region is excluded, because ε4 lowers BMI.

The checks matter:
- The "Longevity" GWAS of [Wright et al. 2019](https://pubmed.ncbi.nlm.nih.gov/31484785/) is a prospective Cox analysis, and a naive BMI anchor at APOE appeared to show it was coded "higher = death". The APOE ε4 tag (β = −0.058, p = 6e-74) confirms higher = longer life.
- An initial disease-anchor parse misread log-odds betas as odds ratios below 1. Fixed: the "unit increase/decrease" text is used when present.

| GWAS study | Coding (+1 = higher is better) | Anchor check |
|---|---|---|
| Longevity (Wright 2019) | +1 | confirmed (APOE ε4 tag) |
| Frailty factors 2, 3, 4 (Foote 2025) | −1 | confirmed (1/1, 11/12, 17/19) |
| Frailty factor 1 (Foote 2025) | −1 | no anchors; inherited from sibling factors in the same genomic-SEM model |
| BioAge (Lin 2021) | −1 | confirmed (APOE ε2) |
| Youthful appearance (Roberts 2020) | +1 | mixed: MC1R agrees, one diabetes anchor does not |
| Frailty index (Atkins 2021) | −1 | **unverified** (definition only) |

**Results** ([results/coloc_direction_summary.csv](results/coloc_direction_summary.csv)):

| Lead | Usable colocalisations (pro / anti) | Tissues, eQTL projects | Other genes colocalising at the locus | Colocalisation direction | Model lean (P(pro)) |
|---|---|---|---|---|---|
| **ZFPM2** | 4 / 28 | 19, 5 | none | **anti** | pro (0.84) |
| **HSD17B12** | 5 / 1 (3 loci: longevity, frailty factors 2 and 3) | 6, 5 | lncRNA ENSG00000246250; ACCS at the longevity locus | **pro** | uncertain (0.30) |
| HIVEP3 | 0 / 1 (one T-cell single-cell eQTL) | 1, 1 | SLFNL1-AS1 | anti (weak) | pro (0.84) |
| NLGN1 | 1 / 2 (testis, brain; frailty-index coding unverified) | 2, 2 | none | mixed | anti (0.02) |
| RUNX2 | 5 strong colocalisations, all mixed-sign | — | none | none | pro (0.88) |
| FIGN, NCALD, PLPP3 | no QTL colocalisation for the gene at its own locus | — | — | none | — |

**Reading.**
- **ZFPM2: a clean, gene-specific anti signal.** At the frailty factor 4 (metabolic problems) locus, the frailty-raising allele raises ZFPM2 expression across 19 tissues and 5 independent eQTL resources, and no other gene colocalises there. Human genetics therefore points to **lower ZFPM2 expression being beneficial**, which contradicts the model's pro lean.
- **HSD17B12: three converging lines of pro evidence.** The colocalisations (5 of 6), the worm *stdh-1*/*stdh-2* RNAi lifespan results and the fly *spidey* knockdown all agree. The caveat is that a lncRNA (and, at the longevity locus, ACCS) colocalises too, so this assumes HSD17B12 is the causal gene, which L2G supports (0.45–0.81).
- **Calls are possible for only 2 of 8 leads.** Most leads have no colocalising eQTL for their own gene, or only mixed-sign ones.
- **Model leans versus human genetics.** Where the two can be compared, the model's direction lean was contradicted once (ZFPM2) and not supported once (HSD17B12 "uncertain"), which fits everything above about direction calls.

#### Across all 100 convergent candidates (18/10/2026)

**Setup.** The same method was run for every convergent candidate, plus a **calibration set** of the 1,139 genes with a GenAge pro/anti label. Script: [scripts/run_coloc_candidates.py](scripts/run_coloc_candidates.py); results: [results/coloc_candidates/](results/coloc_candidates/).

**Evidence tiers.**
- **Strong:** ≥ 10 signed colocalisations across ≥ 2 QTL projects, all from orientation-checked studies.
- **Moderate:** ≥ 3 signed colocalisations across ≥ 2 projects.
- **Weak:** the rest.

**The orientation check excluded three studies.** Three parental-longevity "attained age" GWAS (GCST006696, GCST006697 Martingale residuals, GCST006701) were **contradicted by all 15 of their anchors**: they are coded so that higher means *earlier* death. They were dropped automatically; used naively, they would have inverted every call they touched.

**Coverage is thin.**
- **Candidates:** 71 of 100 have no QTL colocalisation for the gene at its own GWAS loci, 15 have only mixed-sign or unusable ones, and **14 get a direction**: 5 strong, 3 moderate, 6 weak.
- **Calibration set:** only 15 of 1,139 labelled genes get a direction, and none reaches the strong tier.

| Candidate (rank) | Colocalisation direction | Tier | Signed colocalisations (pro / anti) | Tissues, projects | Model lean (P(pro)) |
|---|---|---|---|---|---|
| HOXD3 (11) | pro | strong | 9 / 1 | 6, 3 | pro (0.59), agrees |
| ZFPM2 (30) | anti | strong | 4 / 28 | 19, 5 | pro (0.84), **disagrees** |
| RIMKLB (33) | pro | strong | 19 / 3 | 12, 9 | anti (0.11), **disagrees** |
| MRAS (97) | anti | strong | 2 / 14 | 13, 8 | uncertain (0.41) |
| SDCCAG8 (99) | anti | strong | 1 / 38 | 23, 14 | pro (0.59), **disagrees** |
| ASPA (9) | anti | moderate (PhenoAge acceleration; orientation unverified) | 0 / 15 | 11, 2 | anti (0.17), agrees |
| HSD17B12 (31) | pro | moderate | 5 / 1 | 6, 5 | uncertain (0.30) |
| MRPS22 (64) | anti | moderate (facial wrinkles; orientation unverified) | 0 / 48 | 19, 5 | uncertain (0.26) |

Weak calls, each from one or two colocalisations: FST, ASL, HIVEP3 and ADK anti; ITGAX and BAG5 pro. Other genes colocalising at each locus are listed in `locus_specificity_candidates.csv`. ZFPM2, MRAS and ASPA are the only gene-specific loci among the stronger calls.

**Reading.**
- **The method cannot be validated against GenAge.** On the 15 labelled genes with a call, colocalisation direction agrees with the GenAge label 7 times (Fisher OR 0.8, p = 1.0). Either human expression direction and model-organism knockdown direction capture different biology, or n is too small to tell.
- **The model's leans and human genetics do not line up either.** Of the 4 strong calls where the model takes a side, the two agree once (HOXD3). Across all 14 calls, model P(pro) versus colocalisation direction gives AUROC 0.31 (95% CI 0.00–0.70).
- **Neither source can serve as ground truth for direction.** They mostly disagree, and with n this small, that is all the comparison can show.

**What this adds to the leads.**
- **Strong, gene-specific human-genetic direction calls:** ZFPM2 (anti), MRAS (anti), RIMKLB (pro), HOXD3 (pro), SDCCAG8 (anti). These are the candidates where a perturbation experiment has a directional hypothesis grounded in human data.
- **HSD17B12 (pro):** the only candidate where human colocalisation and model-organism knockdowns agree.

## Limitations

- **Positive-unlabelled labels.** GenAge covers a small, biased sample of tested genes, so genuine longevity genes sit among the "negatives". Scores rank genes; they are not probabilities.
- **Orthology loss.** 564 of 1,589 directional model genes have no confident human orthologue (Alliance, best score with ≥ 3 algorithms). *S. pombe* (58 genes) is not in Alliance and was dropped.
- **GWAS gene assignment.** L2G is a prediction, not proof of causality, and 25 of 107 studies (29% of ageing-trait associations) still use positional mapping. L2G results depend on the Open Targets release (26.09 here; responses are cached). The ageing family is dominated by telomere-length and frailty GWAS.
- **GTEx ages are open-access 10-year brackets** (midpoints used). Post-mortem tissue carries death-circumstance confounding, partly handled with the Hardy-scale covariate. The cross-tissue Stouffer meta-z treats tissues from the same donors as independent, so it is a ranking statistic, not a calibrated test.
- **Methylation.**
  - **Sparse clocks:** clock CpGs are sparse (one CpG per correlated block).
  - **Blood-dominated EWAS:** most age-EWAS analyses are whole blood, so cell-composition shifts with age can masquerade as gene-level change.
  - **No direction:** CpG-to-gene direction is not inferable from methylation alone.
- **Plasma proteome coverage** is limited to the ~2,750 genes on SomaScan.
- **Direction is the weakest output.** Treat pro/anti leans as hypotheses for experiments, not findings. The NLGN1 and HSD17B12 evidence contradicts two leans, and the curation audit shows GenAge under-samples "RNAi shortens lifespan" (pro-longevity) results, which likely biases calls towards anti.
- **Ranking volatility.** Adding a layer reshuffles the list. Prefer candidates with `robust_loo_top100` = 4.
- **Literature check is a screen.** Abstracts of the leads were read; the remaining 90+ candidates have PubMed counts only.

## Reproduce

```bash
uv sync
bash scripts/download_data.sh          # ~3.7 GB, public summary data only
uv run python scripts/run_pipeline.py  # ~10 min on 32 cores (+5 min GTEx regressions and ~2 min Open Targets fetch on first run)
uv run python scripts/annotate_candidates.py
uv run python -m lmo.figures
uv run python scripts/run_audit.py      # GenAge curation audit (uses data/curation/)
uv run python scripts/run_coloc.py      # eQTL colocalisation direction for the leads
uv run python scripts/run_coloc_candidates.py   # ... for all 100 candidates + calibration
uv run pytest
```

| Path | Contents |
|---|---|
| `src/lmo/labels.py` | GenAge → human orthologue labels; held-out validation sets |
| `src/lmo/layers/` | One module per omics layer; `opentargets.py` fetches and caches L2G credible sets |
| `src/lmo/integrate.py` | Feature matrix, label-free evidence score |
| `src/lmo/coloc.py`, `scripts/run_coloc.py` | eQTL/pQTL colocalisation direction evidence with anchor-checked trait orientation |
| `scripts/run_coloc_candidates.py` | Colocalisation direction across all 100 candidates plus a GenAge calibration set |
| `scripts/direction_reweighting.py` | Class-reweighting experiment for the direction model |
| `src/lmo/model.py` | Fold-safe CV, propagation, transfer tests |
| `src/lmo/audit.py`, `scripts/run_audit.py` | GenAge label-curation audit against worm RNAi screens |
| `data/curation/`, `scripts/curation/` | Transcribed screen tables (with verbatim rows) and the scripts that rebuild them |
| `src/lmo/evaluate.py` | Univariate tests, external validation, enrichment, bootstrap, leave-one-layer-out robustness |
| `results/metrics.json` | All headline metrics |
| `results/gene_scores.parquet` | Every protein-coding gene: model scores, evidence, labels, family flags |
| `results/all_unlabelled_scored.csv.gz` | All 17,096 unlabelled genes with full evidence |
| `results/opentargets_coverage.csv` | Credible-set coverage of each selected GWAS study |

## Methods and the Monash Master of Health Data Analytics

| Method in this project | Unit |
|---|---|
| Orthology mapping, GWAS locus-to-gene fine-mapping (L2G), CpG annotation, EWAS integration, interactome analysis, Reactome enrichment | BMS5021 Bioinformatics |
| Covariate-adjusted OLS per gene and tissue (age + sex + Hardy scale + RIN + ischaemic time) | EPM5027 Regression Modelling I |
| Closed-form QR solution for 56k genes × 46 tissues; random walk with restart as a Markov chain fixed point | EPM5026 Mathematical Foundations |
| Mann-Whitney tests, Benjamini-Hochberg FDR, Stouffer combination, hypergeometric tests, bootstrap CIs | EPM5003 Statistical Inference |
| Gradient boosting vs penalised logistic regression, positive-unlabelled learning, nested and grouped CV, permutation importance, ablation, leave-one-layer-out robustness | ETC5250 Machine Learning |
| Separating correlational ageing markers from causal evidence (fine-mapped GWAS, MR-derived CausAge/DamAge/AdaptAge clocks); leakage and ascertainment reasoning | EPM5018 Causal Inference |
| Confounding by death circumstance in post-mortem tissue and by cell composition in blood EWAS; selection bias in candidate-gene studies; external validity across species | MPH5040 Introductory Epidemiology |
| Interpreting senescence, frailty, telomere, lipid-elongation and mitochondrial findings | EPM5030 Human Health and Disease Processes |
| Harmonising 17 sources to HGNC symbols with unambiguous previous-symbol/alias rescue | FIT5196 Data Wrangling |
| Python package design, streaming a 1.6 GB matrix and an 8M-row EWAS file in chunks, cached GraphQL client | FIT9136 Python |
| End-to-end analysis pipeline and figures | ETC5510 Data Analysis, EPM5029 Health Data Analytics |
| Locked environment (uv), scripted downloads, unit tests, version control | ETC5513 Collaborative and Reproducible Practices |

## Data sources

All inputs are public, summary-level resources; no individual-level data are used or stored.

- HAGR: GenAge, GenDR, LongevityMap, CellAge and the ageing signatures (de Magalhães lab)
- NHGRI-EBI GWAS Catalog
- Open Targets Platform 26.09 (credible sets and locus-to-gene predictions)
- EWAS Catalog
- GTEx v8
- STRING v12
- Alliance of Genome Resources orthology
- HGNC
- gnomAD v4.1
- Reactome
- Lehallier et al. 2019, *Nat Med*
- Argentieri et al. 2024, *Nat Med*
- biolearn clock coefficients (Horvath, Hannum, Lin, Zhang, PhenoAge, DunedinPACE, GrimAge v2, Ying et al. 2024)
- Zhou-lab InfiniumAnnotation
- PubMed via NCBI E-utilities (novelty counts and literature check)
