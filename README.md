# Multi-omics integration for human longevity genes

[![CI](https://github.com/prashorstmeas/longevity-multiomics/actions/workflows/ci.yml/badge.svg)](https://github.com/prashorstmeas/longevity-multiomics/actions/workflows/ci.yml)

Prioritising novel pro- and anti-longevity human genes by integrating human genetics, transcriptomics,
epigenomics, plasma proteomics, functional-genomic constraint and the interactome, anchored to
experimentally manipulated longevity genes from model organisms.

**Author:** Prashorst (Eric) Meas

---

## Summary

| Question | Answer (re-run after audit fixes, 07/12/2026) |
|---|---|
| Can the integrated model find longevity genes? | AUROC 0.78 ± 0.01 (gene-level CV); **0.73 ± 0.02 with same-orthologue paralogues held out**; **0.71 ± 0.06 when whole network communities are held out** (vs 0.65 ± 0.02 gene CV and 0.63 ± 0.03 community CV for omics-only). AUPRC 0.26 at 7.2% prevalence. |
| Which layers carry the signal? | Mostly the interactome (guilt-by-association, permutation ΔAUROC 0.200), then LoF/missense constraint (0.021). Human ageing omics layers add little *for predicting model-organism labels* (permutation ΔAUROC ≤ 0.010). |
| Do human ageing signals align with model-organism longevity genes? | Only weakly, and **in proportion to evolutionary distance**: label-free human evidence AUROC 0.611 (mouse) > 0.561 (fly) > 0.522 (worm) > 0.493 (yeast). |
| Can pro vs anti direction be predicted? | Within gene-level CV 0.79 ± 0.02 (regularised HGB; LogReg 0.77 ± 0.03), but 0.69 ± 0.05 with paralogues held out, 0.58 ± 0.04 with communities held out, and **0.56 (95% CI 0.46–0.67) when transferring invertebrate labels to mouse**. Direction calls remain low-confidence hypotheses. |
| Do novel candidates validate on held-out evidence? | Yes for "longevity-relevant", not direction. On GenAge-human genes with strictly non-model mammal/human/cell evidence (`n = 19`, never used for training), the convergence ranking puts 5 in its top 500 versus 0.57 expected (AUROC 0.78, one-sided p = 1.1e-5; label-free AUROC 0.69). |
| Are the leads robust to which evidence layer is included? | 12 of the top 100 stay in the top 100 whichever of the four human evidence layers is dropped; 56 survive at least three of the four drops. |

The main output is a ranked list of **convergent novel candidates**
([results/novel_candidates_convergent_top100.csv](results/novel_candidates_convergent_top100.csv)).
Each candidate scores highly on both a conserved-mechanism prior and independent human ageing multi-omics evidence. Each is absent from GenAge (human and models), GenDR, CellAge (all entries, including "Unclear") and significant LongevityMap entries, and is not in an HGNC gene family whose members are already labelled.

![Convergent evidence](figures/fig5_convergence.png)

## Design

```
                 LABELS (training)                          FEATURES (human, genome-wide)
GenAge models (yeast/worm/fly/mouse)        Genomics       GWAS Catalog: longevity family (parental lifespan,
  pro / anti-longevity                                     longevity, healthspan) and ageing family (epigenetic
        │  ID/synonym normalisation                        age acceleration, frailty, telomere length, ...).
        │  + Alliance orthology                            Loci assigned to genes by Open Targets L2G fine-mapping
        ▼  (best score, >= 3 algorithms)                   (82 of 106 studies); positional fallback for the rest
1,281 human genes: 444 pro, 798 anti,       Transcriptome  GTEx v8: per-tissue age regression, 46 tissues
  39 conflicting                                           Palmer 2021 cross-species ageing signature
Universe: 17,849 conserved genes                           CellAge senescence signature
  (could have been labelled)                Epigenome      Genes carrying CpGs of 11 DNAm clocks
                                                           (chronological / mortality / Ying CausAge, DamAge, AdaptAge);
                                                           EWAS Catalog adult age EWAS (16 analyses, p < 1e-7)
                                            Proteome       Lehallier 2019 SomaScan age effects (2,753 genes,
                                                           mean z across duplicate aptamers);
                                                           Argentieri 2024 UKB ProtAge proteins (204/204 mapped)
                                            Constraint     gnomAD v4.1 MANE Select / canonical LOEUF, pLI, missense z
                                            Interactome    STRING v12 with text-mining REMOVED (score >= 0.7);
                                                           RWR propagation from training-fold seeds only
```

**Task A (longevity gene vs unlabelled)** is positive-unlabelled learning. Unlabelled genes are mostly untested, so AUROC and AUPRC are lower bounds. **Task B** is pro vs anti among labelled genes. Task A uses histogram gradient boosting (`hgb`); Task B uses a shallower, more heavily regularised HGB (`max_iter=150, max_leaf_nodes=7, l2_regularization=5.0`) to prevent small-sample overfitting, with penalised logistic regression (`logreg`) as an interpretable comparator. Validation uses 5-fold × 3 repeated stratified CV, and every gene gets an out-of-fold score (with unlabelled/outside genes scored by the mean of the 15 fold models).

### Leakage controls (the part that matters most)

1. **Fold-safe and group-safe network propagation.** Random-walk-with-restart scores are recomputed in every outer fold from training seeds only. Training genes get their own scores from an inner 5-fold split (matching the outer grouping when paralogues or communities are held out, so training genes see the same seed-free neighbourhood as test genes), so a gene's label or held-out module never seeds its own feature. Unit tests enforce this ([tests/test_core.py](tests/test_core.py)).
2. **No literature-derived edges.** STRING combined scores are rebuilt from the non-text-mining channels, using STRING's own prior-correction formula. Co-mention in the ageing literature would otherwise leak "already studied" into a novelty search.
3. **Curated candidate-gene resources are excluded from the primary model.** LongevityMap and CellAge rest on hypothesis-driven studies, and their gene choice was often informed by model-organism results. They appear only in a sensitivity analysis, where they added +0.004 AUROC.
4. **Training universe restricted to conserved genes.** Without this, the model would learn "has an orthologue" rather than "regulates longevity".
5. **Paralogue-held-out and community-held-out CV.** Human paralogues sharing a model orthologue (1,932 multi-gene groups, largest 25) and whole STRING Louvain communities are each held out together in both outer and inner RWR folds. This separates paralogue inheritance and shared-complex guilt-by-association (e.g. cytosolic ribosome) from cross-module generalisation.
6. **Cross-species transfer test.** Train on yeast/worm/fly only, test on mouse-supported genes.

### Candidate selection

- `convergence_score` = √(model-score percentile × label-free human-evidence percentile).
- Within each human evidence layer, strictly positive/significant ageing hits are ranked on (0, 1] (`_pct_nonzero`, with non-hits scored 0.0), so sparse GWAS hits with weak L2G do not jump above the 90th percentile by zero inflation. Epigenomics uses empirical-Bayes probe-density shrinkage (`count / (n_probes + median_probes)`). Proteomics ranks within the 2,753 SomaScan-measured proteins with |z| ≥ 1.96; unmeasured proteins stay `NaN` for per-layer evaluation and fill as 0.0 in the four-layer mean so measured-null proteins suffer no `/4` vs `/3` denominator penalty. ProtAge membership is a model feature but is not part of the label-free score.
- Candidates must reach the top quartile (`≥ 0.75`) of significant human evidence in at least one layer.
- `family_already_labelled` flags genes where **any** HGNC group they belong to has ≥ 2 other labelled members and ≥ 20% of other members labelled. These are excluded from the convergent list. In the unfiltered model-only top 100, 60 genes had this flag (mostly ribosomal proteins and Pol II subunits).
- `robust_loo_top100` (0–4) counts how many leave-one-evidence-layer-out rankings keep the gene in the top 100. Each variant drops genomics, transcriptomics, epigenomics or proteomics from the label-free mean and recomputes the convergence score.
- `pubmed_gene_context_ageing` counts PubMed records with the symbol, an ageing term **and** a gene-context word (gene, protein, expression, mutation, variant, knockout, knockdown). `pubmed_symbol_ambiguous` flags symbols with ≥ 10 total PubMed hits where fewer than 30% have gene context (`ASL`, `BID`, `CS`, `CAD` in the current top 100), so truly unstudied 0-hit symbols are never misflagged.

## Results

![Phylogenetic gradient](figures/fig1_species_gradient.png)

**Human ageing omics and model-organism longevity genes are largely different gene sets.** Genes that change with age in human tissues, plasma or methylation are only weakly enriched for genes whose manipulation changes lifespan. The enrichment that does exist decays monotonically with evolutionary distance (mouse 0.611 > fly 0.561 > worm 0.522 > yeast 0.493), consistent with lineage-specific longevity biology. Evaluating plasma proteomics strictly within SomaScan-measured proteins (removing platform-selection confounding) shows the same pattern for vertebrates/flies vs worms (mouse 0.591, fly 0.592, worm 0.464, yeast 0.526).

![CV performance](figures/fig2_cv_performance.png) ![Layer importance](figures/fig3_layer_importance.png)

The supervised signal is dominated by the interactome. Holding out same-orthologue paralogues drops Task A from AUROC 0.776 to 0.729 (−0.046), and holding out whole Louvain communities drops it further to 0.711 (omics-only drops from 0.653 to 0.634). The interactome therefore adds +0.122 AUROC on gene-level CV and +0.077 with communities held out. The omics-only signal is carried mostly by gnomAD constraint (now properly using MANE Select / canonical transcripts) and GTEx expression breadth.

Within labelled genes, pro-longevity genes have lower network degree (Mann-Whitney AUC 0.422, q = 1.5e-4) and are more often **up**-regulated with age in GTEx (`gtex_n_tissues_up` AUC 0.571, q = 4.6e-4; `gtex_age_meta_z` AUC 0.568, q = 7.7e-4). They also carry slightly stronger fine-mapped ageing-GWAS signals (`gwas_ageing_l2g_max` AUC 0.530, q = 0.008). That pattern fits compensatory up-regulation of protective pathways.

![Direction transfer](figures/fig4_direction_transfer.png)

### Fine-mapping the GWAS layer (Open Targets L2G)

`MAPPED_GENE` in the GWAS Catalog is positional. The genomics layer uses Open Targets locus-to-gene (L2G) scores for every selected study that has fine-mapped credible sets: 82 of 106 studies (excluding disease-specific `GCST008748`, epigenetic age acceleration in alcohol use disorder) and 1,360 genome-wide-significant loci, covering 96.7% of longevity and 70.8% of ageing-trait associations. The remaining associations fall back to positional genes, with the weight split across them. L2G changes *which* gene is credited, even though Task A AUROC barely moves (0.776 vs 0.772 positional), because genomics carries little of the supervised signal:

- **APOE locus:** APOE L2G 0.98, versus TOMM40 0.29 and APOC1 0.36.
- **6q26:** LPA 0.92, versus PLG 0.41.
- **9p21:** CDKN2B 0.53, versus CDKN2A 0.22.
- **12q24:** SH2B3 0.98, versus ATXN2 0.07 for longevity.
- **Only 26 of the 87 positional longevity genes** reach L2G ≥ 0.5.

### Age EWAS layer

The 11 clocks give only a few hundred genes. The EWAS Catalog's adult chronological-age EWAS (16 analyses: whole blood, breast, monocytes, T cells, colon/rectum, lung; childhood and foetal analyses excluded) add 3,602 genes with at least one CpG at p < 1e-7. Missing `beta` entries (`"-"`, 21.5% of merged rows, from Reynolds et al. monocytes and T cells) are preserved as `NaN` rather than treated as hypomethylated. Sanity check: the canonical age-hypermethylated genes ELOVL2, FHL2, KLF14 and TRIM59 replicate in 10–14 analyses (91–100% hypermethylated), and EDARADD is 100% hypomethylated across 4 analyses.

### Top convergent novel candidates

- **`rank`:** position by `convergence_score`. The table lists the top 20 unambiguous symbols (skipping `ASL` at rank 3, flagged `pubmed_symbol_ambiguous`).
- **`robust`:** leave-one-layer-out survival in the top 100 (k of 4).
- **`p_long`:** out-of-fold model score, with its genome-wide percentile in brackets. At 7.2% base rate, `p_long` above 0.25 is already in the top 5%.
- **`human pct`:** percentile of the label-free human evidence.
- **Direction:** Task B lean (regularised HGB), with P(pro) in brackets; the prior P(pro) is 0.36. Treat it as a hypothesis.
- **`PubMed`:** gene-context ageing count. Bold marks ≤ 3 papers.

| Gene | rank | robust | p_long (pct) | human pct | Direction lean | Human omics evidence | Lead GWAS trait (gene weight) | PubMed |
|---|---|---|---|---|---|---|---|---|
| RUNX2 | 1 | 4/4 | 0.45 (0.991) | 0.995 | pro (0.82) | GTEx z=+9.1 (6 ↑, 0 ↓); 4 age-EWAS CpGs (2 analyses); 1 mortality-clock CpG | Youthful appearance (p=2e-9, L2G 0.70) | 431 |
| SOCS3 | 2 | 4/4 | 0.36 (0.980) | 0.997 | pro (0.66) | Plasma protein z=+10.1; 3 mortality-clock CpGs; 1 age-EWAS CpG; Palmer ↑ | – | 74 |
| FST | 4 | 4/4 | 0.29 (0.962) | 0.993 | uncertain (0.45) | GTEx z=+9.1 (8 ↑, 0 ↓); 1 age-EWAS CpG; down in senescence | Youthful appearance (p=3e-12, L2G 0.62) | 55 |
| **CHP1** | 5 | 4/4 | 0.28 (0.960) | 0.994 | anti (0.10) | GTEx z=−7.1 (0 ↑, 10 ↓); 2 age-EWAS CpGs (4 analyses); plasma protein z=+2.5 | – | **0** |
| SLIT2 | 6 | 3/4 | 0.44 (0.990) | 0.959 | pro (0.79) | GTEx z=+3.3 (7 ↑, 3 ↓); 1 age-EWAS CpG; down in senescence | Frailty, metabolic (p=1e-9, L2G 0.64) | 12 |
| GPX7 | 7 | 3/4 | 0.32 (0.973) | 0.973 | uncertain (0.22) | Plasma protein z=+4.2; 1 age-EWAS CpG; Palmer ↓ | – | 20 |
| **PLPP3** | 8 | 2/4 | 0.43 (0.989) | 0.956 | uncertain (0.29) | 2 age-EWAS CpGs; 1 chrono-clock CpG | Frailty, multimorbidity (p=9e-9, L2G 0.72) | **2** |
| GAD1 | 9 | 3/4 | 0.34 (0.976) | 0.958 | uncertain (0.27) | GTEx z=−4.2 (0 ↑, 2 ↓); 1 mortality + 1 causal-clock CpG | – | 15 |
| MCM4 | 10 | 3/4 | 0.27 (0.959) | 0.975 | pro (0.66) | GTEx z=−3.7 (2 ↑, 8 ↓); down in senescence | Leukocyte telomere length (p=2e-17, L2G 0.97) | 5 |
| USP10 | 11 | 3/4 | 0.29 (0.965) | 0.966 | anti (0.14) | GTEx z=−5.4 (0 ↑, 7 ↓); 1 age-EWAS CpG; chrono + mortality clock CpGs | – | 13 |
| **SYNE2** | 12 | 2/4 | 0.30 (0.967) | 0.965 | pro (0.58) | Plasma protein z=+5.6; 1 age-EWAS CpG | Youthful appearance (p=3e-14, L2G 0.56) | **2** |
| EPHX1 | 13 | 2/4 | 0.38 (0.984) | 0.947 | anti (0.07) | GTEx z=+5.8 (3 ↑, 0 ↓); 1 causal-clock CpG; Palmer ↑ | – | 6 |
| SLC29A1 | 14 | 3/4 | 0.40 (0.986) | 0.944 | anti (0.12) | GTEx z=+3.6 (6 ↑, 2 ↓) | – | 5 |
| PLCB1 | 15 | 3/4 | 0.26 (0.952) | 0.973 | uncertain (0.47) | GTEx z=−5.0 (1 ↑, 5 ↓); 1 age-EWAS CpG | Frailty, multimorbidity (p=4e-26, L2G 0.67) | 5 |
| ACACB | 16 | 3/4 | 0.44 (0.990) | 0.935 | pro (0.64) | GTEx z=+3.4 (2 ↑, 2 ↓); plasma protein z=−5.0; 1 age-EWAS CpG | – | 5 |
| ZBTB16 | 17 | 3/4 | 0.25 (0.948) | 0.975 | pro (0.55) | GTEx z=+6.9; 3 age-EWAS CpGs (3 analyses); 1 chrono + 2 mortality clock CpGs | – | 9 |
| **FANCE** | 18 | 4/4 | 0.21 (0.931) | 0.987 | anti (0.03) | Down in senescence; GTEx 3 ↑; 1 age-EWAS CpG | Frailty, multimorbidity (p=8e-11, L2G 0.37) | **2** |
| RPA2 | 19 | 4/4 | 0.19 (0.919) | 0.997 | pro (0.74) | GTEx 7 ↑, 2 ↓; 3 age-EWAS CpGs (8 analyses); 1 chrono-clock CpG | Telomere length PC1 (p=2e-14, L2G 0.97) | 7 |
| **H6PD** | 20 | 3/4 | 0.23 (0.938) | 0.975 | anti (0.18) | GTEx z=+4.8 (3 ↑, 1 ↓); plasma protein z=−5.7 | – | **2** |
| **ADH4** | 21 | 2/4 | 0.38 (0.984) | 0.928 | anti (0.19) | GTEx z=+6.9 (3 ↑, 0 ↓); plasma protein z=+2.6 | – | **1** |

**What changed after the 07/12/2026 audit fixes.** Fixing the gnomAD MANE Select no-op, EWAS missing-`beta` coercion, GenAge symbol-join drops (`+109` human labels; removing `NDUFA5` and `EIF2S2` as already-labelled), CellAge `"Unclear"` leak (removing `THRB`), zero-inflated GWAS percentile, and SomaScan measured-null penalty reshuffled the top 100 substantially:
- **Strongest newly prominent robust (4/4) under-studied leads:** **CHP1** (rank 5, 0 papers; GTEx down in 10 tissues, 2 age-EWAS CpGs, plasma protein z=+2.5), **FANCE** (rank 18, 2 papers; frailty GWAS L2G 0.37, senescence, EWAS), **HNRNPM** (rank 25, 3 papers; telomere GWAS L2G 0.43, GTEx, EWAS), **HOXD3** (rank 28, 1 paper; frailty GWAS L2G 0.30, 6 age-EWAS CpGs, moderate `pro` eQTL coloc), **EFNB2** (rank 45, 2 papers; frailty GWAS L2G 0.38), plus **RPA2** (rank 19, 7 papers; telomere GWAS L2G 0.97, 8 EWAS analyses) and **MCM4** (rank 10, 3/4, 5 papers; telomere GWAS L2G 0.97).
- **Continuity of prior leads:** **RUNX2** (rank 1, 4/4), **PLPP3** (rank 8, 2/4), **HSD17B12** (rank 43, 2/4 — uncurated worm pro-longevity positive, see below), **NCALD** (rank 59, 3/4, frailty L2G 0.90), **NLGN1** (rank 72, 2/4, frailty L2G 0.96), and positive control **LPL** (rank 92, 3/4, parental longevity L2G 0.98) remain in the top 100. **FIGN**, **HIVEP3**, and **ZFPM2** dropped below rank 100 once the zero-inflated GWAS score and SomaScan null-penalty were removed.

### Literature check of the initial leads (PubMed, 17/10/2026)

Based on articles retrieved from PubMed (titles and abstracts read; full texts not read; screen covers the initial lead set, not the newly promoted leads above):

- **HSD17B12.** No study of HSD17B12 in ageing, longevity or frailty was found. It is the 3-ketoacyl-CoA reductase of long-chain fatty-acid elongation, including ω-3/ω-6 PUFA synthesis ([Tsachaki et al. 2019](https://doi.org/10.1007/s00018-019-03227-w); the mammalian reductase was first characterised by [Moon & Horton 2003](https://doi.org/10.1074/jbc.M211684200), whose abstract does not name the gene). That puts it in the same elongation cycle as **ELOVL2**, whose promoter methylation is among the most robust age markers (replicated in 14 analyses here). ELOVL2 has a functional role in ageing: Elovl2 loss of function accelerates retinal ageing in mice, and restoring its expression rescues age-related visual decline ([Chen et al. 2020](https://doi.org/10.1111/acel.13100); review [Chao & Skowronska-Krawczyk 2020](https://doi.org/10.1016/j.tma.2020.06.004)). Other HSD17B12 reports: a candidate LINE-1 regulator from an eQTL screen ([PLoS Genet 2024](https://doi.org/10.1371/journal.pgen.1011311)), a fatty-acid-metabolism role in an ischaemic-stroke knockout study ([Mol Ther Nucleic Acids 2025](https://doi.org/10.1016/j.omtn.2025.102633)), and a lung-function (FVC) GWAS locus ([Nat Genet 2014](https://doi.org/10.1038/ng.3011)). **Hypothesis:** HSD17B12 links human longevity genetics (L2G 0.45 longevity; L2G 0.81 frailty) to the PUFA-elongation axis implicated through ELOVL2. Model direction is uncertain (P(pro) = 0.27).
  - **Model-organism orthologues (checked 17/10/2026).** None of the HSD17B12 orthologues is in GenAge, GenDR or CellAge.
    - **Fly *spidey*** (reciprocal best hit, 9/9 algorithms). Adult-only knockdown caused oenocyte loss and **shortened lifespan**, with reduced cuticular hydrocarbons and desiccation resistance ([Chiang et al. 2016](https://doi.org/10.1371/journal.pgen.1006126)). Points towards *pro*-longevity, with the caveat that knocking down a near-essential gene can reflect general sickness.
    - **Worm co-orthologues *stdh-1*/*dod-8* and *stdh-2*/*dod-10*** (best hits both ways, 8/9 algorithms). Both are DAF-16-induced "class 1" genes in [Murphy et al. 2003](https://doi.org/10.1038/nature01789), and their RNAi **shortened the extended lifespan of *daf-2* mutants**. *stdh-1*: 25.2 vs 28.8 days, −12.4%, log-rank p = 0.009. *stdh-2*: 25.5 vs 28.8 days, −11.4%, p = 0.016; *stdh-2* RNAi also slightly shortened wild-type lifespan (−4.6%, p = 0.015) (supplementary Table 2s, read directly). *stdh-1* is also up-regulated in long-lived germline-ablated worms ([Sinha & Rae 2014](https://doi.org/10.1371/journal.pone.0101970), Tables S2/S5; expression, not lifespan). **GenAge does not list either gene**, although it lists *sip-1* as pro-longevity from the same panel on weaker evidence (p = 0.020). HSD17B12 should therefore be described as **pro-longevity in worm/fly screens but uncurated in GenAge**, rather than strictly novel.
      - **Caveats:** effects are modest; panel c tests ~35 genes without multiple-testing correction; the strains are sterile *fer-15;fem-1*; and RNAi against tandem paralogues (*stdh-1*/*stdh-3* on cosmid C06B3) may cross-silence (not verified).
    - **Worm *let-767*** (best hit from the worm side only). Main *C. elegans* 3-ketoacyl-CoA reductase; essential for development ([Kuervers et al. 2003](https://doi.org/10.1007/s00438-003-0900-9)); RNAi impairs ER-stress survival on tunicamycin ([Garcia et al. 2023](https://doi.org/10.7554/eLife.83884), full text read, no unstressed lifespan).
    - **Yeast *IFA38*** (viable deletion, fitness defects, no lifespan annotation) and **mouse *Hsd17b12*** (embryonic lethal, MGI).
    - Summary table: [results/hsd17b12_orthologue_evidence.csv](results/hsd17b12_orthologue_evidence.csv).
    - **Not checked:** WormBase phenotype curation (Cloudflare challenge), Hamilton et al. 2005 (supplement not retrievable; GenAge curates its 89 hits and lists none of these genes), and Lee et al. 2003 (supplement not found).
- **HIVEP3.** Top hypertension-associated DMR in 1,528 Korean adults, discussed as an NF-κB inhibitor linked to chronic inflammation ([GeroScience 2026](https://doi.org/10.1007/s11357-026-02433-2)).
- **NLGN1.** Lifelong calorie restriction up-regulates NLGN1 in an oligodendrocyte subpopulation of the ageing rhesus brain ([Aging Cell 2025](https://doi.org/10.1111/acel.70298)), pointing towards *pro*-longevity against the model's anti lean (P(pro) = 0.07).
- **PLPP3.** Up-regulated in aged pig ovaries, promoting granulosa-cell senescence, oxidative stress and ferroptosis ([Cells 2024](https://doi.org/10.3390/cells13171421)).
- **FIGN, ZFPM2, NCALD.** No direct ageing literature found beyond passing mentions in expression screens.

Searches: symbol(s) AND (aging OR ageing OR longevity OR lifespan OR frailty [OR senescence]) in title/abstract, plus targeted searches for HSD17B12 enzymology and ELOVL2–ageing. This is a screen, not a systematic review.

### Literature, orthologue & Open Targets check of newly promoted leads (25/12/2026)

Abstracts (PubMed), human-only Alliance orthology, and Open Targets Platform (MGI mouse phenotypes, druggability/tractability, clinical drugs, and disease associations) were screened for the seven newly prominent robust leads ([results/lead_dossiers_v1.1.csv](results/lead_dossiers_v1.1.csv)):

- **RPA2** (rank 19, 4/4, telomere GWAS L2G 0.97, `P(pro) = 0.74`). **Newly validated human telomere-biology-disorder (TBD) gene** uncurated in GenAge: heterozygous `Y256C` ([Genes Dev 2024](https://doi.org/10.1101/gad.352032.124), [PMID 39231615](https://pubmed.ncbi.nlm.nih.gov/39231615/)) and homozygous `Q136_K138del` ([EJHG 2026](https://doi.org/10.1038/s41431-026-02035-8), [PMID 41703052](https://pubmed.ncbi.nlm.nih.gov/41703052/)) variants cause severely short telomeres and bone marrow failure; also mediates RAD52–RPA ssDNA annealing ([Nature 2024](https://doi.org/10.1038/s41586-024-07347-7)). Strongly conserved (`Mus:Rpa2`, `Drosophila:RPA2`, `C. elegans:rpa-2`, `S. cerevisiae:RFA2`) and validates the model's `pro` lean.
- **CHP1** (rank 5, 4/4, `P(pro) = 0.10`). **Genuinely unstudied in human ageing** (0 human ageing papers; the single PubMed hit [PMID 16407326](https://pubmed.ncbi.nlm.nih.gov/16407326/) is the unrelated fission-yeast chromodomain protein *chp1*). Human CHP1 is a master regulator of ER glycerolipid synthesis via GPAT4 ([Mol Cell 2019](https://doi.org/10.1016/j.molcel.2019.01.037)) and lipid-droplet biogenesis ([PNAS 2025](https://doi.org/10.1073/pnas.2508912122)); biallelic human loss of function causes autosomal-recessive spastic ataxia 9 (Open Targets score 0.46), mirroring MGI mouse ataxia and preweaning lethality (`Mus:Chp1`, `Drosophila:elm`, `C. elegans:chpf-1/2`). Carries a ligand-bound small-molecule structure (0 approved/clinical drugs).
- **MCM4** (rank 10, 3/4, telomere GWAS L2G 0.97, `P(pro) = 0.66`). Replicative DNA helicase subunit (MCM2–7) depleted in senescent human WI-38 fibroblasts ([Genes Genet Syst 2019](https://doi.org/10.1266/ggs.18-00062), [PMID 31092751](https://pubmed.ncbi.nlm.nih.gov/31092751/)); mouse `Mcm4` genomic instability drives inflammation ([Nature 2019](https://doi.org/10.1038/s41586-019-0936-6)), and MGI phenotypes explicitly record **premature death, increased tumour incidence, and decreased fibroblast proliferation**. Human mutations cause NK-cell immunodeficiency and adrenal insufficiency (Open Targets 0.71).
- **HNRNPM** (rank 25, 4/4, telomere GWAS L2G 0.43). Peripheral blood `HNRNPM` expression predicts longitudinal cognitive and physical ageing phenotypes in the InCHIANTI Study of Aging ([Biogerontology 2019](https://doi.org/10.1007/s10522-019-09819-0), [PMID 31292793](https://pubmed.ncbi.nlm.nih.gov/31292793/)) and physically interacts with the Werner syndrome progeroid helicase WRN ([J Proteome Res 2011](https://doi.org/10.1021/pr100990s), [PMID 21210717](https://pubmed.ncbi.nlm.nih.gov/21210717/)).
- **EFNB2** (rank 45, 4/4, frailty GWAS L2G 0.38). Cartilage-specific `Efnb2` deletion in mice causes accelerated osteoarthritis-like joint degeneration during ageing in vivo ([Arthritis Res Ther 2016](https://doi.org/10.1186/s13075-016-0965-6), [PMID 26980243](https://pubmed.ncbi.nlm.nih.gov/26980243/)). Highest clinical tractability among the screened leads (small-molecule high-quality pocket, antibody-accessible membrane ligand, and Phase 2/3 biologic `sEphB4-HSA`).
- **FANCE** (rank 18, 4/4, frailty GWAS L2G 0.37). Core Fanconi anaemia DNA interstrand crosslink repair subunit (`FANCD2` activation, [PMID 12435850](https://pubmed.ncbi.nlm.nih.gov/12435850/); flagged in negligible-senescence alligator alternative telomere maintenance, [iScience 2023](https://doi.org/10.1016/j.isci.2022.105850)); vertebrate-restricted (`Mus:Fance`).
- **HOXD3** (rank 28, 4/4, frailty GWAS L2G 0.30, 6 age-EWAS CpGs, moderate `pro` eQTL coloc `7/0`). No direct ageing or longevity mechanistic studies found (single hit [PMID 36213580](https://pubmed.ncbi.nlm.nih.gov/36213580/) is an ovarian cancer TCGA screen); MGI knockout exhibits cervical-vertebral fusion and incomplete postnatal lethality (`Mus:Hoxd3`).

**Pathways** (Reactome, hypergeometric test against each candidate pool's Reactome-annotated background, BH-FDR computed across all tested pathways before the `overlap ≥ 3` display filter; [results/reactome_enrichment.csv](results/reactome_enrichment.csv)):

- **All convergent candidates (top 200 vs annotated convergent pool, `N = 2,536`):** only **1** pathway reaches BH q < 0.05 — **Regulation of RUNX2 expression and activity** (`R-HSA-8939902`, 5/7 genes, q = 0.018).
- **Pro-leaning and anti-leaning top 200 (vs their own directional pools):** **0** pathways reach q < 0.05 once conditioned on each directional pool and corrected across all tested pathways.
- **Model-only top 200 (`N = 8,876`):** still overwhelmingly dominated by cytosolic ribosome translation (`R-HSA-156827` / `R-HSA-72706`, q ~ 1e-44) — the known translation-attenuation axis repeated through paralogues, which is why the convergence and family filters exist.

### GenAge label-curation audit (18/10/2026; ID-resolution fixed 07/12/2026)

Because most training labels come from worms via GenAge, I audited GenAge against the full result tables of four published *C. elegans* RNAi lifespan screens with accessible supplements: [Murphy et al. 2003](https://doi.org/10.1038/nature01789) (DAF-16 targets), [Hansen et al. 2005](https://doi.org/10.1371/journal.pgen.0010017) (genome-wide), [Curran & Ruvkun 2007](https://doi.org/10.1371/journal.pgen.0030056) (essential genes, adult-onset RNAi) and [Sinha & Rae 2014](https://doi.org/10.1371/journal.pone.0101970) (germline-less longevity).

**Extraction and checking.**
- Every tested clone (549 rows, including non-significant ones) was transcribed into [data/curation/](data/curation/) with the verbatim source row. Each script in [scripts/curation/](scripts/curation/) rebuilds its CSV from the raw supplement and fails if any number is absent from its source row.
- Excluded: Murphy panel f (duplicates panel k), Sinha Table S8 (pathogen-survival assay), combined-clone RNAi, *daf-2*/*daf-16*/*eri-1* controls, and Hansen's "appeared unhealthy" trials.
- Clones and GenAge worm entries are mapped to WormBase IDs via NCBI `gene_info` (prioritising symbol/sequence-name matches ahead of Entrez fallback so stale NCBI GeneIDs cannot mismap existing GenAge genes such as *nuo-3* and *ZC132.3*, plus WormBase rename *dic-1* → *ints-6*). 7 rows remain unresolved (combined clones, retired or typo'd names such as `ZK355.E`).

**Extraction validity.** Where a gene *is* in GenAge with a directional label, the extracted direction agrees for **105 of 110 genes (95.5%)**. The 5 disagreements (*fat-4*, *ins-18*, *mdl-1* audit-pro vs GenAge-anti; *ins-1*, *old-1* audit-anti vs GenAge-pro) reflect context-dependent effects in different strain backgrounds, not transcription errors. Two further Curran genes (*inf-1*, *mcm-2*, audit-anti) are listed in GenAge as `"Unclear"`.

**What GenAge leaves out** ([results/genage_audit_summary.json](results/genage_audit_summary.json), [results/genage_audit_worm_genes.csv](results/genage_audit_worm_genes.csv)):

| Significant RNAi effect (p < 0.05) | Genes | In GenAge | Missing |
|---|---|---|---|
| Extends lifespan ("anti-longevity") | 110 | 103 | **7 (6%)** |
| Shortens lifespan ("pro-longevity") | 47 | 9 | **38 (81%)** |
| Both, in different trials | 8 | 7 | 1 |

- **Direction-biased gap concentrated in Murphy 2003, with a mutant-background caveat:** 41 of the 46 missing worm genes come from Murphy 2003 (`2` Curran, `2` Hansen, `1` Sinha). All 16 unique DAF-16 class-2 genes (25 trial rows) whose RNAi extended lifespan are in GenAge, whereas 30 of 35 unique class-1 genes (52 of 59 significant rows, across both *daf-2* and *fer-15;fem-1* wild-type backgrounds) whose RNAi shortened lifespan are missing. Across all 46 missing worm genes, **25** were significant in wild-type/non-mutant backgrounds and **21** only in long-lived mutant backgrounds (*daf-2* or *glp-1*).
- **Likely reason:** curators conservatively discount "RNAi shortens lifespan" (and mutant-only suppressors) because shortening can reflect general sickness. That policy is defensible, but it leaves GenAge's pro-longevity labels under-sampled relative to anti-longevity labels.

**Impact on this project** ([results/genage_audit_human_impact.csv](results/genage_audit_human_impact.csv)):
- **New labels:** 46 missing worm genes map to 42 human orthologues; 24 are already labelled via other orthologues and **18 would become newly labelled** (12 with strong worm evidence; 15 pro and 3 anti — all 3 anti genes are weak single-trial Murphy hits). Several expand in paralogue families from a single worm gene (*aqp-1* → AQP3/7/9/10; *cyp-35B1* → five CYP2 genes at 3/9 algorithms).
- **Hold-out ranking:** on these 18 uncurated genes, the baseline out-of-fold model gives AUROC **0.56 (95% CI 0.40–0.71)**, one-sided Mann-Whitney p = 0.18, 2 in the top 500 vs 0.54 expected (label-free AUROC 0.47).
- **Hold-out direction:** on the 18 genes (15 pro, 3 anti), baseline `p_pro` gives AUROC **0.51 (95% CI 0.27–0.76)** — indistinguishable from chance, with wide uncertainty because only 3 anti genes exist.
- **Novel candidates:** of the 100 convergent candidates, only **HSD17B12** (rank 43) is an uncurated positive (*stdh-1*/*stdh-2*, pro).

**Scope.** Four screens with accessible full tables (Hamilton et al. 2005 and Lee et al. 2003 supplements were not retrievable). These counts describe these four screens, not GenAge as a whole.

#### Retraining with audit-augmented labels (07/12/2026)

**Setup.** The 45 directional missing worm genes (38 pro, 7 anti; the single conflicting gene excluded) were added as GenAge-style labels, and the pipeline was rerun into [results/augmented/](results/augmented/) (`LMO_RESULTS=results/augmented uv run python scripts/run_pipeline.py --augment-labels`). Comparison: [scripts/compare_labels.py](scripts/compare_labels.py) → [results/augmented/comparison.json](results/augmented/comparison.json).

**Label changes.**
- 18 human genes became newly labelled (`label_source = "audit"`).
- 24 existing GenAge human genes gained audit support (`label_source = "mixed"`), flipping 20 existing *anti* labels to *conflict* (mostly CYP2/CYP3 paralogues) and dropping them from Task B training.
- Net: pro 444 → 459, anti 798 → 781, conflict 39 → 59; the pro share of direction labels went from 0.36 to 0.37.

| Metric | Baseline | Augmented |
|---|---|---|
| Task A AUROC, gene-level / community CV (per-fold mean) | 0.776 / 0.711 | 0.771 / 0.707 |
| Task A, invertebrate → mouse transfer (`n = 130`) | 0.679 (0.63–0.73) | 0.650 (0.60–0.70) |
| **Direction on the same 1,222 genes** (pooled OOF) | 0.804 (0.78–0.83) | 0.807 (0.78–0.83) |
| Direction on the same 120 mouse-supported genes (pooled OOF) | 0.625 (0.52–0.73) | 0.632 (0.52–0.74) |
| Direction, community CV (per-fold mean) | 0.581 ± 0.039 | 0.591 ± 0.052 |
| Direction, invertebrate → mouse transfer (`n = 120`) | 0.565 (0.46–0.67) | 0.546 (0.44–0.66) |
| Audit genes' direction (`n = 18`, 15 pro) | 0.511 zero-shot | 0.711 out-of-fold |

**Reading.**
- **No measurable gain.** Every like-for-like difference sits well inside sampling uncertainty, and the out-of-fold jump on the 18 audit genes is inflated by paralogue siblings (*AQP*, *CYP2*) split across gene-level folds.
- **Candidates:** 74 of the top 100 overlap (`10` of the `12` 4/4-robust genes remain in the top 100; HSD17B12 leaves as a newly labelled pro gene). Mean P(pro) over unlabelled genes shifts slightly from 0.379 to 0.393 (HSD17B12 0.27 → 0.55; PLPP3 0.29 → 0.45; NLGN1 0.07 → 0.09).
- **Decision.** The GenAge-only run stays primary for clean single-source provenance; the augmented outputs remain in [results/augmented/](results/augmented/) as a sensitivity analysis.

### Class reweighting for the direction model (07/12/2026)

GenAge direction labels are 36% pro, mouse-supported genes are 63% pro, and the audit found pro results under-curated. I retrained Task B with `class_weight="balanced"` for both regularised HGB and logistic regression, using the **exact same** 15-fold `cv.outside` estimator as `run_pipeline.py` and `audit.py` so every metric matches across scripts.

Script: [scripts/direction_reweighting.py](scripts/direction_reweighting.py); results: [results/direction_reweighting/](results/direction_reweighting/).

| Setting (`n`, observed pro share) | Pooled OOF AUROC (per-fold mean), unweighted → balanced | Balanced accuracy at 0.5 | Mean P(pro) |
|---|---|---|---|
| Gene-level CV (1,242, 0.36) | 0.805 (0.791) → 0.805 (0.790) | 0.678 → 0.731 | 0.35 → 0.44 |
| Community CV (1,242, 0.36) | 0.590 (0.581) → 0.589 (0.577) | 0.545 → 0.583 | 0.38 → 0.49 |
| Invertebrate → mouse (120, 0.63) | 0.565 → 0.564 | 0.560 → 0.520 | 0.44 → 0.57 |
| Audit hold-out (18, 0.83) | 0.511 → 0.511 | 0.567 → 0.733 | 0.32 → 0.42 |

*(Regularised HGB shown; `logreg` behaves similarly: mouse transfer AUROC 0.503 → 0.503, balanced accuracy 0.531 → 0.504; audit hold-out AUROC 0.333 → 0.333.)*

**Reading & decision.** Reweighting leaves ranking unchanged everywhere (candidate P(pro) rank Spearman 0.997) and degrades calibration inside GenAge (ECE 0.028 → 0.082) without improving mouse-transfer ranking or balanced accuracy. Keep the unweighted regularised HGB; the candidate `direction_lean` threshold (`prior ± 0.15`) already accounts for the class prior without distorting probability calibration. Among tracked leads in the top 100 (`results/direction_reweighting/candidate_p_pro_by_variant.csv`), RUNX2 stays pro and NLGN1 stays anti under every variant; NCALD sits at 0.500 unweighted → 0.605 balanced HGB (0.422 → 0.570 LogReg), while HSD17B12 (0.267 → 0.402 HGB) and PLPP3 (0.293 → 0.440 HGB) cross 0.5 only under `logreg_balanced` (0.543 and 0.601).

### eQTL colocalisation direction evidence (07/12/2026)

**Method.** At a gene's GWAS locus (`L2G ≥ 0.2`), Open Targets reports colocalising QTLs and `betaRatioSignAverage` = sign(β_GWAS / β_QTL): +1 means the trait-raising allele raises expression. Combined with trait orientation (+1 higher = better; −1 higher = worse), this yields a human-genetic direction hypothesis:
- **Pro:** the ageing-improving allele *raises* expression.
- **Anti:** the ageing-improving allele *lowers* expression.

**Strict filtering rules (updated after audit).**
- **Gene-level expression/protein QTLs only:** `ge` / `microarray` eQTLs, `sceqtl`, `pqtl`, and `scpqtl` with `H4 ≥ 0.8` and non-zero `betaRatioSignAverage`. Open Targets tags eQTL Catalogue exon-level (`_exon_`) and individual-isoform (`_tx_`) studies as `studyType = "eqtl"`; these are now explicitly excluded alongside `sqtl` and `tuqtl` because isoform/exon switches do not establish total gene-product direction.
- **Orientation-verified GWAS studies only:** only studies whose coding is `confirmed` (`≥ 75%` of non-palindromic anchors agree) or `inherited from sibling factors` are used for direction calls. Unverified studies (such as `GCST002403`/`GCST002404`, which carry a live GWAS-Catalog `?` risk-allele sign flip at `APOE`), mixed studies (`Youthful appearance`, `Frailty Factor 5`), and contradicted studies (`GCST006696`, `GCST006697`, `GCST006701` — all 15/15 anchors inverted because they code higher = earlier death) are excluded.
- A gene gets a call when ≥ 80% of its usable colocalisations agree.

Code: [src/lmo/coloc.py](src/lmo/coloc.py), [scripts/run_coloc.py](scripts/run_coloc.py), [scripts/run_coloc_candidates.py](scripts/run_coloc_candidates.py); results: `results/coloc_*.csv` and [results/coloc_candidates/](results/coloc_candidates/).

**Impact of strict gene-level + orientation-verified filtering.**
- **On the initial 8 leads ([results/coloc_direction_summary.csv](results/coloc_direction_summary.csv)):** **ZFPM2** and **NLGN1** drop to **`none`** — all 32 previous ZFPM2 colocalisations (20 `_tx_`, 12 `_exon_`) and all 3 NLGN1 colocalisations were isoform/exon QTLs with zero gene-level eQTLs. **HSD17B12** retains **`2/2 pro`** gene-level/single-cell colocalisations (2 tissues, 2 projects; weak tier; alongside lncRNA `ENSG00000246250`), agreeing with worm *stdh-1*/*stdh-2* and fly *spidey*. **HIVEP3** has `0/1 anti` (weak, single T-cell sc-eQTL). **RUNX2** has 4 strong gene-level eQTLs, all with `betaRatioSignAverage = 0` due to PICS fine-mapping (GWAS beta only on the lead variant), so no direction can be inferred. **FIGN**, **NCALD**, and **PLPP3** have no QTL colocalisation.
- **Across all 100 current convergent candidates ([results/coloc_candidates/](results/coloc_candidates/)):** 80 have no QTL colocalisation for the gene at its own GWAS loci, 15 have no usable gene-level orientation-verified signed colocalisation (PICS `brsa = 0`, exon/isoform-only, or unverified/mixed GWAS orientation), and **5 receive a direction call (all `pro`)**:

| Candidate (rank) | Direction | Tier | Signed gene-level colocs (pro / anti) | Unique (locus, project, tissue) | Tissues, projects | Other genes colocalising at locus | Model lean (P(pro)) |
|---|---|---|---|---|---|---|---|
| **RIMKLB** (29) | pro | strong | 10 / 1 | 10 | 8, 7 | `MFAP5`, `ENSG00000255829` | anti (0.14), disagrees |
| **HOXD3** (28) | pro | moderate | 7 / 0 | 7 | 5, 3 | `HAGLR`, `HAGLROS`, `HOXD1` | uncertain (0.49) |
| **BID** (56) | pro | weak | 8 / 0 | 8 | 8, 1 (GTEx) | `ATP6V1E1`, `BCL2L13` | pro (0.61), agrees |
| **HSD17B12** (43) | pro | weak | 2 / 0 | 2 | 2, 2 | `ENSG00000246250` | uncertain (0.27) |
| **TRIP12** (47) | pro | weak | 1 / 0 | 1 | 1, 1 | `DNER` | anti (0.19), disagrees |

*(Every one of the 5 called candidates comes from a single GWAS locus and shares that locus with at least one other colocalising gene, so none is strictly single-gene specific.)*

- **Calibration set (`1,242` GenAge directional genes):** under strict gene-level and orientation-verified filtering, only **4** labelled genes receive a direction call (0 strong; 1 of 4 agrees with GenAge, Fisher p = 1.0). Coverage is far too thin to benchmark human eQTL colocalisation direction against GenAge — confirming that neither supervised transfer nor sparse eQTL colocalisation currently provides general ground truth for longevity direction.
- **Primary-paper orientation verification (25/12/2026):** Open-access full texts from Europe PMC / PMC were checked directly for the two previously unverified/mixed GWAS studies:
  - **Atkins et al. 2021 (`GCST90020053`, frailty index; [Aging Cell 2021](https://doi.org/10.1111/acel.13459), `PMC8441299`):** confirmed coded as the proportion of 49 (UK Biobank) / 44 (TwinGene) health deficits (`higher = worse`, `orientation = -1`). No primary candidate calls change because its sole initial-lead colocalisation (`NLGN1`) involves exon/isoform QTLs only.
  - **Roberts et al. 2020 (`GCST011011`, perceived youthful appearance; [J Invest Dermatol 2020](https://doi.org/10.1016/j.jid.2020.03.970), `PMC7685007`):** confirmed coded `1 = looks younger`, `0.5 = looks own age`, `0 = looks older` (`higher = more youthful`, `orientation = +1`, matching `MC1R` R151C `rs1805007-T` beta `= -0.063`). Its `mixed` anchor status arises from biological pleiotropy (`rs17265513` metabolic/adiposity risk associates positively with looking younger via facial fullness, beta `= +0.033`), justifying keeping `GCST011011` excluded from systemic pro/anti-longevity direction calls.

## Limitations

- **Positive-unlabelled labels.** GenAge covers a small, biased sample of tested genes, so genuine longevity genes sit among the "negatives". Scores rank genes; they are not calibrated probabilities of longevity regulation.
- **Orthology loss and 1-to-many expansion.** 461 of 1,589 Alliance-species directional model genes have no confident human orthologue (Alliance, best score with ≥ 3 algorithms). 58 directional genes from unsupported species (55 *S. pombe*, 1 *D. rerio*, 1 *P. anserina*, 1 *C. briggsae*) are absent from Alliance and dropped. Conversely, 1-to-many paralogue expansion duplicates single model experiments across human gene families — paralogue-held-out CV (`0.729` Task A, `0.685` Task B) quantifies this inflation directly.
- **GWAS gene assignment.** L2G is a prediction, not proof of causality, and 24 of 106 studies (29.2% of ageing-trait associations) still fall back to positional mapping (and study-level coverage drops non-fine-mapped loci within covered studies). L2G results depend on Open Targets Platform 26.09 (cached locally). The ageing family is dominated by telomere-length and UKB frailty sub-factors.
- **GTEx v8 regressions.** Ages are open-access 10-year brackets (midpoints used). Post-mortem tissue carries death-circumstance confounding (handled with modal-reference Hardy scale, RIN and ischaemic time, but without batch/PEER or cell-composition covariates). Cross-tissue Stouffer meta-z treats tissues from the same 948 donors as independent (inflating meta-z SD), so it is a ranking statistic, not a calibrated test.
- **Methylation.** Clock CpGs are sparse (all 11 clocks lie on HM450, whereas `epi_n_probes_on_gene` unions HM450 and EPIC). Age-EWAS studies are blood-dominated, so age-related cell-composition shifts can confound gene-level counts. CpG-to-gene direction is not inferable from methylation alone.
- **Plasma proteome coverage** is limited to the 2,753 genes mapped on SomaScan (with ~50% of multi-aptamer genes showing discordant aptamer signs, mitigated by averaging signed z across duplicate aptamers).
- **Direction is the weakest output.** Model direction calls do not generalise across species or curation sources, and strict gene-level colocalisation calls exist for only 5 of 100 candidates (none single-gene specific, and >50% of PICS-fine-mapped colocalisations lose sign via `betaRatioSignAverage = 0`).
- **Ranking volatility.** Fixing feature layers or dropping an evidence layer reshuffles the top 100; prefer candidates with `robust_loo_top100` = 4.
- **Literature check scope.** Abstracts were screened for both the initial leads (`17/10/2026`) and the 7 newly promoted robust leads (`25/12/2026`, with Open Targets mouse phenotypes/tractability and Alliance orthologues in [results/lead_dossiers_v1.1.csv](results/lead_dossiers_v1.1.csv)); full texts were read only for selected orthologue/GWAS-orientation papers, and the remaining top-100 genes have PubMed gene-context counts only.

## Reproduce

```bash
uv sync
bash scripts/download_data.sh                       # ~2.3 GB on disk, public inputs
uv run python scripts/run_pipeline.py               # ~8 min on 32 cores (includes GTEx OLS on first run)
uv run python scripts/annotate_candidates.py
uv run python -m lmo.figures
uv run python scripts/run_audit.py                  # GenAge curation audit (uses data/curation/)
LMO_RESULTS=results/augmented uv run python scripts/run_pipeline.py --augment-labels --skip-pubmed
LMO_RESULTS=results/augmented uv run python scripts/annotate_candidates.py
uv run python scripts/compare_labels.py
uv run python scripts/direction_reweighting.py
uv run python scripts/run_coloc.py                  # gene-level eQTL colocalisation for tracked leads
uv run python scripts/run_coloc_candidates.py       # ... for all 100 candidates + calibration
uv run pytest
uv run ruff check src scripts tests
```

*(To rebuild `data/curation/*.csv` from raw screen supplements, run the four self-checking scripts in `scripts/curation/` with their documented `uv run --no-project --with ...` commands.)*

| Path | Contents |
|---|---|
| `src/lmo/labels.py` | GenAge → normalised human orthologue labels; paralogue groups; held-out validation sets |
| `src/lmo/layers/` | One module per omics layer; `opentargets.py` fetches and caches L2G credible sets |
| `src/lmo/integrate.py` | Feature matrix, within-hit label-free evidence score |
| `src/lmo/coloc.py`, `scripts/run_coloc.py` | Gene-level eQTL/pQTL colocalisation direction with anchor-verified trait orientation |
| `scripts/run_coloc_candidates.py` | Colocalisation direction across all 100 candidates plus a GenAge calibration set |
| `scripts/direction_reweighting.py` | Class-reweighting experiment for the direction model (aligned `cv.outside` estimator) |
| `src/lmo/model.py` | Fold-safe, group-safe CV, propagation, regularised Task B HGB, transfer tests |
| `src/lmo/audit.py`, `scripts/run_audit.py` | GenAge label-curation audit against four worm RNAi screens |
| `data/curation/`, `scripts/curation/` | Transcribed screen tables (with verbatim rows) and the scripts that rebuild them |
| `src/lmo/evaluate.py` | Univariate tests, external validation, pool-conditioned Reactome BH-FDR enrichment, bootstrap, LOO robustness |
| `results/metrics.json` | All headline metrics |
| `results/gene_scores.parquet` | Every protein-coding gene: model scores, evidence, labels, family flags |
| `results/all_unlabelled_scored.csv.gz` | All 16,982 unlabelled genes with full evidence |
| `results/gwas_trait_audit.csv`, `results/opentargets_coverage.csv` | Selected GWAS trait counts and Open Targets credible-set coverage |

## Methods and the Monash Master of Health Data Analytics

| Method in this project | Unit |
|---|---|
| Orthology mapping, GWAS locus-to-gene fine-mapping (L2G), CpG annotation, EWAS integration, interactome analysis, Reactome enrichment | BMS5021 Bioinformatics |
| Covariate-adjusted OLS per gene and tissue (age + sex + modal-reference Hardy scale + RIN + ischaemic time) | EPM5027 Regression Modelling I |
| Closed-form QR solution for 56k genes × 46 tissues; random walk with restart as a symmetric-normalised diffusion (`D^-1/2 A D^-1/2`) fixed point | EPM5026 Mathematical Foundations |
| Mann-Whitney tests, Benjamini-Hochberg FDR across all tested pathways, Stouffer combination, hypergeometric tests, stratified/cluster bootstrap CIs | EPM5003 Statistical Inference |
| Gradient boosting vs penalised logistic regression, positive-unlabelled learning, grouped (paralogue & community) CV with inner out-of-fold propagation, permutation importance, ablation, leave-one-layer-out robustness | ETC5250 Machine Learning |
| Separating correlational ageing markers from causal evidence (fine-mapped GWAS, anchor-checked gene-level eQTL colocalisation, MR-derived CausAge/DamAge/AdaptAge clocks); leakage and ascertainment reasoning | EPM5018 Causal Inference |
| Confounding by death circumstance in post-mortem tissue and by cell composition in blood EWAS; selection and curation bias in candidate-gene and model-organism studies; external validity across species | MPH5040 Introductory Epidemiology |
| Interpreting senescence, frailty, telomere, lipid-elongation and DNA-repair findings | EPM5030 Human Health and Disease Processes |
| Harmonising 20+ public sources to HGNC symbols with guarded previous-symbol/alias rescue and model-organism ID resolution | FIT5196 Data Wrangling |
| Python package design, streaming a 1.6 GB matrix and an 8M-row EWAS file in chunks, cached GraphQL client, OLE/PDF supplement parsers | FIT9136 Python |
| End-to-end analysis pipeline and figures | ETC5510 Data Analysis, EPM5029 Health Data Analytics |
| Locked environment (`uv`), atomic scripted downloads, unit test suite, ruff linting, version control | ETC5513 Collaborative and Reproducible Practices |

## Data sources

GTEx v8 open-access gene TPM and donor phenotypes are public, de-identified donor/sample-level data (kept gitignored under `data/raw/`); all other inputs are public summary-level resources. No restricted-access or identifiable patient data are used or stored.

- HAGR: GenAge, GenDR, LongevityMap, CellAge and the ageing signatures (de Magalhães lab)
- NHGRI-EBI GWAS Catalog
- Open Targets Platform 26.09 (credible sets, locus-to-gene predictions, and QTL colocalisations)
- EWAS Catalog
- GTEx v8 (open-access RNA-seq TPM and subject/sample annotations)
- STRING v12
- Alliance of Genome Resources orthology
- HGNC
- gnomAD v4.1
- Reactome
- Lehallier et al. 2019, *Nat Med*
- Argentieri et al. 2024, *Nat Med*
- biolearn clock coefficients (Horvath, Hannum, Lin, Zhang, PhenoAge, DunedinPACE, GrimAge v2, Ying et al. 2024)
- Zhou-lab InfiniumAnnotation
- Four *C. elegans* RNAi lifespan screens (Murphy 2003, Hansen 2005, Curran & Ruvkun 2007, Sinha & Rae 2014) + NCBI `Caenorhabditis_elegans.gene_info`
- PubMed via NCBI E-utilities (novelty counts and literature check)
