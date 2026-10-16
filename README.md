# Multi-omics integration for human longevity genes

Prioritising novel pro- and anti-longevity human genes by integrating human genetics, transcriptomics,
epigenomics, plasma proteomics, functional-genomic constraint and the interactome, anchored to
experimentally manipulated longevity genes from model organisms.

**Author:** Prashorst (Eric) Meas

---

## Summary

| Question | Answer (this run, 16/10/2026) |
|---|---|
| Can the integrated model find longevity genes? | AUROC 0.77 ± 0.01 (gene-level CV); **0.71 ± 0.01 when whole network communities are held out** (vs 0.63 ± 0.02 for omics-only). AUPRC 0.23 at 6.6% prevalence. |
| Which layers carry the signal? | Mostly the interactome (guilt-by-association), then LoF/missense constraint. Human ageing omics layers add little *for predicting model-organism labels* (permutation ΔAUROC ≤ 0.008). |
| Do human ageing signals align with model-organism longevity genes? | Only weakly, and **in proportion to evolutionary distance**: label-free human evidence AUROC 0.589 (mouse) > 0.559 (fly) > 0.515 (worm) > 0.497 (yeast). |
| Can pro vs anti direction be predicted? | Within CV 0.75, but 0.58 with communities held out and **0.52 (95% CI 0.42–0.62) when transferring invertebrate labels to mouse**. Direction calls are low-confidence hypotheses. |
| Do novel candidates validate on held-out evidence? | Yes for "longevity-relevant", not direction. On GenAge-human genes with mammal/human/cell evidence (never used for training), the convergence ranking puts 7 in its top 500 versus 0.66 expected (AUROC 0.81). |

The main output is a ranked list of **convergent novel candidates**
([results/novel_candidates_convergent_top100.csv](results/novel_candidates_convergent_top100.csv)).
Each candidate scores highly on both a conserved-mechanism prior and independent human ageing multi-omics evidence. Each is absent from GenAge (human and models), GenDR, CellAge and LongevityMap, and is not in a gene family whose members are already labelled.

![Convergent evidence](figures/fig5_convergence.png)

## Design

```
                 LABELS (training)                          FEATURES (human, genome-wide)
GenAge models (yeast/worm/fly/mouse)        Genomics       GWAS Catalog: longevity family (parental lifespan,
  pro / anti-longevity                                     longevity, healthspan) and ageing family (epigenetic
        │  Alliance orthology                              age acceleration, frailty, telomere length, ...)
        ▼  (best score, >= 3 algorithms)    Transcriptome  GTEx v8: per-tissue age regression, 46 tissues
1,172 human genes: 420 pro, 719 anti,                      Palmer 2021 cross-species ageing signature
  33 conflicting                                           CellAge senescence signature
Universe: 17,849 conserved genes            Epigenome      Genes carrying CpGs of 11 DNAm clocks
  (could have been labelled)                               (chronological / mortality / Ying CausAge, DamAge, AdaptAge)
                                            Proteome       Lehallier 2019 SomaScan age effects (2,752 genes);
                                                           Argentieri 2024 UKB ProtAge proteins
                                            Constraint     gnomAD v4.1 LOEUF, pLI, missense z
                                            Interactome    STRING v12 with text-mining REMOVED (score >= 0.7);
                                                           RWR propagation from training-fold seeds only
```

**Task A (longevity gene vs unlabelled)** is positive-unlabelled learning. Unlabelled genes are mostly untested, so AUROC and AUPRC are lower bounds. **Task B** is pro vs anti among labelled genes. The model is histogram gradient boosting, with a penalised logistic regression as an interpretable comparator. Validation uses 5-fold × 3 repeated stratified CV, and every gene gets an out-of-fold score.

### Leakage controls (the part that matters most)

1. **Fold-safe and group-safe network propagation.** Random-walk-with-restart scores are recomputed in every outer fold from training seeds only. Training genes get their own scores from an inner 5-fold split (matching the outer grouping when communities are held out, and rescaled to match per-seed restart mass), so a gene's label or held-out module never seeds its own feature. Unit tests enforce this ([tests/test_core.py](tests/test_core.py)).
2. **No literature-derived edges.** STRING combined scores are rebuilt from the non-text-mining channels, using STRING's own prior-correction formula. Co-mention in the ageing literature would otherwise leak "already studied" into a novelty search.
3. **Curated candidate-gene resources are excluded from the primary model.** LongevityMap and CellAge rest on hypothesis-driven studies, and their gene choice was often informed by model-organism results. They appear only in a sensitivity analysis, where they added just +0.005 AUROC.
4. **Training universe restricted to conserved genes.** Without this, the model would learn "has an orthologue" rather than "regulates longevity".
5. **Community-held-out CV.** Louvain communities on the network are held out whole in both outer and inner RWR folds. This exposes how much performance comes from shared complexes, such as the cytosolic ribosome.
6. **Cross-species transfer test.** Train on yeast/worm/fly only, test on mouse-supported genes.

### Candidate selection

- `convergence_score` = √(model-score percentile × label-free human-evidence percentile).
- Candidates must have top-decile human evidence in at least one layer (with non-significant SomaScan age fluctuations $|z| < 1.96$ zeroed out so platform coverage alone does not inflate the label-free score).
- `family_already_labelled` flags genes in an HGNC group where ≥ 2 members and ≥ 20% of members are labelled. These are excluded from the convergent list.
- In the unfiltered model-only top 100, 48 genes had this flag (mostly ribosomal proteins and Pol II subunits).

## Results

![Phylogenetic gradient](figures/fig1_species_gradient.png)

**Human ageing omics and model-organism longevity genes are largely different gene sets.** Genes that change with age in human tissues, plasma or methylation clocks are barely enriched for genes whose manipulation changes lifespan. The weak enrichment that does exist decays with evolutionary distance (mouse > fly > worm > yeast), which is consistent with lineage-specific longevity biology. The flip side is a caution: integration mostly helps when labels come from species close to humans, and most GenAge labels come from yeast and worm.

![CV performance](figures/fig2_cv_performance.png) ![Layer importance](figures/fig3_layer_importance.png)

The supervised signal is dominated by the interactome. Holding out whole Louvain communities drops the full model from AUROC 0.77 to 0.71, while omics-only models reach AUROC 0.63 under the same community-held-out split—showing that almost half of the interactome's apparent boost over omics (0.77 vs 0.63) comes from within-community guilt-by-association, while the remaining signal reflects cross-community pathway connectivity, constraint and breadth of expression. Within labelled genes, pro-longevity genes have lower network degree and are more often **up**-regulated with age in GTEx (Mann-Whitney AUC 0.56, q = 0.009). That pattern fits compensatory up-regulation of protective pathways.

![Direction transfer](figures/fig4_direction_transfer.png)

### Top convergent novel candidates

`p_long` is the out-of-fold model score (with its genome-wide percentile `pct_long` in brackets; because the positive-unlabelled base rate is 6.6%, `p_long ≥ 0.28` is already above the 95th percentile). `human pct` is the percentile of the label-free human evidence. Direction is the Task B lean, with P(pro) in brackets; the prior P(pro) is 0.37. Treat direction as a hypothesis (see transfer test above). `PubMed` counts title/abstract hits for the gene plus ageing terms; * marks an ambiguous symbol.

| Gene | p_long (pct) | human pct | Direction lean | Human omics evidence | Lead ageing/longevity GWAS trait | PubMed |
|---|---|---|---|---|---|---|
| RUNX2 | 0.70 (1.000) | 0.999 | pro (0.86) | GTEx z=+9.2 (6 tissues ↑); 1 mortality-clock CpG | Youthful appearance | 473 |
| ASPA | 0.40 (0.981) | 0.999 | anti (0.10) | Palmer signature ↑; chrono + mortality clock CpGs | DNAm PhenoAge acceleration | 16 |
| **BRD1** | 0.38 (0.978) | 0.989 | uncertain | GTEx z=+3.9 (3 ↑); plasma protein z=+2.5 | Youthful appearance (p=4e-13) | **2** |
| SOCS3 | 0.43 (0.986) | 0.979 | pro (0.70) | Plasma protein z=+10.1 with age; 3 mortality-clock CpGs; Palmer ↑ | – | 83 |
| SLIT2 | 0.39 (0.980) | 0.982 | pro (0.79) | GTEx z=+3.4 (7 ↑); down in senescence | Frailty (metabolic) | 13 |
| CCNF | 0.46 (0.989) | 0.968 | uncertain | GTEx z=−4.2 (5 ↓); down in senescence; chrono-clock CpG | – | 8 |
| CTCF | 0.31 (0.961) | 0.992 | pro (0.71) | Plasma protein z=+2.0; down in senescence | Telomere length (p=5e-14) | 70 |
| AOX1 | 0.51 (0.994) | 0.958 | anti (0.09) | GTEx z=+4.7; Palmer ↑; up in senescence; mortality-clock CpG | – | 12 |
| EPHX1 | 0.37 (0.976) | 0.970 | anti (0.15) | GTEx z=+5.9 (4 ↑); Palmer ↑; CausAge + AdaptAge CpGs | – | 6 |
| **HSD17B12** | 0.34 (0.968) | 0.976 | uncertain | GTEx z=+5.6 (5 tissues ↑, 0 ↓) | **Longevity (p=4e-9)**; frailty (p=1e-11) | **1** |
| **OXCT1** | 0.33 (0.965) | 0.979 | uncertain | GTEx z=−5.6 (7 ↓); Palmer ↓; 3 mortality-clock CpGs | – | **3** |
| FKBP5 | 0.33 (0.966) | 0.976 | uncertain | GTEx z=+7.7; Palmer ↑; down in senescence; mortality-clock CpG | – | 49 |
| ATXN2 | 0.32 (0.961) | 0.976 | pro (0.63) | GTEx z=+5.4 (4 ↑); AdaptAge CpG | **Parental longevity (p=3e-14)**; telomere length (p=7e-18) | 24 |
| **PLCB2** | 0.30 (0.956) | 0.977 | uncertain | GTEx z=+7.6 (6 ↑); mortality-clock CpG | – | **2** |
| **RIMKLB** | 0.30 (0.956) | 0.974 | anti (0.08) | GTEx z=+5.4 (4 ↑) | Frailty (multimorbidity) | **0** |
| **MAPK6** | 0.48 (0.991) | 0.938 | pro (0.73) | GTEx z=−3.1 (6 ↓); Palmer ↓ | Frailty index | **1** |
| **DNAJB4** | 0.28 (0.948) | 0.979 | anti (0.21) | GTEx z=+4.5 (5 ↑); up in senescence | Telomere length (p=2e-13) | **0** |
| **KLHL6** | 0.52 (0.995) | 0.932 | anti (0.03) | Palmer ↑ | Youthful appearance | **0** |

Bold genes are the least studied in an ageing context (≤ 3 ageing papers), which makes them the most novel leads. **HSD17B12** and **BRD1** are particularly compelling: **HSD17B12** combines a genome-wide-significant longevity association, frailty genetics, consistent age-related up-regulation across tissues and a conserved-network prior, while **BRD1** combines chromatin-regulator genetics ($p = 4 \times 10^{-13}$), cross-tissue GTEx up-regulation and age-associated plasma protein elevation. **ATXN2** also surfaces with six independent parental-longevity GWAS associations ($p = 3 \times 10^{-14}$) and multi-tissue age up-regulation.

**Pathways** (Reactome, hypergeometric, BH q < 0.05; [results/reactome_enrichment.csv](results/reactome_enrichment.csv)):

- **Anti-leaning convergent candidates:** respiratory electron transport and complex I biogenesis (q = 2e-7). This echoes the extension of worm lifespan by electron-transport-chain knockdown.
- **Pro-leaning candidates:** RUNX2 regulation, HIF prolyl-hydroxylation, proteasome-dependent antigen processing and NOTCH4 regulation.
- **Model-only top 200:** dominated by the cytosolic ribosome (q ~ 1e-45). This is the known "reduced translation extends lifespan" axis rehashed through paralogues, which is why the convergence and family filters exist.

## Limitations

- **Positive-unlabelled labels.** GenAge covers a small, biased sample of tested genes, so genuine longevity genes sit among the "negatives". Scores rank genes; they are not probabilities.
- **Orthology loss.** 564 of 1,589 directional model genes have no confident human orthologue (Alliance, best score with ≥ 3 algorithms). *S. pombe* (58 genes) is not in Alliance and was dropped.
- **GWAS genes are positional.** `MAPPED_GENE` includes nearest and flanking genes, not fine-mapped causal genes. The ageing family is dominated by telomere-length and frailty GWAS.
- **GTEx ages are open-access 10-year brackets** (midpoints used). Post-mortem tissue carries death-circumstance confounding, partly handled with the Hardy-scale covariate. The cross-tissue Stouffer meta-z treats tissues from the same donors as independent, so it is a ranking statistic, not a calibrated test.
- **Clock CpGs are sparse.** Penalised regression keeps one CpG per correlated block, so absence is weak evidence of absence. CpG-to-gene direction is not inferable from methylation alone.
- **Plasma proteome coverage** is limited to the ~2,750 genes on SomaScan.
- **Direction is the weakest output.** Treat pro/anti leans as hypotheses for experiments, not findings.
- **PubMed counts are a crude novelty proxy.** I did not read the literature for each candidate.

## Reproduce

```bash
uv sync
bash scripts/download_data.sh          # ~3.5 GB, public summary data only
uv run python scripts/run_pipeline.py  # ~10 min on 32 cores incl. ~5 min GTEx regressions on first run
uv run python scripts/annotate_candidates.py
uv run python -m lmo.figures
uv run pytest
```

| Path | Contents |
|---|---|
| `src/lmo/labels.py` | GenAge → human orthologue labels; held-out validation sets |
| `src/lmo/layers/` | One module per omics layer |
| `src/lmo/integrate.py` | Feature matrix, label-free evidence score |
| `src/lmo/model.py` | Fold-safe CV, propagation, transfer tests |
| `src/lmo/evaluate.py` | Univariate tests, external validation, enrichment, bootstrap |
| `results/metrics.json` | All headline metrics |
| `results/gene_scores.parquet` | Every protein-coding gene: model scores, evidence, labels, family flags |
| `results/all_unlabelled_scored.csv.gz` | All 17,096 unlabelled genes with full evidence |

## Methods and the Monash Master of Health Data Analytics

| Method in this project | Unit |
|---|---|
| Orthology mapping, GWAS gene mapping, CpG annotation, interactome analysis, Reactome enrichment | BMS5021 Bioinformatics |
| Covariate-adjusted OLS per gene and tissue (age + sex + Hardy scale + RIN + ischaemic time) | EPM5027 Regression Modelling I |
| Closed-form QR solution for 56k genes × 46 tissues; random walk with restart as a Markov chain fixed point | EPM5026 Mathematical Foundations |
| Mann-Whitney tests, Benjamini-Hochberg FDR, Stouffer combination, hypergeometric tests, bootstrap CIs | EPM5003 Statistical Inference |
| Gradient boosting vs penalised logistic regression, positive-unlabelled learning, nested and grouped CV, permutation importance, ablation | ETC5250 Machine Learning |
| Separating correlational ageing markers from causal evidence (GWAS, MR-derived CausAge/DamAge/AdaptAge clocks); leakage and ascertainment reasoning | EPM5018 Causal Inference |
| Confounding by death circumstance in post-mortem tissue; selection bias in candidate-gene studies; external validity across species | MPH5040 Introductory Epidemiology |
| Interpreting senescence, frailty, telomere and mitochondrial findings | EPM5030 Human Health and Disease Processes |
| Harmonising 15 sources to HGNC symbols with unambiguous previous-symbol/alias rescue | FIT5196 Data Wrangling |
| Python package design, streaming a 1.6 GB matrix in chunks | FIT9136 Python |
| End-to-end analysis pipeline and figures | ETC5510 Data Analysis, EPM5029 Health Data Analytics |
| Locked environment (uv), scripted downloads, unit tests, version control | ETC5513 Collaborative and Reproducible Practices |

## Data sources

All inputs are public, summary-level resources; no individual-level data are used or stored.

- HAGR: GenAge, GenDR, LongevityMap, CellAge and the ageing signatures (de Magalhães lab)
- NHGRI-EBI GWAS Catalog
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
