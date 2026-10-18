# TASKS

## Data acquisition
- [x] HAGR: GenAge human + models, LongevityMap, CellAge, CellAge signatures, Palmer ageing signatures, GenDR
- [x] Proteomics: Lehallier 2019 (SomaScan, ST4), Argentieri 2024 (UKB Olink ProtAge)
- [x] Epigenomics: biolearn clock coefficients + Zhou-lab probe annotation
- [x] gnomAD v4.1 constraint, Alliance orthology, HGNC, Reactome
- [x] GWAS Catalog associations (all yearly files)
- [x] GTEx v8 TPM + metadata
- [x] STRING v12 detailed channels
- [x] scripts/download_data.sh reproduces all of the above

## Processing
- [x] Gene universe + ID harmonisation (HGNC, unambiguous alias rescue)
- [x] Labels: GenAge models -> human orthologues (pro / anti / conflict)
- [x] Genomics layer (longevity + ageing trait families; trait audit in results/)
- [x] Transcriptomics layer (GTEx 46 tissues; Palmer; CellAge signatures)
- [x] Epigenomics layer (11 clocks, Ying causal/damage/adapt)
- [x] Proteomics layer
- [x] Constraint layer; curated layer (sensitivity only)
- [x] Interactome layer (STRING without text-mining, fold-safe RWR)

## Integration & evaluation
- [x] Label-free evidence score
- [x] Task A / Task B, gene-level CV and community-held-out CV
- [x] Layer ablation + grouped permutation importance
- [x] External validation (GenAge human, mammal/cell/human subset, GenDR)
- [x] Invertebrate -> mouse transfer tests (per source species)
- [x] Convergent candidate ranking, family-level novelty filter, PubMed counts, GWAS trait annotation
- [x] Reactome enrichment

## Reporting
- [x] Figures, README with unit mapping
- [x] Tests, git init + commit

## Open / next
- [x] Fine-map GWAS loci: Open Targets L2G for 82/107 studies, positional fallback for the rest; positional kept as sensitivity (17/10/2026)
- [x] Add a larger age-EWAS: EWAS Catalog adult age EWAS, 16 analyses, 3,601 genes (17/10/2026)
- [ ] Direction: try mammal-only training (mouse + GenAge-human mammal evidence) once more labels exist
- [x] Literature screen of leads via PubMed (HSD17B12, HIVEP3, NLGN1, PLPP3, FIGN, ZFPM2, NCALD); abstracts read, DOIs in README (17/10/2026)
- [x] Push to GitHub (private repo, 10/10/2026)

## Review of 59ff54c (Gemini-assisted edit, 16/10/2026)
- [x] Ablate RWR changes: group-aware inner folds explain the community-CV rise (0.65 -> 0.71); per-seed rescale is noise
- [x] Remove per-seed rescale from `_propagation` (RWR already normalises restart mass)
- [x] Proteomics evidence: rank within SomaScan-measured proteins, zero |z| < 1.96, drop ProtAge from the score
- [x] Test for proteomics scoring; fix comment in group-CV test
- [x] Rerun pipeline, annotation and figures
- [x] Correct README claims (within-community share, BRD1 trait, ATXN2 associations, p_long cut-off) against new results
- [x] Commit lockfile + fixes, push

## Continuation (17/10/2026)
- [x] Open Targets L2G client with JSON cache (`layers/opentargets.py`), coverage report
- [x] Hybrid GWAS gene weighting + test (mocked Open Targets); empty-family edge case fixed
- [x] EWAS Catalog age layer in epigenomics; wired into model and label-free score
- [x] PubMed gene-context counts and ratio-based ambiguity flag (fixes ASL/CAD/CS inflation)
- [x] Leave-one-evidence-layer-out robustness (`robust_loo_top100`) + test
- [x] Rerun pipeline, annotation, figures; README rewritten against new results and verified
- [x] Orthologue lifespan check for HSD17B12: fly spidey adult knockdown shortens lifespan (Chiang 2016); worm let-767 no baseline lifespan data (Garcia 2023 full text read: ER-stress survival only); yeast IFA38 none; mouse KO embryonic lethal (17/10/2026)
- [x] Worm RNAi lifespan screens: stdh-1/dod-8 and stdh-2/dod-10 RNAi shorten daf-2 lifespan (Murphy 2003 Table 2s); let-767 absent from Hansen/Curran/Murphy/Sinha hit lists; evidence in results/hsd17b12_orthologue_evidence.csv (17/10/2026)
- [ ] Hamilton 2005 and Lee 2003 supplements (not retrievable), WormBase curation (Cloudflare)
- [x] GenAge label-curation audit vs Murphy 2003, Hansen 2005, Curran 2007, Sinha 2014 (18/10/2026): 81% of significant 'RNAi shortens' genes missing vs 9% of 'extends'; 20 new human labels; hold-out AUROC 0.58, direction AUROC 0.32
- [x] Retrain with audit-augmented labels (18/10/2026): no measurable change on like-for-like metrics; leads robust; HSD17B12 becomes labelled; baseline kept primary, augmented in results/augmented/
- [x] Direction class reweighting (18/10/2026): AUROC unchanged everywhere; calibration shifts toward pro; no gain on mouse transfer or audit hold-out; unweighted kept
- [x] eQTL colocalisation direction for the leads (18/10/2026): ZFPM2 anti (28/32, 19 tissues, gene-specific locus); HSD17B12 pro (5/6, agrees with worm/fly); others none/mixed; trait orientation anchor-checked
- [x] Coloc direction across all 100 candidates (18/10/2026): 14 called (5 strong); model lean agrees with 1/4 strong; calibration vs GenAge 7/15 (chance); 3 parental-longevity attained-age GWAS coded higher=earlier death, auto-excluded
- [ ] Verify Atkins 2021 frailty-index orientation (no anchor found) and Roberts 2020 youthful-appearance coding from the papers
- [ ] Extend audit to Hamilton 2005 / Lee 2003 if supplements become retrievable
- [ ] Full-text read of the ELOVL2 retina paper (Chen 2020)
- [ ] Systematic literature screen of the remaining robust candidates (could be one subagent per gene)
- [ ] Direction: mammal-only training still pending more labels
- [ ] Coloc calibration has no power (15 labelled genes): consider mouse knockout lifespan data (MGI phenotypes) or human LoF burden direction as an independent direction benchmark
