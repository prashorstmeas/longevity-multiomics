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
- [x] Verify Atkins 2021 frailty-index orientation (`PMC8441299`, confirmed higher = worse, `-1`) and Roberts 2020 youthful-appearance coding (`PMC7685007`, confirmed `1 = younger / 0.5 = own age / 0 = older`, `+1`; mixed anchor explained by adiposity/facial-fullness pleiotropy) from primary full texts (25/12/2026)
- [ ] Extend audit to Hamilton 2005 / Lee 2003 if supplements become retrievable
- [ ] Full-text read of the ELOVL2 retina paper (Chen 2020)
- [ ] Systematic literature screen of the remaining robust candidates (could be one subagent per gene)
- [ ] Direction: mammal-only training still pending more labels
- [ ] Coloc calibration has no power (4 gene-level orientation-verified genes): consider mouse knockout lifespan data (MGI phenotypes) or human LoF burden direction as an independent direction benchmark

## Repo audit & remediation (07/12/2026)
- [x] Fix gnomAD v4.1 MANE Select / canonical boolean ranking no-op in `layers/functional.py` (`72.2%` of genes previously got wrong transcript); retain `mis_z` when LOEUF is NaN
- [x] Fix CellAge `"Unclear"` leak into unlabelled candidates (`cur_in_cellage` flag; removes `THRB` from novel list)
- [x] Fix EWAS Catalog missing `beta = "-"` coercion (`21.5%` of merged rows preserved as `NaN` rather than hypomethylated) + age-column childhood exclusion
- [x] Fix `genes.map_symbols()` sentinel guards (`"NA"`/`"NAN"`/`NaN` no longer map to `XK`/`SCN11A`), block non-coding Approved HGNC alias collisions (`GCOM1`/`HLA-H`), prioritise `prev_symbol` over `alias_symbol`, strip HGNC group names, multi-UniProt rescue
- [x] Fix `labels.py` model-organism symbol resolution (worm NCBI `gene_info`, canonical mouse/fly renames, fly Greek letters: `+109` human labels, removing `NDUFA5`/`EIF2S2` from top 100 and `BMAL1`/`POLA1` from validation); exclude `model` co-annotations (`HRAS`) from `genage_human_mammal_cell_human`; mark `"mixed"` `label_source`
- [x] Fix `audit.py` GenAge worm ID resolution (symbol/seq before Entrez fallback + `dic-1 -> ints-6` + `nuc-1` tokenisation): fixes false-positive missing calls for `ints-6`/`nuo-3`/`ZC132.3` (`46` missing, `18` newly labelled human genes, `105/110` agreement)
- [x] Fix `layers/transcriptomics.py` GTEx Hardy modal reference category (drops `89` missing-Hardy samples instead of using `-1` as reference) and `palmer_signature` Q-value clip (`1e-300`)
- [x] Fix `layers/proteomics.py` duplicate-aptamer winner's curse (equal-weight mean `prot_age_z`), multi-UniProt filter, UniProt fallback (`SEPTIN10`/`PALS2`), and `NT-proBNP -> NPPB`
- [x] Fix `layers/genomics.py` & `opentargets.py`: exclude `GCST008748` (alcohol use disorder), remove unused `gene_features()`, emit `gwas_trait_audit.csv` and `opentargets_coverage.csv` directly in `run_pipeline.py`
- [x] Fix `integrate.py` `label_free_score()` zero-inflated GWAS percentile (`_pct_nonzero`), empirical-Bayes probe-density shrinkage, and SomaScan measured-null `/4` vs `/3` penalty; evaluate `ev_proteomics` within measured proteins only
- [x] Fix `model.py`, `evaluate.py`, `run_pipeline.py`, `direction_reweighting.py`: fix `g` shadowing bug in `run_cv`, regularise Task B HGB (`ECE 0.028`) and align `cv.outside` across scripts (eliminating `0.32` vs `0.44` discrepancy), add paralogue-held-out CV, fix `net_log_degree` in `network_features=False` transfer, fix `family_already_labelled` multi-group logic, fix Reactome BH-FDR over all tested pathways on Reactome-annotated candidate pools
- [x] Fix `coloc.py` & `run_coloc_candidates.py`: persist `qtl_study_id`, exclude `_tx_` isoform and `_exon_` QTLs from gene-level direction (`ZFPM2`/`NLGN1` drop to `none`), restrict primary calls to orientation-verified studies (blocking `GCST002403`/`04` sign flip), filter palindromic exposure anchors, fix `rs1051730` strand, fix `table_rows_coloc_cols_ref` orientation and RFC-8259 JSON `null` (`allow_nan=False`)
- [x] Fix `download_data.sh` fresh-clone `mkdir -p data/raw`, atomic temp-file downloads, Europe PMC retry/dir order, EWAS URL double slash; fix `literature.py` `-1` sentinel return leak and `annotate_candidates.py` `0`-hit ambiguity and `0.05` L2G threshold
- [x] Add `[tool.ruff]` and `[tool.pytest.ini_options]` in `pyproject.toml`, clear all 30 ruff warnings, expand `tests/test_core.py` (13 → 22 tests), rebuild all derived caches, rerun entire pipeline/audit/reweighting/coloc suite, regenerate all 5 figures, and reconcile `README.md` against regenerated outputs
- [x] Literature, Alliance orthologue, and Open Targets mouse-phenotype/tractability screen of newly promoted 4/4-robust leads (`CHP1`, `FANCE`, `HNRNPM`, `HOXD3`, `EFNB2`, `RPA2`, `MCM4`) in `results/lead_dossiers_v1.1.csv` + README (25/12/2026)
- [x] Add MIT `LICENSE` (07/12/2026)
