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
- [ ] Fine-map GWAS loci (e.g. Open Targets L2G or MAGMA on Timmers 2019 parental-lifespan sumstats) instead of positional MAPPED_GENE
- [ ] Add a larger age-EWAS (EWAS Catalog was returning 503 on 10/10/2026)
- [ ] Direction: try mammal-only training (mouse + GenAge-human mammal evidence) once more labels exist
- [ ] Manual literature review of the bold low-literature candidates (HSD17B12, DNAJB4, RIMKLB, PLCB2, KLHL6, MAPK6, OXCT1)
- [x] Push to GitHub (private repo, 10/10/2026)

## Review of 59ff54c (Gemini-assisted edit, 16/10/2026)
- [x] Ablate RWR changes: group-aware inner folds explain the community-CV rise (0.65 -> 0.71); per-seed rescale is noise
- [x] Remove per-seed rescale from `_propagation` (RWR already normalises restart mass)
- [x] Proteomics evidence: rank within SomaScan-measured proteins, zero |z| < 1.96, drop ProtAge from the score
- [x] Test for proteomics scoring; fix comment in group-CV test
- [x] Rerun pipeline, annotation and figures
- [x] Correct README claims (within-community share, BRD1 trait, ATXN2 associations, p_long cut-off) against new results
- [x] Commit lockfile + fixes, push
