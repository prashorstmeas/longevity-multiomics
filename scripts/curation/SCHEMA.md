# Worm RNAi lifespan extraction schema

One CSV per source in `data/curation/<source_id>.csv`, one row per RNAi clone per trial/panel
(non-significant rows included; vector/control rows excluded). Columns, in order:

| column | meaning |
|---|---|
| source_id | murphy2003, hansen2005, curran2007, sinha2014 |
| table | e.g. "Table 2s", "Table S1" |
| panel | panel letter / page / trial id, else blank |
| sequence_name | cosmid/ORF ID as printed (e.g. C06B3.4, Y54G11A.5b), else blank |
| gene_name_as_printed | gene symbol or description as printed |
| combined_rnai | 1 if a combination of clones, else 0 |
| murphy_class | Murphy 2003 DAF-16 class ("1"/"2"), else blank |
| strain_background | genotype as printed |
| condition | temperature / timing / food as printed |
| rnai_mean | mean (or restricted mean) adult lifespan, days |
| rnai_se | standard error, or blank |
| control_mean | vector control mean for that trial/panel |
| pct_of_control | as printed, or 100 + printed % extension, or 100*rnai_mean/control_mean (note if computed) |
| p_value | numeric; "<0.0001" -> 0.0001 |
| p_is_upper_bound | 1 if printed with "<", else 0 |
| significant_p05 | 1 if p < 0.05, else 0 |
| effect | shorten / extend (significant only) / ns |
| verbatim_row | the row exactly as printed (or the displayed cell values joined by spaces) |
| notes | ambiguities, computed fields, duplicates, footnotes |
