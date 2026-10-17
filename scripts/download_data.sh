#!/usr/bin/env bash
# Download every public input into data/raw/. ~3.7 GB, mostly GTEx TPM.
# All sources are public summary-level resources; no individual-level data.
set -euo pipefail
cd "$(dirname "$0")/../data/raw"
mkdir -p hagr gwas gtex string ortho gnomad reactome prot epi ewas
get() { [ -s "$1" ] || curl -fL --retry 3 -o "$1" "$2"; }

H=https://genomics.senescence.info
for f in genes/human_genes.zip genes/models_genes.zip longevity/longevity_genes.zip cells/cellAge.zip \
         cells/cellSignatures.zip uarrays/signatures_supplement.zip diet/dataset.zip; do
  get "hagr/${f//\//_}" "$H/$f"
  d="hagr/$(basename "${f//\//_}" .zip)"; mkdir -p "$d"; unzip -oq "hagr/${f//\//_}" -d "$d"
done

get gwas/gwas_catalog_associations.zip https://www.ebi.ac.uk/gwas/api/search/downloads/associations/v1.0.2

G=https://storage.googleapis.com/adult-gtex
get gtex/subject_phenotypes.txt $G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
get gtex/sample_attributes.txt $G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
get gtex/gene_tpm.gct.gz $G/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz

S=https://stringdb-downloads.org/download
get string/9606.protein.links.detailed.v12.0.txt.gz $S/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz
get string/9606.protein.info.v12.0.txt.gz $S/protein.info.v12.0/9606.protein.info.v12.0.txt.gz

get ortho/hgnc_complete_set.txt https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
get ortho/alliance_orthology.tsv.gz https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz
get gnomad/gnomad.v4.1.constraint_metrics.tsv https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv
get reactome/NCBI2Reactome.txt https://reactome.org/download/current/NCBI2Reactome.txt

SP=https://static-content.springer.com/esm
get prot/lehallier2019_MOESM3.xlsx "$SP/art%3A10.1038%2Fs41591-019-0673-2/MediaObjects/41591_2019_673_MOESM3_ESM.xlsx"
get prot/argentieri2024_MOESM3.xlsx "$SP/art%3A10.1038%2Fs41591-024-03164-7/MediaObjects/41591_2024_3164_MOESM3_ESM.xlsx"

B=https://raw.githubusercontent.com/bio-learn/biolearn/master/biolearn/data
for c in Horvath1 Horvath2 Hannum Lin Zhang_10 PhenoAge DunedinPACE GrimAgeV2 YingCausAge YingDamAge YingAdaptAge; do
  get "epi/clock_$c.csv" "$B/$c.csv"
done
Z=https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno
get epi/HM450.hg38.manifest.gencode.v36.tsv.gz $Z/HM450/HM450.hg38.manifest.gencode.v36.tsv.gz
get epi/EPIC.hg38.manifest.gencode.v36.tsv.gz $Z/EPIC/EPIC.hg38.manifest.gencode.v36.tsv.gz
E=https://www.ewascatalog.org/static//docs
get ewas/ewascatalog-studies.txt.gz $E/ewascatalog-studies.txt.gz
get ewas/ewascatalog-results.txt.gz $E/ewascatalog-results.txt.gz   # ~175 MB
# Open Targets credible sets / L2G are fetched by the pipeline per GWAS study and
# cached under data/raw/opentargets/ (src/lmo/layers/opentargets.py).
echo "done"
