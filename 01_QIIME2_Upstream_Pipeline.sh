#!/bin/bash
# ==============================================================================
# Script Name: 01_QIIME2_Upstream_Pipeline.sh
# Description: Comprehensive QIIME 2 pipeline for raw amplicon sequence processing.
#              This standardized pipeline automates data import, primer trimming, 
#              DADA2 denoising, rigorous quality filtering (targeted removal of 
#              contaminated samples), feature table merging, closed-reference 
#              clustering against SILVA 138, and phylogeny construction.
# ==============================================================================

set -e # Exit immediately if a command exits with a non-zero status
shopt -s nullglob

echo "Step 1: Importing raw sequencing data (Single-End and Paired-End)..."
# ------------------------------------------------------------------------------
# 1. Data Import
# ------------------------------------------------------------------------------
for SE_CSV in manifest_SE_*.csv; do
PRIMER_NAME=$(echo "$SE_CSV" | sed 's/manifest_SE_//;s/.csv//')
OUTPUT_QZA="demux_SE_${PRIMER_NAME}.qza"
if [ ! -s "$OUTPUT_QZA" ]; then
qiime tools import --type 'SampleData[SequencesWithQuality]' \
--input-path "$SE_CSV" --output-path "$OUTPUT_QZA" \
--input-format SingleEndFastqManifestPhred33V2
fi
done

for PE_CSV in manifest_PE_*.csv; do
PRIMER_NAME=$(echo "$PE_CSV" | sed 's/manifest_PE_//;s/.csv//')
OUTPUT_QZA="demux_PE_${PRIMER_NAME}.qza"
if [ ! -s "$OUTPUT_QZA" ]; then
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
--input-path "$PE_CSV" --output-path "$OUTPUT_QZA" \
--input-format PairedEndFastqManifestPhred33V2
fi
done

echo "Step 2: Trimming specific primers via Cutadapt..."
# ------------------------------------------------------------------------------
# 2. Primer Trimming
# ------------------------------------------------------------------------------
get_primers() {
  case "$1" in
  "27f_533r")   FWD="AGRGTTTGATYNTGGCTCAG"; REV="TTACCGCGGCTGCTGGCAC" ;;
  "338f_806r")  FWD="ACTCCTACGGGAGGCAGCAG"; REV="GGACTACHVGGGTWTCTAAT" ;;
  "341f_805r")  FWD="CCTACGGGNGGCWGCAG";    REV="GACTACHVGGGTATCTAATCC" ;;
  "341f_806r")  FWD="CCTACGGGNGGCWGCAG";    REV="GGACTACHVGGGTWTCTAAT" ;;
  "515f_806r")  FWD="GTGCCAGCMGCCGCGGTAA";  REV="GGACTACHVGGGTWTCTAAT" ;;
  "515f_907r")  FWD="GTGCCAGCMGCCGCGGTAA";  REV="CCGTCAATTCMTTTRAGTTT" ;;
  "520f_806r")  FWD="AYTGGGYDTAAAGNG";      REV="GGACTACHVGGGTWTCTAAT" ;;
  "730f_1101r") FWD="GGGAGTRTAARGC";        REV="CTHCAKAAASCRG" ;;
  "779f_1193r") FWD="AACMGGATTAGATACCCKG";  REV="ACGTCATCCCCACCTTCC" ;;
  "v4f_v4r")    FWD="GTGYCAGCMGCCGCGGTAA";  REV="GGACTACNVGGGTWTCTAAT" ;;
  *)            FWD=""; REV="" ;;
  esac
}

# Trim Paired-End data
for PE_QZA in demux_PE_*.qza; do
PRIMER_NAME=$(echo "$PE_QZA" | sed 's/demux_PE_//;s/.qza//')
get_primers "$PRIMER_NAME"
[ -z "$FWD" ] && continue

OUTPUT_QZA="trimmed_PE_${PRIMER_NAME}.qza"
if [ ! -f "$OUTPUT_QZA" ]; then
qiime cutadapt trim-paired \
--i-demultiplexed-sequences "$PE_QZA" \
--p-front-f "$FWD" --p-front-r "$REV" \
--o-trimmed-sequences "$OUTPUT_QZA" > /dev/null 2>&1
fi
done

echo "Step 3: Executing DADA2 denoising for ASV resolution..."
# ------------------------------------------------------------------------------
# 3. DADA2 Denoising
# ------------------------------------------------------------------------------
for qza_file in trimmed_PE_*.qza; do
PRIMER_TYPE=$(basename "$qza_file" .qza | sed 's/trimmed_//')
if [ ! -f "table_${PRIMER_TYPE}.qza" ]; then
# Assign specific truncation lengths based on primer sets
case "$PRIMER_TYPE" in
"PE_338f_806r") trunc_f=265; trunc_r=240 ;;
"PE_341f_805r") trunc_f=240; trunc_r=230 ;;
"PE_341f_806r") trunc_f=260; trunc_r=225 ;;
"PE_515f_806r") trunc_f=220; trunc_r=200 ;;
"PE_515f_907r") trunc_f=240; trunc_r=180 ;;
"PE_520f_806r") trunc_f=180; trunc_r=170 ;;
"PE_779f_1193r") trunc_f=260; trunc_r=230 ;;
*) continue ;;
esac

qiime dada2 denoise-paired \
--i-demultiplexed-seqs "$qza_file" \
--p-trunc-len-f $trunc_f \
--p-trunc-len-r $trunc_r \
--p-n-threads 0 \
--o-table "table_${PRIMER_TYPE}.qza" \
--o-representative-sequences "rep-seqs_${PRIMER_TYPE}.qza" \
--o-denoising-stats "denoising-stats_${PRIMER_TYPE}.qza"
fi
done

echo "Step 4: Rigorous quality filtering (Targeted removal of contaminated samples)..."
# ------------------------------------------------------------------------------
# 4. Quality Control: Exclusion of identified contaminated samples
# ------------------------------------------------------------------------------
if [ -f "table_PE_338f_806r.qza" ]; then
echo "sample-id" > bad_samples.txt
for i in {20012074..20012080} {20012082..2109}; do
echo "SRR${i}" >> bad_samples.txt
done

qiime feature-table filter-samples \
--i-table table_PE_338f_806r.qza \
--m-metadata-file bad_samples.txt \
--p-exclude-ids \
--o-filtered-table table_PE_338f_806r_clean.qza

qiime feature-table filter-seqs \
--i-data rep-seqs_PE_338f_806r.qza \
--i-table table_PE_338f_806r_clean.qza \
--o-filtered-data rep-seqs_PE_338f_806r_clean.qza

mv table_PE_338f_806r.qza table_PE_338f_806r_BACKUP.qza
mv rep-seqs_PE_338f_806r.qza rep-seqs_PE_338f_806r_BACKUP.qza
mv table_PE_338f_806r_clean.qza table_PE_338f_806r.qza
mv rep-seqs_PE_338f_806r_clean.qza rep-seqs_PE_338f_806r.qza
fi

echo "Step 5: Merging multi-run FeatureTables and Representative Sequences..."
# ------------------------------------------------------------------------------
# 5. Merging DADA2 Outputs
# ------------------------------------------------------------------------------
TABLE_ARGS=()
SEQ_ARGS=()

for table in table_*.qza; do
if [[ "$table" != *"BACKUP"* ]]; then TABLE_ARGS+=("--i-tables" "$table"); fi
done
for seq in rep-seqs_*.qza; do
if [[ "$seq" != *"BACKUP"* ]]; then SEQ_ARGS+=("--i-data" "$seq"); fi
done

qiime feature-table merge "${TABLE_ARGS[@]}" --o-merged-table merged_table.qza
qiime feature-table merge-seqs "${SEQ_ARGS[@]}" --o-merged-data merged_rep_seqs.qza

echo "Step 6: Closed-reference clustering against SILVA 138..."
# ------------------------------------------------------------------------------
# 6. Vsearch Clustering (99% identity)
# ------------------------------------------------------------------------------
if [ ! -f "clustered_table.qza" ]; then
qiime vsearch cluster-features-closed-reference \
--i-table merged_table.qza \
--i-sequences merged_rep_seqs.qza \
--i-reference-sequences reference_db/silva-138-99-seqs.qza \
--p-perc-identity 0.99 \
--p-threads 0 \
--o-clustered-table clustered_table.qza \
--o-clustered-sequences clustered_rep_seqs.qza \
--o-unmatched-sequences unmatched.qza
fi

echo "Step 7: Constructing Phylogenetic Tree..."
# ------------------------------------------------------------------------------
# 7. Phylogeny Alignment
# ------------------------------------------------------------------------------
if [ ! -f "rooted_tree.qza" ]; then
qiime phylogeny align-to-tree-mafft-fasttree \
--i-sequences clustered_rep_seqs.qza \
--p-n-threads auto \
--o-alignment aligned_rep_seqs.qza \
--o-masked-alignment masked_aligned_rep_seqs.qza \
--o-tree unrooted_tree.qza \
--o-rooted-tree rooted_tree.qza
fi

echo "Pipeline execution completed successfully."
