#!/bin/bash

set -euo pipefail

BAMFILE="/mnt/data01/ahaehnel/tRNA_RNome/tRNA_RNome.bam"
TRNA_REF="/mnt/data01/ahaehnel/tRNA_RNome/reference/Step3_hg38_Homo_sapiens_47seq20251209.fa"
NOTRNA_GENOME_REF="/mnt/data01/ahaehnel/tRNA_RNome/reference/GRCh38_no_tRNA.p14.genome.fa"

#add splint adapters to reference
ref_basename="${TRNA_REF%.*}"
python attach_splintadapters_to_ref.py --input_ref "$TRNA_REF" --output "${ref_basename}.splint_adapters.fa"

#filter to tRNA legnth
bam_basename="${BAMFILE%.*}"
samtools view -@ 32 -b -e 'length(seq) >= 55 && length(seq) <= 250' "$BAMFILE" > "${bam_basename}.l_filtered.bam"

#convert to fastq.gz
samtools fastq -@ 32 -T "*" "${bam_basename}.l_filtered.bam" | gzip >  "${bam_basename}.l_filtered.fastq.gz"

#align to no_tRNA genome and keep only non aligning reads 
minimap2 -t 8 -ax sr "$NOTRNA_GENOME_REF" "${bam_basename}.l_filtered.fastq.gz" | samtools view -f4 -hu - | samtools sort --write-index -o "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bam"


#index ref for bwa
bwa index "${ref_basename}.splint_adapters.fa" 

#convert  to fastq.gz
samtools fastq -@ 32 -T "*" "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bam" | gzip >  "${bam_basename}.l_filtered.unaligned_notRNA_hg38.fastq.gz"

#align to tRNA reference
bwa mem -t6 -W 13 -k 6 -T 20 -x ont2d "${ref_basename}.splint_adapters.fa" "${bam_basename}.l_filtered.unaligned_notRNA_hg38.fastq.gz" | samtools view -F4 -hu - | samtools sort -@ 8 --write-index -o "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.bam"

#filter for full coverage of each read 
python filter_bwa_bam_nomulti.py -i "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.bam" -o "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.bam" -d "${bam_basename}.l_filtered.bam" --AS 20 --adapter_len_5 24 --adapter_len_3 33

#sort and index 
samtools sort "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.bam" -@ 8 --write-index  -o "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.sorted.bam" 

rm "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.bam"

#run modkit
modkit pileup \
    "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.sorted.bam" \
    "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.bed" \
    --ref "${ref_basename}.splint_adapters.fa" \
    --threads 16 \
    --filter-threshold 0.8 \
    --modified-bases m5C 2OmeC inosine m6A 2OmeA pseU 2OmeU 2OmeG \
    --mod-threshold m:0.98 \
    --mod-threshold 19228:0.98 \
    --mod-threshold 17596:0.98 \
    --mod-threshold a:0.98 \
    --mod-threshold 69426:0.98 \
    --mod-threshold 17802:0.98 \
    --mod-threshold 19227:0.98 \
    --mod-threshold 19229:0.98 \
    --log-filepath "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.log" \
    --bedrmod

#filter bed file
python filter_splint_from_bed.py --bedfile "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.bed" --reference "${ref_basename}.splint_adapters.fa" --adapterlen5 24 --adapterlen3 33 --mincoverage 20 --minfreq 10 --output "${bam_basename}.l_filtered.unaligned_notRNA_hg38.bwa_aligned.full_length.filtered.bed" 





