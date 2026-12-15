#!/bin/bash
# Map C. replicatum JEL 714 RNA-seq (SRR11555543) to the BFD assembly and keep the reads over the gellin locus.
# Needs: transcript_check/sra/SRR11555543/SRR11555543.sra already fetched on the login node (prefetch).
#SBATCH -p epyc
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -J gellin_rnaseq
#SBATCH -o rnaseq_map_%j.out
set -euo pipefail
module load sratoolkit/3.2.0
module load parallel-fastq-dump/0.6.7
module load hisat2/2.2.1
module load samtools/1.19.2
cd "$GELLIN_DIR/transcript_check"
RUN=SRR11555543
W="${SCRATCH:?}/rnaseq"; mkdir -p $W
SRA=sra/$RUN/$RUN.sra
EXPECT=113003163    # ENA read_count for this run (read pairs); both mates must match
parallel-fastq-dump --sra-id $SRA --threads 16 --outdir $W --split-files --gzip --tmpdir "$SCRATCH"
for m in 1 2; do n=$(( $(zcat $W/${RUN}_$m.fastq.gz | wc -l) / 4 )); echo "mate $m reads: $n (expected $EXPECT)"; [ "$n" -eq "$EXPECT" ] || { echo "READ COUNT MISMATCH"; exit 1; }; done
G=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation/Cladochytrium_replicatum_JEL_714/predict_results/Cladochytrium_replicatum_JEL_714.scaffolds.fa.gz
zcat $G > $W/genome.fa
hisat2-build -p 16 -q $W/genome.fa $W/idx > $W/build.log 2>&1
hisat2 -p 16 --dta --max-intronlen 10000 -x $W/idx -1 $W/${RUN}_1.fastq.gz -2 $W/${RUN}_2.fastq.gz --summary-file hisat2_summary.txt 2> hisat2.log | samtools sort -@ 8 -T $W/st -o $W/all.bam -
samtools index $W/all.bam
samtools flagstat $W/all.bam > flagstat.txt
samtools view -b $W/all.bam JAHLKD010000102.1:70000-96000 > locus.bam
samtools index locus.bam
samtools idxstats $W/all.bam > idxstats.txt
rm -f $SRA && echo "sra deleted after count check passed"
echo done
