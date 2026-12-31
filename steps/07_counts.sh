#!/usr/bin/env bash
source steps/common.sh
strand=${1:?请根据建库记录和抽样结果指定 0、1 或 2}
[[ "$strand" =~ ^[012]$ ]] || exit 2
bams=()
for id in "${samples[@]}"; do
    bams+=("work/bam/$id.bam")
done
samtools quickcheck "${bams[@]}"
count_pairs "$strand" work/counts.txt "${bams[@]}"
head -n 2 work/counts.txt.summary
