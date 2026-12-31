#!/usr/bin/env bash
source steps/common.sh
mkdir -p work/bam
for id in "${samples[@]}"; do
    echo "$(date) $id"
    # 管道直接排序，防止产生体积很大的中间 SAM。
    log=work/logs/$id.hisat2.log
    bam=work/bam/$id.bam
    hisat2 -p "$threads" -x work/index/genome \
        -1 "work/clean/${id}_R1.fq.gz" -2 "work/clean/${id}_R2.fq.gz" 2>"$log" |
        samtools sort -@ 2 -o "$bam.tmp.bam" -
    samtools quickcheck "$bam.tmp.bam"
    mv "$bam.tmp.bam" "$bam"
    samtools index "$bam"
    grep 'overall alignment rate' "$log"
done
