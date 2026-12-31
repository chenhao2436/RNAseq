#!/usr/bin/env bash
source steps/common.sh
mkdir -p work/{clean,fastp}
for id in "${samples[@]}"; do
    echo "$(date) $id"
    fastp -w "$threads" -i "raw/${id}_R1.fq.gz" -I "raw/${id}_R2.fq.gz" \
        -o "work/clean/${id}_R1.fq.gz" -O "work/clean/${id}_R2.fq.gz" \
        -j "work/fastp/$id.json" -h "work/fastp/$id.html" 2>"work/logs/$id.fastp.log"
done
multiqc work/fastp -o work/report_fastp -f
