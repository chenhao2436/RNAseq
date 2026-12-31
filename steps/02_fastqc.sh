#!/usr/bin/env bash
source steps/common.sh
mode=${1:-raw}
case "$mode" in
    raw)   dir=raw ;;
    clean) dir=work/clean ;;
    *) echo "请选择 raw 或 clean"; exit 1 ;;
esac
out=work/qc_$mode
mkdir -p "$out"
files=()
for id in "${samples[@]}"; do
    files+=("$dir/${id}_R1.fq.gz" "$dir/${id}_R2.fq.gz")
done
for f in "${files[@]}"; do
    [[ -s "$f" ]] || { echo "文件缺失或为空 $f"; exit 1; }
done
fastqc -t "$threads" -o "$out" "${files[@]}"
multiqc "$out" -o "work/report_$mode" -f
