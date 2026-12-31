#!/usr/bin/env bash
source steps/common.sh
mkdir -p work/strand
# 按模板名抽取约 1% 的片段，同一片段的两端一起保留。
bams=()
for id in "${samples[@]}"; do
    sub=work/strand/$id.bam
    samtools view -b -s 42.01 -o "$sub" "work/bam/$id.bam"
    bams+=("$sub")
done
for s in 0 1 2; do
    count_pairs "$s" "work/strand/s$s.txt" "${bams[@]}"
done
# 按列取每个样本分配成功的片段数。比例接近 0.5 支持非链特异。
paste <(tail -n +2 work/samples.tsv | cut -f1) \
    <(awk '$1=="Assigned"{for(i=2;i<=NF;i++) print $i}' work/strand/s0.txt.summary) \
    <(awk '$1=="Assigned"{for(i=2;i<=NF;i++) print $i}' work/strand/s1.txt.summary) \
    <(awk '$1=="Assigned"{for(i=2;i<=NF;i++) print $i}' work/strand/s2.txt.summary) |
    awk 'BEGIN{OFS="\t"; print "sample","s0","s1","s2","fraction1"}
         NF!=4{exit 1}
         {print $1,$2,$3,$4,($3+$4 ? $3/($3+$4) : "NA")}' |
    tee work/strand.tsv
