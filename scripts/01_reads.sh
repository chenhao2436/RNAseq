#!/usr/bin/env bash
# 从仓库根目录运行。双端 FASTQ，使用同版参考与 GTF。
set -euo pipefail
strand=${1:?请指定链方向 0、1 或 2}
[[ $strand =~ ^[012]$ ]] || exit 2
mkdir -p work/{clean,qc,bam,logs,index}
(cd raw && md5sum -c MD5.txt) > work/logs/md5.txt
hisat2-build -p 4 ref/genome.fa work/index/genome
bams=()
while IFS=$'\t' read -r id parent stage; do
    [[ $id =~ ^[a-zA-Z0-9_.-]+$ ]] || exit 2
    r1=raw/${id}_R1.fq.gz
    r2=raw/${id}_R2.fq.gz
    prefix=work/clean/$id
    fastqc -t 2 -o work/qc "$r1" "$r2"
    fastp -w 4 -i "$r1" -I "$r2" -o "$prefix.1.fq.gz" -O "$prefix.2.fq.gz" \
        -j "work/qc/$id.json" -h "work/qc/$id.html" 2>"work/logs/$id.fastp.log"
    fastqc -t 2 -o work/qc "$prefix.1.fq.gz" "$prefix.2.fq.gz"

    # 直接生成排序后的 BAM，省去大体积 SAM。
    bam=work/bam/$id.bam
    hisat2 -p 4 -x work/index/genome -1 "$prefix.1.fq.gz" -2 "$prefix.2.fq.gz" \
        2>"work/logs/$id.hisat2.log" | samtools sort -@ 2 -o "$bam" -
    samtools quickcheck "$bam"
    samtools index "$bam"
    bams+=("$bam")
done < <(tail -n +2 work/samples.tsv)

featureCounts -T 4 -p --countReadPairs -s "$strand" -t exon -g gene_id \
    -a ref/genes.gtf -o work/counts.txt "${bams[@]}"
multiqc work/qc work/logs work/counts.txt.summary -o work/report -f
