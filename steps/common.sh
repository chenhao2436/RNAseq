# 在仓库根目录执行各步骤，使用当前环境中的命令。
set -euo pipefail
threads=${THREADS:-4}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "THREADS 需要正整数"; exit 1; }
mkdir -p work/logs
cmp -s work/md5.ok work/samples.tsv || { echo "请先完成步骤 00 和 01"; exit 1; }
mapfile -t samples < <(awk -F '\t' 'NR>1 {print $1}' work/samples.tsv)
((${#samples[@]} > 0))

# 抽样和正式计数使用相同注释。两个文件只选一个。
count_pairs() {
    local strand=$1 output=$2
    shift 2
    local -a annotation
    if [[ -s ref/exons.saf && ! -e ref/genes.gtf ]]; then
        annotation=(-F SAF -a ref/exons.saf)
    elif [[ -s ref/genes.gtf && ! -e ref/exons.saf ]]; then
        annotation=(-t exon -g gene_id -a ref/genes.gtf)
    else
        echo "请提供 ref/exons.saf 或 ref/genes.gtf，二选一" >&2
        exit 1
    fi
    featureCounts -T "$threads" -p --countReadPairs -s "$strand" "${annotation[@]}" -o "$output" "$@"
}
