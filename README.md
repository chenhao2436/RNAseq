# RNA-seq 分析笔记

从双端测序文件出发，比较两个亲本在相同取样时期的表达差异，再从全基因结果中提取感兴趣的基因家族。

示例中的 P1、P2、T1、T2、基因编号和计数均为虚构。所有路径相对于仓库根目录。

## 先用模拟数据练习

准备好 Conda 或 micromamba，在仓库根目录执行以下命令。

```bash
micromamba create -y -f environment.yml
micromamba activate rnaseq-demo
python scripts/demo.py
Rscript scripts/02_analysis.R demo
```

使用 Conda 时将前两行的 micromamba 换成 conda。模拟从计数表开始，固定随机种子生成 2 000 个基因和 12 个文库。每个亲本在每个时期有 3 个独立生物学重复。

打开 `results/demo/family.tsv`，先看 Family1 在 T1 的三个重复，再比较两组均值和模型倍数。模拟时给 P2 的 Family1 在 T1 设定了 5 倍的期望计数，给 Family2 在 T2 设定了 1/5 倍。随机波动及文库标准化会使估计值有所偏离。

## 从 FASTQ 开始

1. 按照 `demo/samples.tsv` 和 `demo/family.tsv` 的格式，在本地准备 `work/samples.tsv` 和 `work/family.tsv`。脚本约定用 P1、P2 指代两个亲本，时期用 T1、T2 等简短代号。家族表的 gene 与注释中的 gene_id 一致，行顺序决定热图顺序。
2. 每个样本准备一对文件，如 `raw/P1_T1_1_R1.fq.gz` 和 `raw/P1_T1_1_R2.fq.gz`。校验清单 `raw/MD5.txt` 中的路径相对 raw 目录。
3. 将同一版本的基因组与注释放入 `ref/genome.fa` 和 `ref/genes.gtf`。核对染色体名称、exon 和 gene_id。如果手中是 GFF3，先核对 exon → 转录本 → 基因的归属并转换为 GTF。若已经整理成基因级 SAF，可将计数命令中的 `-t exon -g gene_id -a ref/genes.gtf` 改为 `-F SAF -a ref/genes.saf`。
4. 根据建库记录选择链方向。0 为非链特异，1 为正向，2 为反向。若记录缺失，可先在同一批抽样双端片段上分别计数，比较方向 1 和 2 的 Assigned。接近各半支持非链特异，某一方向明显占优时再核对建库协议。

```bash
# 仅以已确认非链特异的文库为例
bash scripts/01_reads.sh 0
# 检查 work/report 和 work/counts.txt.summary 后继续
Rscript scripts/02_analysis.R work
```

本地分析输出在 `results/work/`。脚本适用于独立重复的简单分组设计。若有配对或批次因素，需根据实验设计调整模型。避免提交原始数据、日志和结果。

## 绘制带行聚类树的表达热图

运行完 02_analysis.R 后，在仓库根目录执行相应命令。已有环境可先运行 `micromamba install -n rnaseq-demo -c conda-forge numpy scipy "matplotlib-base>=3.6"`。

```bash
python scripts/03_heatmap.py demo  # 模拟数据
# 本地数据完成分析后，改用 python scripts/03_heatmap.py work
```

脚本按 `samples.tsv` 的 sample 列，从对应的 `results/demo/family.tsv` 或 `results/work/family.tsv` 读取各重复的 TPM。输出在同一结果目录，包含 500 dpi 的 `cluster.png` 和矢量版 `cluster.pdf`、`cluster.svg`。

- 每行一个基因。先计算 log₂(TPM + 1)，再减去该行均值、除以样本标准差。保留 TPM 为 0 的观测。恒定行的标准差为零，绘图时跳过并打印名称。
- 左侧按表达模式进行层次聚类，使用欧氏距离和平均连接法。右侧标注基因名，横轴按样本表顺序排列，不对样本聚类。
- 蓝、白、红分别表示低于、接近和高于该基因自身的平均水平。色标两端在 −3 和 3 饱和。比较不同基因的表达丰度请查看 TPM 表。

## 每一步看什么

| 步骤 | 方法与输出 | 解读要点 |
|---|---|---|
| 数据核验 | 样本表、MD5、FastQC | 先确认双端配对及重复身份。校验通过只能说明文件一致 |
| 读段过滤 | fastp、MultiQC | 对比过滤前后的接头、末端质量、保留率及各文库数据量 |
| 比对 | HISAT2、SAMtools | 同时看总体比对率、唯一配对和多重比对，关注偏离其他样本的文库 |
| 计数 | featureCounts | 双端按片段计数。比对率高但 Assigned 低时，检查链方向、注释版本及未分配原因 |
| 样本复核 | VST、Pearson、PCA | 看组内重复能否聚集。遇到离群点先核对标签、深度、批次和原始计数 |
| 表达丰度 | TPM.pdf | 先按基因外显子长度校正，再按文库总量缩放到百万。颜色为 log₂(平均 TPM + 1)，数字为平均 TPM |
| 亲本差异 | DESeq2、各时期的全基因表 | 用原始整数计数拟合组合分组模型。各时期分别比较 P2 与 P1，全基因校正后再提取家族 |
| 家族汇总 | family.tsv、log2FC.pdf | 按名单顺序逐行核对丰度、方向、效应大小和重复间波动 |

## 如何把结果写成一段话

**先看整体。** 记录各组检出的成员数及平均 TPM 范围，指出持续高表达和低表达的成员。组均值大于零不代表每个重复都检出。

**再看亲本差异。** 比较方向固定为 P2/P1。log₂FC 为 2 时，模型估计 P2 表达量为 P1 的 4 倍。不要用两组平均 TPM 的比值替代模型估计值。热图蓝色表示负值，红色表示正值。星号要求 padj < 0.05 且 |log₂FC| ≥ 1。NS 表示未同时满足两个条件。

**遇到问号先排查。** 问号表示 padj 缺失。打开对应的全基因表，若 baseMean 为零，检查是否全部为零。若 pvalue 有值但 padj 缺失，检查独立过滤。若 baseMean 大于零且 pvalue 缺失，结合原始计数和 Cook 距离检查异常值。不能单凭平均 TPM 诊断原因。

**最后选一对成员。** 结合系统树、共线性、外显子结构和启动子预测，先交代共同特征，再比较亲本表达差异。预测基序只能提出调控假设。某一期显著、另一期未达标，也不足以证明亲本效应随时期变化。要回答这一问题，需要可比的组织与批次设计以及亲本和时期的交互检验。

## 分析结束后怎样制作 PPT

先用一页交代问题和样本，再用主图展示整体趋势，选一对基因串联结构与表达，最后说明证据边界和下一步验证。
