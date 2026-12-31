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

## 分步处理双端 FASTQ

已激活环境时直接从 00 开始。以下每条命令独立运行，在仓库根目录逐步执行。示例的亲本、时期和文件名均为虚构。旧版合并脚本保留，分步处理时不用运行它们。

### 00–01 样本与文件校验

在仓库外保留交付目录。文件名示例为 `../delivery/Rawdata/P1-T1-1/P1-T1-1_R1.fq.gz`，另有同名 R2。指定实际文件名中的大小写，时期列自动转成大写。样本名保留原样。脚本不递归搜集其他项目的文件。

```bash
python3 steps/00_prepare.py ../delivery/Rawdata --parents P1 P2 --stages T1 T2 --reps 3
cat work/samples.tsv
python3 steps/01_md5.py ../delivery/md5.txt
```

示例应有 12 个文库和 24 条校验记录。检查表中每个样本的归属，以及日志最后的 `PASS 24/24`。支持每行一个校验值和一个文件名的清单，按文件名匹配。更换原始文件后重新校验。每个批次使用独立工作目录。

### 02–03 质控和清洗

```bash
export THREADS=4
bash steps/02_fastqc.sh raw
bash steps/03_fastp.sh
bash steps/02_fastqc.sh clean
```

各步分别输出到 `work/report_raw`、`work/report_fastp`、`work/report_clean`。核对文库数量、接头、保留率、GC 及末端质量。线程数请按服务器分配额度设置。

### 04–07 比对、建库方向复核及计数

准备同版本的 `ref/genome.fa` 和注释。基因级外显子注释 `ref/exons.saf` 或含 exon 和 gene_id 的 `ref/genes.gtf` 二选一。若已有同一参考序列的 HISAT2 索引，可将完整索引按 `work/index/genome.*.ht2` 或 `.ht2l` 放置，跳过 04。

```bash
bash steps/04_index.sh
bash steps/05_align.sh
bash steps/06_strand.sh
cat work/strand.tsv
# 仅以已确认非链特异性建库为例
bash steps/07_counts.sh 0
```

查看 `work/logs/*.hisat2.log` 及 `work/counts.txt.summary`。06 按模板抽取约 1%，以同一注释对三个方向分别计数。fraction1 为 s1/(s1+s2)，接近 0.5 支持非链特异，接近 1 或 0 分别支持正向或反向。结合建库记录、分配片段数和重复一致性选择 0、1 或 2。结果不一致时先核对文库，勿混用同一参数。

### 08–10 表达量、重复一致性和差异检验

```bash
Rscript steps/08_tpm.R
Rscript steps/09_qc.R
# 查看样本分组、PCA 和相关性后，再指定对照亲本
Rscript steps/10_deseq2.R P1
```

在 `results/work/` 中查看原始计数、TPM、Pearson、PCA 和每个时期的全基因结果。P1 是对照，正值代表 P2 较高。仅适用于两个亲本、独立重复的分组设计。若组织或建库批次与时期重合，避免将跨时期差异解释为单一时间效应。

### 11–12 提取家族成员与聚类绘图

在 `work/family.tsv` 填写制表符分隔的两列，表头为 `gene` 和 `name`，依次存放与计数表一致的基因 ID 和展示名。前面各步不需要该文件。

```bash
Rscript steps/11_family.R
python3 scripts/03_heatmap.py work
```

查看 `results/work/family.tsv`、`TPM.pdf`、`log2FC.pdf` 及 `cluster.*`。改变家族名单只需重跑这两步。若改变计数参数则从 07 重新执行后续步骤。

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
