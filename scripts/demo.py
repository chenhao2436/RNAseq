"""只生成模拟计数、分组表及家族名单，不需要真实序列。"""
import csv
import random
from pathlib import Path

random.seed(42)
out = Path("demo")
out.mkdir(exist_ok=True)
samples = [(f"{g}_{t}_{i}", g, t) for t in ("T1", "T2")
           for g in ("P1", "P2") for i in range(1, 4)]

with (out / "samples.tsv").open("w") as f:
    print("sample", "parent", "stage", sep="\t", file=f)
    for row in samples:
        print(*row, sep="\t", file=f)

with (out / "family.tsv").open("w") as f:
    print("gene", "name", sep="\t", file=f)
    for i in range(1, 9):
        print(f"Mock{i:04}", f"Family{i}", sep="\t", file=f)

# 生成近似 featureCounts 的表头。前六列为注释，其余为整数计数。
with (out / "counts.txt").open("w") as f:
    table = csv.writer(f, delimiter="\t", lineterminator="\n")
    table.writerow(["Geneid", "Chr", "Start", "End", "Strand", "Length"]
                   + [s for s, _, _ in samples])
    for i in range(1, 2001):
        length = random.randint(600, 2400)
        base = random.uniform(40, 800)
        counts = []
        for _, parent, stage in samples:
            mean = base
            if stage == "T2" and 200 <= i < 500:
                mean *= 3
            if parent == "P2" and stage == "T1" and i % 20 == 1:
                mean *= 5
            if parent == "P2" and stage == "T2" and i % 20 == 2:
                mean /= 5
            counts.append(round(mean * random.lognormvariate(0, 0.18)))
        start = i * 3000
        table.writerow([f"Mock{i:04}", "sim", start, start+length-1, "+", length] + counts)
