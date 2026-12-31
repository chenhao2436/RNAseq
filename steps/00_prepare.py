"""只链接指定的双端文件，不扫描其他目录。"""
import argparse
import re
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("raw", type=Path, help="包含各样本子目录的路径")
p.add_argument("--parents", nargs=2, required=True, metavar=("CONTROL", "TEST"))
p.add_argument("--stages", nargs="+", required=True)
p.add_argument("--reps", type=int, default=3)
args = p.parse_args()
if args.reps < 2 or len(set(args.parents)) != 2:
    p.error("指定两个不同的亲本，每组至少两个独立生物学重复")
if len(set(x.upper() for x in args.stages)) != len(args.stages):
    p.error("时期重复")
if not all(re.fullmatch(r"[A-Za-z0-9]+", x) for x in args.parents + args.stages):
    p.error("亲本和时期代号只用英文字母或数字")

rows = ["sample\tparent\tstage"]
links = {}
for stage in args.stages:
    for parent in args.parents:
        for rep in range(1, args.reps + 1):
            sample = f"{parent}-{stage}-{rep}"
            rows.append(f"{sample}\t{parent}\t{stage.upper()}")
            for read in ("R1", "R2"):
                name = f"{sample}_{read}.fq.gz"
                src = args.raw / sample / name
                if not src.is_file() or not src.stat().st_size:
                    raise SystemExit(f"文件缺失或为空 {src}")
                dest = Path("raw") / name
                if dest.is_symlink() and dest.resolve() == src.resolve():
                    continue
                if dest.is_symlink() or dest.exists():
                    raise SystemExit(f"链接位置已被占用 {dest}")
                links[dest] = src.resolve()

table = Path("work/samples.tsv")
text = "\n".join(rows) + "\n"
if table.exists() and table.read_text() != text:
    raise SystemExit("已有不同的样本表，请在独立目录处理新批次")
for folder in ("raw", "ref", "work/logs", "results/work"):
    Path(folder).mkdir(parents=True, exist_ok=True)
for dest, src in links.items():
    dest.symlink_to(src)
table.write_text(text)
print(text, end="")
print(f"{len(rows)-1} samples, {2*(len(rows)-1)} FASTQ")
