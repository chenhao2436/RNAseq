"""按样本表选取 R1/R2，兼容 Windows、Unix 路径及不同列顺序。"""
import csv
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit("python steps/01_md5.py ../delivery/md5.txt")
stamp = Path("work/md5.ok")
if stamp.exists():
    stamp.unlink()
with open("work/samples.tsv") as f:
    files = [f"{row['sample']}_{r}.fq.gz" for row in csv.DictReader(f, delimiter="\t")
             for r in ("R1", "R2")]
if not files or len(files) != len(set(files)):
    raise SystemExit("样本表为空或存在重复")

# 只读取清单中的文件名与校验值，不直接使用供应商的旧路径。
checks = {}
for line in Path(sys.argv[1]).read_text(encoding="utf-8-sig", errors="replace").splitlines():
    hashes = re.findall(r"\b[0-9a-fA-F]{32}\b", line)
    names = re.findall(r"[\w.-]+\.fq\.gz\b", line.replace("\\", "/"))
    if len(hashes) == len(names) == 1 and names[0] in files:
        name = names[0]
        if name in checks:
            raise SystemExit(f"清单有重复记录 {name}")
        checks[name] = hashes[0].lower()

missing = [name for name in files if name not in checks]
if missing:
    raise SystemExit(f"{len(missing)} 条记录未匹配，请核查清单格式及文件名，例如 {missing[0]}")
for name in files:
    got = subprocess.check_output(["md5sum", "raw/" + name], universal_newlines=True).split()[0]
    if got != checks[name]:
        raise SystemExit(f"FAILED {name}")
    print("OK", name, flush=True)
stamp.write_text(Path("work/samples.tsv").read_text())
print(f"PASS {len(files)}/{len(files)}")
