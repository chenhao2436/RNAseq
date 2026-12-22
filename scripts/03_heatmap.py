"""按基因聚类，样本按 samples.tsv 排列。"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.cluster.hierarchy import dendrogram, linkage


def read_tsv(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_data(folder):
    samples = [r["sample"] for r in read_tsv(Path(folder) / "samples.tsv")]
    rows = read_tsv(Path("results") / folder / "family.tsv")
    names = np.array([r["name"] for r in rows])
    # 只取生物学重复，避免误读组均值、log2FC 或 padj。
    tpm = np.array([[float(r[s]) for s in samples] for r in rows])
    if len(samples) < 2 or len(set(samples)) != len(samples):
        raise ValueError("至少需要两个样本，且样本名不能重复")
    if not np.isfinite(tpm).all() or (tpm < 0).any():
        raise ValueError("请检查缺失值、无穷值或负数。TPM 为 0 可以保留")

    log = np.log2(tpm + 1)
    keep = np.ptp(log, axis=1) > 0
    if not keep.all():
        print("跳过表达恒定的基因，仅影响本图：", ", ".join(names[~keep]))
    if keep.sum() < 2:
        raise ValueError("行聚类至少需要两个表达有变化的基因")
    x = log[keep]
    z = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, ddof=1, keepdims=True)
    return names[keep], samples, z


def plot(names, samples, z, out):
    # 左侧为表达聚类树。热图与树使用同一叶序。
    links = linkage(z, method="average", metric="euclidean", optimal_ordering=True)
    height = max(3, len(names) * 0.32)
    width = max(4, len(samples) * 0.38)
    fig, (tree, grid) = plt.subplots(1, 2, figsize=(width + 1, height),
                                    gridspec_kw={"width_ratios": [1, width]})
    fig.subplots_adjust(left=0, bottom=0, right=1, top=1, wspace=0)
    with plt.rc_context({"lines.linewidth": 0.7}):
        order = dendrogram(links, orientation="left", ax=tree, no_labels=True,
                           link_color_func=lambda _: "#606060")["leaves"]
    tree.invert_yaxis()
    tree.axis("off")

    palette = LinearSegmentedColormap.from_list(
        "expression", ["#2166ac", "#819ac7", "#f7f7f7", "#dc8b84", "#b2182b"], 1025)
    cells = grid.pcolormesh(z[order], cmap=palette, vmin=-3, vmax=3,
                            edgecolors="#bfbfbf", linewidth=0.35)
    grid.invert_yaxis()
    grid.yaxis.tick_right()
    grid.set_yticks(np.arange(len(names)) + 0.5, names[order], fontstyle="italic")
    grid.set_xticks(np.arange(len(samples)) + 0.5, samples, rotation=90)
    grid.tick_params(length=0, pad=5)
    for edge in grid.spines.values():
        edge.set_visible(False)

    # 按最长基因名的实际宽度摆放色标。
    fig.canvas.draw()
    right = grid.get_tightbbox(fig.canvas.get_renderer()).x1 / fig.bbox.width
    h = min(0.55, 1.65 / height)
    bar = fig.add_axes([right + 0.025, 1 - h, 0.11 / (width + 1), h])
    fig.colorbar(cells, cax=bar, ticks=range(-3, 4)).outline.set_visible(False)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / ("cluster." + ext), dpi=500, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", choices=["demo", "work"])
    folder = parser.parse_args().folder
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "pdf.fonttype": 42})
    plot(*load_data(folder), Path("results") / folder)
