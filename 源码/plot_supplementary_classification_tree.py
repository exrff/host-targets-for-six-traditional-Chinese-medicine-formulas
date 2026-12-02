"""Draw Supplementary Figure S1: PSH/BIR/IV classification tree."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "补充数据"
OUT_DIR = PACKAGE / "图件"


def box(ax, x, y, w, h, text, facecolor, edgecolor="#334155", fontsize=8.5, weight="normal"):
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.018,rounding_size=0.02",
        linewidth=1.1,
        edgecolor=edgecolor,
        facecolor=facecolor,
    )
    ax.add_patch(patch)
    ax.text(
        x + w / 2,
        y + h / 2,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        fontweight=weight,
        color="#0F172A",
        linespacing=1.18,
    )
    return patch


def arrow(ax, start, end, color="#64748B", lw=1.1):
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops=dict(arrowstyle="-|>", lw=lw, color=color, shrinkA=3, shrinkB=3),
    )


def draw() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]

    fig, ax = plt.subplots(figsize=(12.6, 7.4), facecolor="white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    box(
        ax,
        0.34,
        0.89,
        0.32,
        0.075,
        "人宿主匹配靶点\nHERB 与宿主背景交集",
        "#E8F1FA",
        "#477FB8",
        fontsize=10,
        weight="bold",
    )
    box(
        ax,
        0.08,
        0.77,
        0.84,
        0.065,
        "输入：Reactome 通路与靶点关键词、宿主靶点来源、HERB 证据",
        "#F8FAFC",
        "#94A3B8",
        fontsize=8.4,
    )
    arrow(ax, (0.50, 0.89), (0.50, 0.835))

    checks = [
        (
            0.055,
            "判定 IV",
            "病毒入侵或复制相关\n宿主与病毒相互作用\n抗病毒状态",
            "#DCEEFF",
            "#3B82B6",
        ),
        (
            0.365,
            "判定 PSH",
            "组织修复、细胞保护\n氧化应激、细胞死亡\n代谢或屏障恢复、炎症消退",
            "#E6F4EA",
            "#3B8C6E",
        ),
        (
            0.675,
            "判定 BIR",
            "免疫防御与协调\n细胞因子、干扰素、抗原呈递\n白细胞与补体通路",
            "#F3E8FF",
            "#7C3FA0",
        ),
    ]

    for x, title, detail, fill, edge in checks:
        box(ax, x, 0.60, 0.27, 0.115, f"{title}\n{detail}", fill, edge, fontsize=8.0, weight="bold")
        arrow(ax, (0.50, 0.77), (x + 0.135, 0.715))
        label = title.rsplit(" ", 1)[-1]
        box(ax, x + 0.045, 0.48, 0.18, 0.06, f"满足规则时保留 {label}", "#FFFFFF", edge, fontsize=8.4, weight="bold")
        arrow(ax, (x + 0.135, 0.60), (x + 0.135, 0.54), edge)

    box(
        ax,
        0.36,
        0.37,
        0.28,
        0.07,
        "多标签判定\n保留各项满足规则的标签",
        "#FFF7ED",
        "#D1853A",
        fontsize=8.8,
        weight="bold",
    )
    for x in [0.19, 0.50, 0.81]:
        arrow(ax, (x, 0.48), (0.50, 0.44))

    box(
        ax,
        0.08,
        0.24,
        0.36,
        0.085,
        "自动主标签排序\n有明确病毒相关宿主证据时优先 IV\n其余按 PSH、BIR 顺序判定\n无可归类证据时记为未判定",
        "#F8FAFC",
        "#64748B",
        fontsize=8.0,
    )
    box(
        ax,
        0.56,
        0.24,
        0.36,
        0.085,
        "歧义标记与人工复核\n单、双、三标签分别为低、中、高歧义\n未判定、高歧义、多效性及候选\n网络靶点进入复核",
        "#F8FAFC",
        "#64748B",
        fontsize=8.0,
    )
    ax.plot([0.26, 0.74], [0.350, 0.350], color="#64748B", lw=1.1)
    ax.plot([0.50, 0.50], [0.350, 0.370], color="#64748B", lw=1.1)
    arrow(ax, (0.26, 0.350), (0.26, 0.328))
    arrow(ax, (0.74, 0.350), (0.74, 0.328))

    box(
        ax,
        0.13,
        0.08,
        0.74,
        0.085,
        "抗炎与炎症消退相关证据归入 PSH。\n赋予 BIR 需另有免疫防御、激活、监视或协调相关证据。\n标签仅标识过程关联，未编码方药调控的方向。",
        "#FEF3C7",
        "#D97706",
        fontsize=8.0,
        weight="bold",
    )
    arrow(ax, (0.50, 0.24), (0.50, 0.165), "#D97706")

    svg_path = OUT_DIR / "figure_s1_psh_bir_iv_classification_tree.svg"
    png_path = OUT_DIR / "figure_s1_psh_bir_iv_classification_tree.png"
    fig.savefig(svg_path, bbox_inches="tight")
    fig.savefig(png_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(png_path, dpi=360, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")


if __name__ == "__main__":
    draw()

