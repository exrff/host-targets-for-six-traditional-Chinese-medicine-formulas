"""由原 Mermaid 流程绘制图 2 和图形摘要。图 1 从 PowerPoint 独立导出。"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "图件"
BLUE = "#E7EFF7"
GREEN = "#E7F2EE"
GOLD = "#F8EFE0"
INK = "#1D3545"


def canvas(width, height):
    fig, ax = plt.subplots(figsize=(width, height))
    ax.set(xlim=(0, 100), ylim=(0, 100))
    ax.axis("off")
    fig.subplots_adjust(left=0.015, right=0.985, bottom=0.02, top=0.98)
    return fig, ax


def box(ax, x, y, w, h, label, fill=BLUE):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0.25,rounding_size=1.1",
                                lw=0.8, facecolor=fill, edgecolor="#738998", zorder=2))
    ax.text(x, y, label, ha="center", va="center", color=INK, fontsize=12, linespacing=1.45, zorder=3)


def arrow(ax, a, b):
    ax.annotate("", xy=b, xytext=a, arrowprops={"arrowstyle": "-|>", "lw": 1.1, "color": "#607788"})


def finish(fig, name):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=360, facecolor="white")
    plt.close(fig)



def figure2():
    fig, ax = canvas(8.3, 5.0)
    box(ax, 25, 87, 45, 19, "6 首方剂，81 条组成记录\n46 种药材及组分", BLUE)
    box(ax, 75, 87, 45, 19, "BioGRID、Reactome\n8 632 个候选人宿主靶点", GREEN)
    box(ax, 25, 62, 45, 17, "HERB 提取、证据分层与符号统一\n257 个候选靶点", BLUE)
    arrow(ax, (25, 77), (25, 71))
    arrow(ax, (25, 53), (39, 44))
    arrow(ax, (75, 77), (62, 44))
    box(ax, 50, 34, 72, 18, "基因符号匹配与 Reactome 通路注释\n140 个靶点，418 个药材–靶点对，770 条方剂展开记录", GOLD)
    for x, label in (
        (17, "多标签判定\n分层汇总与复核"),
        (50, "靶点投影与\n描述性排序"),
        (83, "配方固定的置换参照\n检验标签相似程度"),
    ):
        arrow(ax, (50, 24.5), (x, 18))
        box(ax, x, 9.5, 31, 15, label, BLUE)
    finish(fig, "figure2_workflow")



def graphical_abstract():
    fig, ax = canvas(84/25.4, 36/25.4)
    for x, label, fill in (
        (16.5, "6 首方剂\n46 种药材\n及组分", BLUE),
        (50, "36 种匹配药材\n34 种兼具\nPSH 与 BIR", GREEN),
        (83.5, "分层置换\n精确检验\nP＝0.800", GOLD),
    ):
        box(ax,x,61,30,66,"",fill)
        ax.text(x,61,label,ha="center",va="center",fontsize=7.2,color=INK,linespacing=1.4)
    arrow(ax,(31.7,61),(34.6,61))
    arrow(ax,(65.3,61),(68.2,61))
    ax.text(50,11,"标签相似程度处于条件置换参照范围",ha="center",va="center",fontsize=8.1,color=INK)
    finish(fig,"graphical_abstract")

if __name__ == "__main__":
    plt.rcParams.update({"font.family": ["Microsoft YaHei", "SimHei", "DejaVu Sans"], "pdf.fonttype": 42,
                         "svg.fonttype": "none"})
    figure2()
    graphical_abstract()


