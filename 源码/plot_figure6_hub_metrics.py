"""Draw Figure 6 hub metric summary."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd


PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "补充数据"
METRICS_PATH = ROOT / "results" / "metrics" / "network_centrality_metrics.csv"
HUBS_PATH = ROOT / "results" / "metrics" / "figure5_candidate_hub_targets.csv"
OUT_DIR = PACKAGE / "图件"

TOP_N = 15

CATEGORY_COLORS = {
    "PSH": "#2FA866",
    "BIR": "#2E77BB",
    "IV": "#D95F02",
    "unresolved": "#9CA3AF",
}

HEATMAP_COLUMNS = [
    ("degree_percentile", "度"),
    ("weighted_degree_percentile", "加权\n度"),
    ("betweenness_centrality_percentile", "介数"),
    ("closeness_centrality_percentile", "接近度"),
    ("eigenvector_centrality_percentile", "特征向量"),
    ("hub_score", "综合\n得分"),
]


def draw_heatmap(ax, hubs: pd.DataFrame) -> None:
    values = hubs[[col for col, _ in HEATMAP_COLUMNS]].to_numpy()
    cmap = LinearSegmentedColormap.from_list(
        "hub_heat",
        ["#F7FBF9", "#EAF7EF", "#CBEBD7", "#88D4A8"],
    )
    im = ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=1)

    ax.set_xticks(range(len(HEATMAP_COLUMNS)))
    ax.set_xticklabels([label for _, label in HEATMAP_COLUMNS], fontsize=10)
    ax.set_yticks(range(len(hubs)))
    ax.set_yticklabels(hubs["target"], fontsize=10, fontweight="bold")
    ax.tick_params(length=0)
    ax.set_title("A  候选靶点的中心性百分位", loc="left", fontsize=14, fontweight="bold")

    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            val = values[i, j]
            text_color = "#0F3D2E" if val >= 0.86 else "#102A2A"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=9.5, fontweight="bold", color=text_color)

    for spine in ax.spines.values():
        spine.set_visible(False)

    cbar = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.012)
    cbar.set_label("百分位或综合得分", fontsize=9)
    cbar.ax.tick_params(labelsize=8.5, length=0)


def draw_scatter(ax, metrics: pd.DataFrame, hubs: pd.DataFrame) -> None:
    hub_set = set(hubs["target"])
    metrics = metrics.copy()
    metrics["is_hub"] = metrics["target"].isin(hub_set)

    for category, group in metrics.groupby("primary_category"):
        color = CATEGORY_COLORS.get(str(category), CATEGORY_COLORS["unresolved"])
        ax.scatter(
            group["degree_centrality"],
            group["betweenness_centrality"],
            s=36,
            color=color,
            alpha=0.34,
            edgecolor="white",
            linewidth=0.4,
            label="未判定" if category == "unresolved" else str(category),
            zorder=2,
        )

    hub_points = metrics[metrics["is_hub"]].sort_values("hub_score", ascending=False)
    ax.scatter(
        hub_points["degree_centrality"],
        hub_points["betweenness_centrality"],
        s=105,
        facecolor="none",
        edgecolor="#111827",
        linewidth=1.2,
        zorder=4,
    )

    ax.set_xlabel("度中心性", fontsize=11)
    ax.set_ylabel("介数中心性", fontsize=11)
    ax.set_title("B  匹配靶点的网络位置", loc="left", fontsize=14, fontweight="bold")
    ax.tick_params(labelsize=10)
    ax.legend(title="主标签", fontsize=9, title_fontsize=9, frameon=False, loc="upper left")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def draw_bar(ax, hubs: pd.DataFrame) -> None:
    ordered = hubs.sort_values("hub_score", ascending=True)
    colors = [CATEGORY_COLORS.get(str(cat), CATEGORY_COLORS["unresolved"]) for cat in ordered["primary_category"]]
    bars = ax.barh(ordered["target"], ordered["hub_score"], color=colors, alpha=0.88, edgecolor="white", linewidth=0.7)

    for bar, (_, row) in zip(bars, ordered.iterrows()):
        ax.text(
            bar.get_width() + 0.017,
            bar.get_y() + bar.get_height() / 2,
            f"{row['hub_score']:.3f}",
            va="center",
            fontsize=8,
            color="#111827",
        )

    ax.set_xlim(0, max(1.02, ordered["hub_score"].max() + 0.08))
    ax.set_xlabel("综合中心性得分", fontsize=11)
    ax.set_title("C  候选靶点排序", loc="left", fontsize=14, fontweight="bold")
    ax.tick_params(axis="y", labelsize=10)
    ax.tick_params(axis="x", labelsize=10)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)


def draw() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 150
    plt.rcParams["savefig.dpi"] = 600
    plt.rcParams["text.antialiased"] = True

    metrics = pd.read_csv(METRICS_PATH)
    hubs = pd.read_csv(HUBS_PATH).sort_values("hub_score", ascending=False).head(TOP_N).reset_index(drop=True)

    fig = plt.figure(figsize=(15.5, 9.2), facecolor="white")
    gs = gridspec.GridSpec(
        2,
        2,
        width_ratios=[1.28, 1.0],
        height_ratios=[1.0, 0.95],
        wspace=0.14,
        hspace=0.18,
        left=0.06,
        right=0.97,
        top=0.94,
        bottom=0.08,
    )

    ax_heat = fig.add_subplot(gs[:, 0])
    ax_scatter = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[1, 1])

    draw_heatmap(ax_heat, hubs)
    draw_scatter(ax_scatter, metrics, hubs)
    draw_bar(ax_bar, hubs)

    fig.text(
        0.06,
        0.015,
        "综合得分为五项中心性百分位的均值。",
        fontsize=9.5,
        color="#374151",
    )

    svg_path = OUT_DIR / "figure6_hub_metrics.svg"
    png_path = OUT_DIR / "figure6_hub_metrics.png"
    pdf_path = OUT_DIR / "figure6_hub_metrics.pdf"
    save_kwargs = {"facecolor": "white", "bbox_inches": "tight", "pad_inches": 0.15}
    fig.savefig(svg_path, **save_kwargs)
    fig.savefig(png_path, dpi=360, **save_kwargs)
    fig.savefig(pdf_path, **save_kwargs)
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")


if __name__ == "__main__":
    draw()
