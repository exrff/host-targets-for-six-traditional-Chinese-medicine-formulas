"""Draw Figure 5 as a labeled multi-layer network.

The main-text figure is a readable core network:
all formulas, all standardized herbs, top hub targets, top Reactome pathways,
and PSH/BIR/IV functional categories. Full node/edge tables remain available
as source data for reproducibility.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import textwrap

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
import pandas as pd


PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "补充数据"
FORMULA_NAMES = {"LHQW":"连花清瘟","QFPD":"清肺排毒","JHQG":"金花清感","SFJD":"疏风解毒","XFBD":"宣肺败毒","HSBD":"化湿败毒"}
NODES_PATH = ROOT / "data" / "processed" / "network_nodes.csv"
EDGES_PATH = ROOT / "data" / "processed" / "network_edges.csv"
METRICS_PATH = ROOT / "results" / "metrics" / "network_centrality_metrics.csv"
PATHWAY_PATH = ROOT / "data" / "processed" / "target_pathway_annotation_full.csv"
HERB_ID_MAP_PATH = ROOT / "data" / "interim" / "herb_external_id_map.csv"
OUT_DIR = PACKAGE / "图件"

TOP_TARGETS = 36
TOP_PATHWAYS = 24

TYPE_BASE_COLORS = {
    "formula": "#C83F32",
    "herb": "#E89A19",
    "target": "#2F8BC8",
    "pathway": "#2CA25F",
    "function": "#9B61C8",
}

TYPE_LABELS = {
    "formula": "方剂",
    "herb": "药材",
    "target": "宿主靶点",
    "pathway": "Reactome 通路",
    "function": "功能标签",
}


def blend_with_white(hex_color: str, intensity: float) -> tuple[float, float, float]:
    """Return lighter-to-darker color; higher intensity means darker."""
    base = to_rgb(hex_color)
    white = (1.0, 1.0, 1.0)
    # Keep low-degree nodes visibly colored while preserving a clear gradient.
    t = 0.35 + 0.65 * max(0.0, min(1.0, intensity))
    return tuple(white[i] * (1 - t) + base[i] * t for i in range(3))


def short_label(label: str, max_chars: int = 16) -> str:
    label = str(label).replace("Signaling", "signal.").replace("signaling", "signal.")
    label = label.replace("Interleukin", "IL").replace("interleukin", "IL")
    label = label.replace("Immune System", "Immune")
    label = label.replace("Cellular responses", "Cell resp.")
    label = label.replace("response", "resp.")
    if len(label) <= max_chars:
        return label
    return label[: max_chars - 1].rstrip() + "…"


def wrap_inside(label: str, max_chars: int = 12) -> str:
    if len(label) <= max_chars:
        return label
    return "\n".join(textwrap.wrap(short_label(label, max_chars * 2), width=max_chars, max_lines=2))


def spaced_grid(n: int, x0: float, x_gap: float, y0: float, y_gap: float, rows: int) -> list[tuple[float, float]]:
    points = []
    for i in range(n):
        col = i // rows
        row = i % rows
        points.append((x0 + col * x_gap, y0 + row * y_gap))
    return points


def normalize_by_type(nodes: dict[str, dict]) -> dict[str, float]:
    by_type: dict[str, list[float]] = defaultdict(list)
    for node in nodes.values():
        by_type[node["type"]].append(float(node.get("degree_for_color", 0)))

    minmax = {
        node_type: (min(values), max(values))
        for node_type, values in by_type.items()
        if values
    }

    values = {}
    for node_id, node in nodes.items():
        lo, hi = minmax[node["type"]]
        val = float(node.get("degree_for_color", 0))
        values[node_id] = 0.55 if hi == lo else (val - lo) / (hi - lo)
    return values


def select_nodes_and_edges() -> tuple[dict[str, dict], list[tuple[str, str, str]]]:
    nodes = pd.read_csv(NODES_PATH)
    edges = pd.read_csv(EDGES_PATH)
    metrics = pd.read_csv(METRICS_PATH)
    pathways = pd.read_csv(PATHWAY_PATH)
    herb_id_map = pd.read_csv(HERB_ID_MAP_PATH)
    herb_label_map = {}
    for _, row in herb_id_map.iterrows():
        label = row["herb_cn"]
        herb_label_map[str(row["standardized_herb_id"])] = str(label)

    selected: dict[str, dict] = {}
    selected_edges: list[tuple[str, str, str]] = []

    formula_nodes = nodes[nodes["node_type"].eq("formula")].sort_values("label")
    herb_nodes = nodes[nodes["node_type"].eq("herb")].sort_values(["formula_count", "label"], ascending=[False, True])
    top_targets = metrics.sort_values("hub_score", ascending=False).head(TOP_TARGETS)
    target_labels = set(top_targets["target"])
    function_nodes = nodes[nodes["node_type"].eq("function")].sort_values("label")

    for _, row in formula_nodes.iterrows():
        selected[row["id"]] = {
            "label": FORMULA_NAMES[row["label"]],
            "type": "formula",
            "degree_for_color": 0,
            "size": 1450,
        }

    for _, row in herb_nodes.iterrows():
        herb_cn = str(row["label"])
        selected[row["id"]] = {
            "label": herb_label_map.get(herb_cn, herb_cn),
            "type": "herb",
            "degree_for_color": float(row.get("formula_count", 0) or 0),
            "size": 820,
        }

    for _, row in top_targets.iterrows():
        selected[f"target:{row['target']}"] = {
            "label": row["target"],
            "type": "target",
            "degree_for_color": float(row.get("degree", 0) or 0),
            "size": 820,
        }

    for _, row in function_nodes.iterrows():
        selected[row["id"]] = {
            "label": row["label"],
            "type": "function",
            "degree_for_color": 0,
            "size": 1600,
        }

    # Add formula-herb, herb-target, and target-function edges among selected nodes.
    for _, edge in edges.iterrows():
        src = edge["source"]
        dst = edge["target"]
        edge_type = edge["edge_type"]
        if edge_type == "herb_targets_covid_host_target" and dst not in selected:
            continue
        if src in selected and dst in selected:
            selected_edges.append((src, dst, edge_type))

    # Select pathways by number of top-target hits, then by lower FDR.
    pathway_subset = pathways[pathways["target_symbol"].isin(target_labels)].copy()
    pathway_rank = (
        pathway_subset.groupby(["pathway_id", "pathway_name"], as_index=False)
        .agg(target_hits=("target_symbol", "nunique"), min_fdr=("fdr", "min"))
        .sort_values(["target_hits", "min_fdr", "pathway_name"], ascending=[False, True, True])
        .head(TOP_PATHWAYS)
    )
    selected_pathways = set(pathway_rank["pathway_id"])
    pathway_rank.assign(figure_label=lambda frame: [f"通路 {i}" for i in range(1, len(frame) + 1)]).to_csv(
        PACKAGE / "图件" / "图5通路索引.csv", index=False, encoding="utf-8-sig"
    )
    pathway_labels = {key: f"通路 {i}" for i, key in enumerate(pathway_rank["pathway_id"], start=1)}


    for _, row in pathway_rank.iterrows():
        node_id = f"pathway:{row['pathway_id']}"
        selected[node_id] = {
            "label": pathway_labels[row["pathway_id"]],
            "type": "pathway",
            "degree_for_color": float(row["target_hits"]),
            "size": 820,
        }

    for _, row in pathway_subset[pathway_subset["pathway_id"].isin(selected_pathways)].iterrows():
        src = f"target:{row['target_symbol']}"
        dst = f"pathway:{row['pathway_id']}"
        if src in selected and dst in selected:
            selected_edges.append((src, dst, "target_annotated_to_pathway"))

    # Recompute color degree using visible directed in-degree where available.
    incoming = defaultdict(int)
    outgoing = defaultdict(int)
    for src, dst, _ in selected_edges:
        outgoing[src] += 1
        incoming[dst] += 1
    for node_id, node in selected.items():
        if node["type"] == "formula":
            node["degree_for_color"] = outgoing[node_id]
        elif node["type"] == "target":
            node["degree_for_color"] = incoming[node_id] + outgoing[node_id]
        else:
            node["degree_for_color"] = incoming[node_id]

    return selected, selected_edges


def assign_positions(selected: dict[str, dict]) -> dict[str, tuple[float, float]]:
    positions: dict[str, tuple[float, float]] = {}

    formulas = sorted([n for n, v in selected.items() if v["type"] == "formula"], key=lambda n: selected[n]["label"])
    herbs = sorted([n for n, v in selected.items() if v["type"] == "herb"], key=lambda n: (-selected[n]["degree_for_color"], selected[n]["label"]))
    pathways = sorted([n for n, v in selected.items() if v["type"] == "pathway"], key=lambda n: (-selected[n]["degree_for_color"], selected[n]["label"]))
    targets = sorted([n for n, v in selected.items() if v["type"] == "target"], key=lambda n: (-selected[n]["degree_for_color"], selected[n]["label"]))
    functions = sorted([n for n, v in selected.items() if v["type"] == "function"], key=lambda n: selected[n]["label"])

    # Compact blocks with reduced within-block and between-block gaps.
    for node_id, pos in zip(formulas, spaced_grid(len(formulas), 0.035, 0.068, 0.055, 0.072, rows=3)):
        positions[node_id] = pos

    for node_id, pos in zip(herbs, spaced_grid(len(herbs), 0.19, 0.038, 0.045, 0.038, rows=6)):
        positions[node_id] = pos

    for node_id, pos in zip(pathways, spaced_grid(len(pathways), 0.19, 0.046, 0.34, 0.038, rows=5)):
        positions[node_id] = pos

    for node_id, pos in zip(targets, spaced_grid(len(targets), 0.49, 0.040, 0.050, 0.042, rows=9)):
        positions[node_id] = pos

    # BIR / IV / PSH; leave bottom-right free for the legend.
    for node_id, pos in zip(functions, [(0.035, 0.34), (0.035, 0.40), (0.035, 0.46)]):
        positions[node_id] = pos

    return positions


def draw() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 200
    plt.rcParams["savefig.dpi"] = 600
    plt.rcParams["text.antialiased"] = True
    plt.rcParams["lines.antialiased"] = True
    plt.rcParams["patch.antialiased"] = True

    selected, selected_edges = select_nodes_and_edges()
    positions = assign_positions(selected)
    intensities = normalize_by_type(selected)

    fig, ax = plt.subplots(figsize=(11.0, 7.1), facecolor="white")
    ax.set_xlim(0.00, 0.66)
    ax.set_ylim(0.530, 0.015)
    ax.axis("off")
    fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)

    edge_style = {
        "formula_contains_herb": ("#8E979F", 0.30, 0.70),
        "herb_targets_covid_host_target": ("#8E979F", 0.18, 0.55),
        "target_annotated_to_pathway": ("#8E979F", 0.14, 0.50),
        "target_classified_as_function": ("#8E979F", 0.18, 0.55),
    }

    for src, dst, edge_type in selected_edges:
        if src not in positions or dst not in positions:
            continue
        color, alpha, width = edge_style.get(edge_type, ("#8E979F", 0.15, 0.5))
        x1, y1 = positions[src]
        x2, y2 = positions[dst]
        ax.plot([x1, x2], [y1, y2], color=color, alpha=alpha, linewidth=width, solid_capstyle="round", zorder=1, rasterized=True)

    font_by_type = {
        "formula": 10.0,
        "function": 10.5,
        "target": 8.0,
        "herb": 7.0,
        "pathway": 6.8,
    }
    wrap_by_type = {
        "formula": 10,
        "function": 10,
        "target": 10,
        "herb": 10,
        "pathway": 11,
    }

    for node_type in ["formula", "herb", "pathway", "target", "function"]:
        for node_id, node in selected.items():
            if node["type"] != node_type or node_id not in positions:
                continue
            x, y = positions[node_id]
            color = blend_with_white(TYPE_BASE_COLORS[node_type], intensities[node_id])
            ax.scatter(
                x,
                y,
                s=node["size"],
                color=color,
                edgecolor="white",
                linewidth=1.2,
                zorder=3,
                rasterized=True,
            )
            label = wrap_inside(node["label"], max_chars=wrap_by_type[node_type])
            ax.text(
                x,
                y,
                label,
                ha="center",
                va="center",
                fontsize=font_by_type[node_type],
                fontweight="bold",
                color="#15202B",
                zorder=4,
            )

    from matplotlib.lines import Line2D

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=TYPE_BASE_COLORS[node_type],
            markeredgecolor="white",
            markersize=9.5,
            label=TYPE_LABELS[node_type],
        )
        for node_type in ["formula", "herb", "target", "pathway", "function"]
    ]
    # Tuck legend in the empty pocket just under the targets block.
    leg = ax.legend(
        handles=legend_handles,
        title="节点类型",
        loc="upper left",
        bbox_to_anchor=(0.455, 0.415),
        bbox_transform=ax.transData,
        frameon=True,
        fancybox=False,
        edgecolor="#6E7A86",
        fontsize=9.5,
        title_fontsize=11,
        handletextpad=0.4,
        borderpad=0.35,
        labelspacing=0.25,
        borderaxespad=0.0,
    )
    leg.get_frame().set_linewidth(1.1)
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_alpha(0.97)
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_color("#24364B")
    leg.set_zorder(6)

    svg_path = OUT_DIR / "figure5_multilayer_network.svg"
    png_path = OUT_DIR / "figure5_multilayer_network.png"
    pdf_path = OUT_DIR / "figure5_multilayer_network.pdf"
    save_kwargs = {"facecolor": "white", "bbox_inches": "tight", "pad_inches": 0.015}
    fig.savefig(svg_path, **save_kwargs)
    fig.savefig(png_path, dpi=360, **save_kwargs)
    fig.savefig(pdf_path, **save_kwargs)
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")
    print("PNG 为 360 dpi，PDF 与 SVG 保留可编辑图中文字。")


if __name__ == "__main__":
    draw()
