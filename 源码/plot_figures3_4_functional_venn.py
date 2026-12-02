"""Draw Figure 3 and Figure 4 functional classification bar charts."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "补充数据"
FORMULA_NAMES = {"LHQW":"连花清瘟","QFPD":"清肺排毒","JHQG":"金花清感","SFJD":"疏风解毒","XFBD":"宣肺败毒","HSBD":"化湿败毒"}
FORMULA_HERB_PATH = ROOT / "data" / "interim" / "formula_herb_master.csv"
MATCHES_PATH = ROOT / "results" / "tables" / "herb_covid_target_matches_evidence_graded.csv"
ANNOTATION_PATH = ROOT / "data" / "processed" / "target_function_annotation_reviewed.csv"
METRICS_PATH = ROOT / "results" / "metrics" / "network_centrality_metrics.csv"
OUT_DIR = PACKAGE / "图件"
TABLE_DIR = PACKAGE / "核对" / "绘图计算表"

FORMULAS = ["LHQW", "QFPD", "JHQG", "SFJD", "XFBD", "HSBD"]
PANEL_LAYOUT = ["LHQW", "QFPD", "JHQG", "SFJD", "XFBD", "HSBD", "Overall"]

COMBO_COLORS = {
    "PSH": "#F2A51A",
    "BIR": "#2FA866",
    "IV": "#2E9DD6",
    "PSH+BIR": "#A46AC3",
    "PSH+IV": "#E6503F",
    "BIR+IV": "#41B6A6",
    "PSH+BIR+IV": "#2F4B63",
    "unresolved": "#BFC5CC",
}

COMBO_ORDER = [
    "PSH",
    "BIR",
    "IV",
    "PSH+BIR",
    "PSH+IV",
    "BIR+IV",
    "PSH+BIR+IV",
    "unresolved",
]

COMBO_LABELS = {
    "PSH": "PSH",
    "BIR": "BIR",
    "IV": "IV",
    "PSH+BIR": "PSH+BIR",
    "PSH+IV": "PSH+IV",
    "BIR+IV": "BIR+IV",
    "PSH+BIR+IV": "PSH+BIR+IV",
    "unresolved": "未判定",
}


def parse_bool(value) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"true", "1", "yes"}


def combo_from_flags(psh: bool, bir: bool, iv: bool) -> str:
    parts = []
    if psh:
        parts.append("PSH")
    if bir:
        parts.append("BIR")
    if iv:
        parts.append("IV")
    return "+".join(parts) if parts else "unresolved"


def build_herb_classification() -> pd.DataFrame:
    matches = pd.read_csv(MATCHES_PATH)
    annotations = pd.read_csv(ANNOTATION_PATH)
    ann = annotations[["target_symbol", "PSH", "BIR", "IV"]].copy()
    for col in ["PSH", "BIR", "IV"]:
        ann[col] = ann[col].map(parse_bool)

    merged = matches.merge(ann, on="target_symbol", how="left")
    grouped = (
        merged.groupby(["formula_id", "herb"], as_index=False)
        .agg(PSH=("PSH", "max"), BIR=("BIR", "max"), IV=("IV", "max"), target_count=("target_symbol", "nunique"))
    )
    grouped[["PSH", "BIR", "IV"]] = grouped[["PSH", "BIR", "IV"]].fillna(False).astype(bool)
    grouped["combo"] = grouped.apply(lambda r: combo_from_flags(r["PSH"], r["BIR"], r["IV"]), axis=1)

    overall = (
        grouped.groupby("herb", as_index=False)
        .agg(PSH=("PSH", "max"), BIR=("BIR", "max"), IV=("IV", "max"), target_count=("target_count", "sum"))
    )
    overall["formula_id"] = "Overall"
    overall["combo"] = overall.apply(lambda r: combo_from_flags(r["PSH"], r["BIR"], r["IV"]), axis=1)

    result = pd.concat([grouped, overall], ignore_index=True)

    herb_order = (
        grouped.groupby("herb", as_index=False)
        .agg(formula_count=("formula_id", "nunique"), total_targets=("target_count", "sum"))
        .sort_values(["formula_count", "total_targets", "herb"], ascending=[False, False, True])
        .reset_index(drop=True)
    )
    herb_order["herb_id"] = range(1, len(herb_order) + 1)
    result = result.merge(herb_order[["herb", "herb_id", "formula_count", "total_targets"]], on="herb", how="left")

    table = herb_order.merge(
        overall[["herb", "PSH", "BIR", "IV", "combo"]],
        on="herb",
        how="left",
    )
    table.to_csv(TABLE_DIR / "figure3_herb_functional_id_mapping.csv", index=False, encoding="utf-8-sig")
    result.to_csv(TABLE_DIR / "figure3_herb_functional_classification_by_formula.csv", index=False, encoding="utf-8-sig")
    return result


def build_target_classification() -> pd.DataFrame:
    matches = pd.read_csv(MATCHES_PATH)
    annotations = pd.read_csv(ANNOTATION_PATH)
    metrics = pd.read_csv(METRICS_PATH)
    ann = annotations[["target_symbol", "target_name", "PSH", "BIR", "IV", "primary_category"]].copy()
    for col in ["PSH", "BIR", "IV"]:
        ann[col] = ann[col].map(parse_bool)
    ann["combo"] = ann.apply(lambda r: combo_from_flags(r["PSH"], r["BIR"], r["IV"]), axis=1)
    ann = ann.merge(metrics[["target", "hub_score"]].rename(columns={"target": "target_symbol"}), on="target_symbol", how="left")

    target_formula = matches[["formula_id", "target_symbol"]].drop_duplicates().merge(ann, on="target_symbol", how="left")
    overall = ann.copy()
    overall["formula_id"] = "Overall"
    result = pd.concat([target_formula, overall], ignore_index=True)

    target_order = (
        target_formula.groupby("target_symbol", as_index=False)
        .agg(
            formula_count=("formula_id", "nunique"),
            combo=("combo", "first"),
            primary_category=("primary_category", "first"),
            target_name=("target_name", "first"),
            hub_score=("hub_score", "max"),
        )
        .sort_values(["formula_count", "hub_score", "target_symbol"], ascending=[False, False, True])
        .reset_index(drop=True)
    )
    target_order["target_id"] = range(1, len(target_order) + 1)
    target_order.to_csv(TABLE_DIR / "figure4_target_functional_id_mapping.csv", index=False, encoding="utf-8-sig")
    result = result.merge(target_order[["target_symbol", "target_id", "formula_count"]], on="target_symbol", how="left")

    summary = (
        result.groupby(["formula_id", "combo"], as_index=False)
        .agg(target_count=("target_symbol", "nunique"))
        .sort_values(["formula_id", "combo"])
    )
    summary.to_csv(TABLE_DIR / "figure4_target_functional_region_counts.csv", index=False, encoding="utf-8-sig")
    return result


def count_by_formula_combo(data: pd.DataFrame, id_col: str) -> pd.DataFrame:
    counts = (
        data.dropna(subset=[id_col])
        .groupby(["formula_id", "combo"], as_index=False)
        .agg(count=(id_col, "nunique"))
    )
    complete_index = pd.MultiIndex.from_product([PANEL_LAYOUT, COMBO_ORDER], names=["formula_id", "combo"])
    return (
        counts.set_index(["formula_id", "combo"])
        .reindex(complete_index, fill_value=0)
        .reset_index()
        .pivot(index="formula_id", columns="combo", values="count")
        .loc[PANEL_LAYOUT, COMBO_ORDER]
    )


def draw_panel_bar_figure(counts: pd.DataFrame, y_label: str, svg_name: str, png_name: str) -> None:
    # Vertical 4x2 layout (taller portrait arrangement)
    fig, axes = plt.subplots(4, 2, figsize=(12, 13), facecolor="white")
    axes = axes.flatten()
    y_max = counts.to_numpy().max()
    y_limit = y_max * 1.28 + 1
    x = list(range(len(COMBO_ORDER)))
    colors = [COMBO_COLORS[combo] for combo in COMBO_ORDER]
    x_labels = [COMBO_LABELS[combo].replace("+", "+\n", 1) for combo in COMBO_ORDER]


    for ax, panel in zip(axes[:7], PANEL_LAYOUT):
        values = counts.loc[panel, COMBO_ORDER]
        ax.bar(x, values, color=colors, edgecolor="white", linewidth=0.8, width=0.72)
        for i, value in enumerate(values):
            if value <= 0:
                continue
            ax.text(i, value + y_limit * 0.018, str(int(value)), ha="center", va="bottom", fontsize=14.5, color="#263746")

        ax.set_title(FORMULA_NAMES.get(panel, "合计（去重）"), fontsize=22, fontweight="bold", color="#25405C", pad=8)
        ax.set_ylim(0, y_limit)
        ax.set_xticks(x)
        ax.set_xticklabels(x_labels, rotation=0, ha="center", fontsize=11.5)
        ax.tick_params(axis="y", labelsize=14.0, colors="#263746")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#8B96A3")
        ax.spines["bottom"].set_color("#8B96A3")

    for idx in (0, 2, 4, 6):
        axes[idx].set_ylabel(y_label, fontsize=17.0, color="#263746")
    axes[7].set_axis_off()
    fig.tight_layout(rect=(0, 0, 1, 1), pad=1.2, w_pad=1.4, h_pad=1.6)

    svg_path = OUT_DIR / svg_name
    png_path = OUT_DIR / png_name
    fig.savefig(svg_path, bbox_inches="tight")
    fig.savefig(png_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(png_path, dpi=360, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")


def draw_herb_figure(data: pd.DataFrame) -> None:
    counts = count_by_formula_combo(data, "herb")
    counts.to_csv(TABLE_DIR / "figure3_herb_functional_region_counts.csv", encoding="utf-8-sig")
    draw_panel_bar_figure(
        counts,
        "药材数",
        "figure3_herb_functional_classification.svg",
        "figure3_herb_functional_classification.png",
    )


def draw_target_figure(data: pd.DataFrame) -> None:
    counts = count_by_formula_combo(data, "target_symbol")
    counts.to_csv(TABLE_DIR / "figure4_target_functional_region_counts_wide.csv", encoding="utf-8-sig")
    draw_panel_bar_figure(
        counts,
        "靶点数",
        "figure4_target_functional_classification.svg",
        "figure4_target_functional_classification.png",
    )


def draw() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    herb_data = build_herb_classification()
    target_data = build_target_classification()
    draw_herb_figure(herb_data)
    draw_target_figure(target_data)


if __name__ == "__main__":
    draw()
