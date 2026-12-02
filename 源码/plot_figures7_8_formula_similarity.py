"""Draw Figure 7 and Figure 8 for formula overlap and similarity."""

from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd


PACKAGE = Path(__file__).resolve().parents[1]
ROOT = PACKAGE / "补充数据"
FORMULA_NAMES = {"LHQW":"连花清瘟","QFPD":"清肺排毒","JHQG":"金花清感","SFJD":"疏风解毒","XFBD":"宣肺败毒","HSBD":"化湿败毒"}
FORMULA_HERB_PATH = ROOT / "data" / "interim" / "formula_herb_master.csv"
HERB_ID_MAP_PATH = ROOT / "data" / "interim" / "herb_external_id_map.csv"
MATCHES_PATH = ROOT / "results" / "tables" / "herb_covid_target_matches_evidence_graded.csv"
ANNOTATION_PATH = ROOT / "data" / "processed" / "target_function_annotation_reviewed.csv"
OUT_DIR = PACKAGE / "图件"
TABLE_DIR = PACKAGE / "核对" / "绘图计算表"

FORMULAS = ["LHQW", "QFPD", "JHQG", "SFJD", "XFBD", "HSBD"]
FORMULA_COLORS = {
    "LHQW": "#B55248",
    "QFPD": "#D1853A",
    "JHQG": "#D7B447",
    "SFJD": "#4B9B6B",
    "XFBD": "#4F8FC7",
    "HSBD": "#7C67B8",
}


def parse_bool(value) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"true", "1", "yes"}


def load_formula_sets() -> dict[str, set[str]]:
    formula_herb = pd.read_csv(FORMULA_HERB_PATH)
    formula_herb = formula_herb[~formula_herb["is_duplicate_within_formula"].fillna(False).astype(bool)].copy()
    return {
        formula: set(group["standardized_herb_id"].dropna().astype(str))
        for formula, group in formula_herb.groupby("formula_id")
    }


def load_herb_display_names() -> dict[str, str]:
    id_map = pd.read_csv(HERB_ID_MAP_PATH)
    display = {}
    for row in id_map.itertuples():
        herb_id = str(row.standardized_herb_id)
        pinyin = str(row.herb_cn).strip()
        display[herb_id] = pinyin if pinyin and pinyin.lower() != "nan" else herb_id
    return display


def build_overlap_tables(formula_sets: dict[str, set[str]]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    herb_display_names = load_herb_display_names()
    all_herbs = sorted(set().union(*formula_sets.values()))
    membership_rows = []
    for herb in all_herbs:
        row = {"herb": herb, "herb_pinyin": herb_display_names.get(herb, herb)}
        present = []
        for formula in FORMULAS:
            is_present = herb in formula_sets.get(formula, set())
            row[formula] = is_present
            if is_present:
                present.append(formula)
        row["formula_count"] = len(present)
        row["formula_combination"] = ";".join(present)
        membership_rows.append(row)
    membership = pd.DataFrame(membership_rows)
    membership = membership.sort_values(["formula_count", "herb_pinyin", "herb"], ascending=[False, True, True]).reset_index(drop=True)
    membership["herb_id"] = range(1, len(membership) + 1)

    upset = (
        membership.groupby(["formula_combination", "formula_count"], as_index=False)
        .agg(herb_count=("herb", "nunique"), herbs=("herb", lambda s: ";".join(sorted(s))))
        .sort_values(["herb_count", "formula_count", "formula_combination"], ascending=[False, False, True])
        .reset_index(drop=True)
    )

    shared = pd.DataFrame(index=FORMULAS, columns=FORMULAS, dtype=float)
    jaccard = pd.DataFrame(index=FORMULAS, columns=FORMULAS, dtype=float)
    for f1 in FORMULAS:
        for f2 in FORMULAS:
            inter = formula_sets[f1] & formula_sets[f2]
            union = formula_sets[f1] | formula_sets[f2]
            shared.loc[f1, f2] = len(inter)
            jaccard.loc[f1, f2] = len(inter) / len(union) if union else 0.0

    membership.to_csv(TABLE_DIR / "figure7_formula_herb_membership.csv", index=False, encoding="utf-8-sig")
    membership[["herb_id", "herb", "herb_pinyin", "formula_count", "formula_combination"] + FORMULAS].to_csv(
        TABLE_DIR / "figure7_herb_id_mapping.csv", index=False, encoding="utf-8-sig"
    )
    upset.to_csv(TABLE_DIR / "figure7_herb_overlap_combinations.csv", index=False, encoding="utf-8-sig")
    shared.to_csv(TABLE_DIR / "figure7_pairwise_shared_herbs.csv", encoding="utf-8-sig")
    jaccard.to_csv(TABLE_DIR / "figure8_formula_jaccard_similarity.csv", encoding="utf-8-sig")
    return membership, upset, shared, jaccard


def draw_presence_absence_heatmap(ax, membership: pd.DataFrame) -> None:
    ordered = membership.sort_values(["formula_count", "herb_pinyin", "herb"], ascending=[False, True, True]).reset_index(drop=True)
    matrix = ordered[FORMULAS].astype(int).to_numpy()
    cmap = LinearSegmentedColormap.from_list("presence", ["#F8FAFC", "#3B8C6E"])
    ax.imshow(matrix, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(FORMULAS)))
    ax.set_xticklabels([FORMULA_NAMES[key] for key in FORMULAS], fontsize=10.5, fontweight="bold")
    ax.set_yticks(range(len(ordered)))
    ax.set_yticklabels(
        [row.herb_pinyin for row in ordered.itertuples()],
        fontsize=7.4,
    )
    ax.set_title("A  方剂中的药材分布", loc="left", fontsize=14, fontweight="bold")
    ax.set_xticks([x - 0.5 for x in range(1, len(FORMULAS))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(ordered))], minor=True)
    ax.grid(which="minor", color="white", linewidth=0.9)
    ax.tick_params(axis="both", which="both", length=0)
    ax.tick_params(axis="x", bottom=True, top=False, labelbottom=True, labeltop=False, pad=3, labelrotation=35)
    for i, row in ordered.iterrows():
        ax.text(len(FORMULAS) + 0.16, i, str(int(row["formula_count"])), ha="center", va="center",
                fontsize=7.4, color="#0F172A")
    ax.text(len(FORMULAS) + 0.16, -0.78, "方剂数", ha="center", va="bottom", fontsize=9,
            fontweight="bold", color="#0F172A")
    ax.set_xlim(-0.5, len(FORMULAS) + 0.78)
    for spine in ax.spines.values():
        spine.set_visible(False)



def draw_shared_heatmap(ax, shared: pd.DataFrame) -> None:
    cmap = LinearSegmentedColormap.from_list("shared", ["#F8FAFC", "#C8E6D3", "#2F8F5B"])
    values = shared.loc[FORMULAS, FORMULAS].astype(float).to_numpy()
    im = ax.imshow(values, cmap=cmap)
    ax.set_xticks(range(len(FORMULAS)))
    ax.set_yticks(range(len(FORMULAS)))
    ax.set_xticklabels([FORMULA_NAMES[key] for key in FORMULAS], rotation=45, ha="right", fontsize=10.5)
    ax.set_yticklabels([FORMULA_NAMES[key] for key in FORMULAS], fontsize=10.5)
    ax.set_title("B  两两共有药材数", loc="left", fontsize=14, fontweight="bold")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            val = int(values[i, j])
            ax.text(j, i, str(val), ha="center", va="center", fontsize=10.5, fontweight="bold",
                    color="white" if val >= values.max() * 0.65 else "#0F172A")
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.025)
    cbar.set_label("共有药材数", fontsize=9.5)
    cbar.ax.tick_params(labelsize=9, length=0)


def draw_figure7(membership: pd.DataFrame, shared: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(12.2, 9.0), facecolor="white")
    gs = gridspec.GridSpec(
        1,
        2,
        width_ratios=[1.15, 1.0],
        wspace=0.34,
        left=0.14,
        right=0.96,
        top=0.93,
        bottom=0.10,
    )
    ax_membership = fig.add_subplot(gs[0, 0])
    ax_heat = fig.add_subplot(gs[0, 1])
    draw_presence_absence_heatmap(ax_membership, membership)
    draw_shared_heatmap(ax_heat, shared)
    svg_path = OUT_DIR / "figure7_formula_herb_overlap.svg"
    png_path = OUT_DIR / "figure7_formula_herb_overlap.png"
    pdf_path = OUT_DIR / "figure7_formula_herb_overlap.pdf"
    save_kwargs = {"facecolor": "white", "bbox_inches": "tight", "pad_inches": 0.12}
    fig.savefig(svg_path, **save_kwargs)
    fig.savefig(png_path, dpi=360, **save_kwargs)
    fig.savefig(pdf_path, **save_kwargs)
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")


def build_formula_functional_profile() -> pd.DataFrame:
    matches = pd.read_csv(MATCHES_PATH)
    ann = pd.read_csv(ANNOTATION_PATH)[["target_symbol", "PSH", "BIR", "IV"]].copy()
    for col in ["PSH", "BIR", "IV"]:
        ann[col] = ann[col].map(parse_bool)
    merged = matches.merge(ann, on="target_symbol", how="left")
    herb_func = (
        merged.groupby(["formula_id", "herb"], as_index=False)
        .agg(PSH=("PSH", "max"), BIR=("BIR", "max"), IV=("IV", "max"), matched_targets=("target_symbol", "nunique"))
    )
    herb_func[["PSH", "BIR", "IV"]] = herb_func[["PSH", "BIR", "IV"]].fillna(False).astype(bool)
    profile = (
        herb_func.groupby("formula_id", as_index=False)
        .agg(
            overlap_positive_herbs=("herb", "nunique"),
            PSH_count=("PSH", "sum"),
            BIR_count=("BIR", "sum"),
            IV_count=("IV", "sum"),
            matched_targets=("matched_targets", "sum"),
        )
    )
    formula_totals = pd.read_csv(FORMULA_HERB_PATH).groupby("formula_id")["standardized_herb_id"].nunique().rename("total_standardized_herbs")
    profile = profile.merge(formula_totals, on="formula_id", how="left")
    profile["PSH_BIR_ratio"] = profile["PSH_count"] / profile["BIR_count"].replace(0, pd.NA)
    profile["PSH_fraction"] = profile["PSH_count"] / profile["overlap_positive_herbs"]
    profile["BIR_fraction"] = profile["BIR_count"] / profile["overlap_positive_herbs"]
    profile["IV_fraction"] = profile["IV_count"] / profile["overlap_positive_herbs"]
    profile = profile.set_index("formula_id").loc[FORMULAS].reset_index()
    profile.to_csv(TABLE_DIR / "figure8_formula_functional_profile.csv", index=False, encoding="utf-8-sig")
    return profile


def draw_functional_heatmap(ax, profile: pd.DataFrame) -> None:
    cols = ["PSH_fraction", "BIR_fraction", "IV_fraction", "PSH_BIR_ratio"]
    labels = ["PSH\n比例", "BIR\n比例", "IV\n比例", "PSH/BIR\n比值"]
    values = profile.set_index("formula_id").loc[FORMULAS, cols].to_numpy(dtype=float)
    cmap = LinearSegmentedColormap.from_list("func", ["#F8FAFC", "#D8EADF", "#4CA780"])
    im = ax.imshow(values, cmap=cmap, aspect="auto", vmin=0, vmax=max(1.2, values.max()))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_yticks(range(len(FORMULAS)))
    ax.set_yticklabels([FORMULA_NAMES[key] for key in FORMULAS], fontsize=9, fontweight="bold")
    ax.set_title("A  匹配药材的功能标签比例", loc="left", fontsize=13, fontweight="bold")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            ax.text(j, i, f"{values[i, j]:.2f}", ha="center", va="center", fontsize=8, color="#0F172A")
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.045, pad=0.04)
    cbar.set_label("数值", fontsize=8)
    cbar.ax.tick_params(labelsize=8, length=0)


def draw_jaccard_heatmap(ax, jaccard: pd.DataFrame) -> None:
    values = jaccard.loc[FORMULAS, FORMULAS].astype(float).to_numpy()
    cmap = LinearSegmentedColormap.from_list("jac", ["#F8FAFC", "#D5E5F4", "#477FB8"])
    im = ax.imshow(values, cmap=cmap, aspect="auto", vmin=0, vmax=1)
    ax.set_xticks(range(len(FORMULAS)))
    ax.set_yticks(range(len(FORMULAS)))
    ax.set_xticklabels([FORMULA_NAMES[key] for key in FORMULAS], rotation=45, ha="right", fontsize=9)
    ax.set_yticklabels([FORMULA_NAMES[key] for key in FORMULAS], fontsize=9, fontweight="bold")
    ax.set_title("B  药材组成相似度", loc="left", fontsize=13, fontweight="bold")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            val = values[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8,
                    color="white" if val >= 0.65 else "#0F172A")
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.045, pad=0.04)
    cbar.set_label("Jaccard 指数", fontsize=8)
    cbar.ax.tick_params(labelsize=8, length=0)


def draw_figure8(profile: pd.DataFrame, jaccard: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), facecolor="white")
    draw_functional_heatmap(axes[0], profile)
    draw_jaccard_heatmap(axes[1], jaccard)
    fig.tight_layout(w_pad=1.2)
    svg_path = OUT_DIR / "figure8_formula_functional_compositional_similarity.svg"
    png_path = OUT_DIR / "figure8_formula_functional_compositional_similarity.png"
    pdf_path = OUT_DIR / "figure8_formula_functional_compositional_similarity.pdf"
    save_kwargs = {"facecolor": "white", "bbox_inches": "tight", "pad_inches": 0.12}
    fig.savefig(svg_path, **save_kwargs)
    fig.savefig(png_path, dpi=360, **save_kwargs)
    fig.savefig(pdf_path, **save_kwargs)
    plt.close(fig)
    print(f"Wrote {svg_path}")
    print(f"Wrote {png_path}")
    print(f"Wrote {pdf_path}")


def draw() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.family"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 150
    plt.rcParams["savefig.dpi"] = 600
    plt.rcParams["text.antialiased"] = True
    formula_sets = load_formula_sets()
    membership, upset, shared, jaccard = build_overlap_tables(formula_sets)
    profile = build_formula_functional_profile()
    draw_figure7(membership, shared)
    draw_figure8(profile, jaccard)


if __name__ == "__main__":
    draw()
