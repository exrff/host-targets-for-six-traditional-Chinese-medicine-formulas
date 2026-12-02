#!/usr/bin/env python3
"""Build explicit node and edge tables for the HERB-COVID multilayer network."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1] / "补充数据"
DEFAULT_FORMULA_HERB = REPO_ROOT / "data/interim/formula_herb_master.csv"
DEFAULT_MATCHES = REPO_ROOT / "results/tables/herb_covid_target_matches_evidence_graded.csv"
DEFAULT_FUNCTION = REPO_ROOT / "data/processed/target_function_annotation_reviewed.csv"
DEFAULT_NODES = REPO_ROOT / "data/processed/network_nodes.csv"
DEFAULT_EDGES = REPO_ROOT / "data/processed/network_edges.csv"
DEFAULT_FIGURE5_NODES = REPO_ROOT / "data/processed/figure5_multilayer_network_nodes.csv"
DEFAULT_FIGURE5_EDGES = REPO_ROOT / "data/processed/figure5_multilayer_network_edges.csv"

FUNCTION_LABELS = ["PSH", "BIR", "IV"]


def node_id(node_type: str, value: str) -> str:
    return f"{node_type}:{value}"


def truthy(value: object) -> bool:
    return str(value).upper() == "TRUE"


def join_unique(values: pd.Series) -> str:
    return ";".join(sorted({str(value) for value in values if str(value) and str(value) != "nan"}))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--formula-herb", type=Path, default=DEFAULT_FORMULA_HERB)
    parser.add_argument("--matches", type=Path, default=DEFAULT_MATCHES)
    parser.add_argument("--function", type=Path, default=DEFAULT_FUNCTION)
    parser.add_argument("--nodes", type=Path, default=DEFAULT_NODES)
    parser.add_argument("--edges", type=Path, default=DEFAULT_EDGES)
    parser.add_argument("--figure5-nodes", type=Path, default=DEFAULT_FIGURE5_NODES)
    parser.add_argument("--figure5-edges", type=Path, default=DEFAULT_FIGURE5_EDGES)
    args = parser.parse_args()

    formula_herb = pd.read_csv(args.formula_herb, dtype=str).fillna("")
    matches = pd.read_csv(args.matches, dtype=str).fillna("")
    function = pd.read_csv(args.function, dtype=str).fillna("")

    nodes: list[dict[str, object]] = []
    edges: list[dict[str, object]] = []

    for _, row in formula_herb.drop_duplicates(["formula_id"]).iterrows():
        nodes.append(
            {
                "id": node_id("formula", row["formula_id"]),
                "label": row["formula_id"],
                "name": row["formula_name_en"],
                "name_cn": row["formula_name_cn"],
                "node_type": "formula",
                "primary_category": "",
                "formula_count": "",
                "herb_count": "",
                "target_count": "",
                "evidence_grade": "",
                "source": "formula list",
            }
        )

    herb_summary = (
        matches.groupby("herb", as_index=False)
        .agg(
            formula_count=("formula_id", "nunique"),
            target_count=("target_symbol", "nunique"),
            evidence_grade=("evidence_grade", join_unique),
        )
    )
    for _, row in herb_summary.iterrows():
        nodes.append(
            {
                "id": node_id("herb", row["herb"]),
                "label": row["herb"],
                "name": row["herb"],
                "name_cn": row["herb"],
                "node_type": "herb",
                "primary_category": "",
                "formula_count": row["formula_count"],
                "herb_count": "",
                "target_count": row["target_count"],
                "evidence_grade": row["evidence_grade"],
                "source": "HERB",
            }
        )

    target_summary = (
        matches.groupby("target_symbol", as_index=False)
        .agg(
            target_name=("target_name", join_unique),
            formula_count=("formula_id", "nunique"),
            herb_count=("herb", "nunique"),
            evidence_grade=("evidence_grade", join_unique),
            source=("herb_target_source", join_unique),
        )
    ).merge(
        function[["target_symbol", "primary_category", "PSH", "BIR", "IV", "ambiguity_level"]],
        on="target_symbol",
        how="left",
    )
    for _, row in target_summary.iterrows():
        nodes.append(
            {
                "id": node_id("target", row["target_symbol"]),
                "label": row["target_symbol"],
                "name": row["target_name"],
                "name_cn": "",
                "node_type": "target",
                "primary_category": row.get("primary_category", ""),
                "formula_count": row["formula_count"],
                "herb_count": row["herb_count"],
                "target_count": "",
                "evidence_grade": row["evidence_grade"],
                "source": row["source"],
            }
        )

    for label in FUNCTION_LABELS:
        nodes.append(
            {
                "id": node_id("function", label),
                "label": label,
                "name": label,
                "name_cn": "",
                "node_type": "function",
                "primary_category": label,
                "formula_count": "",
                "herb_count": "",
                "target_count": "",
                "evidence_grade": "",
                "source": "PSH/BIR/IV rulebook",
            }
        )

    observed_formula_herb = matches[["formula_id", "herb"]].drop_duplicates()
    formula_metadata = formula_herb[["formula_id", "formula_name_en", "formula_name_cn"]].drop_duplicates()
    observed_formula_herb = observed_formula_herb.merge(formula_metadata, on="formula_id", how="left")
    for _, row in observed_formula_herb.iterrows():
        edges.append(
            {
                "source": node_id("formula", row["formula_id"]),
                "target": node_id("herb", row["herb"]),
                "source_label": row["formula_id"],
                "target_label": row["herb"],
                "edge_type": "formula_contains_herb",
                "weight": 1,
                "source_database": "formula list",
                "evidence_grade": "",
                "confidence_score": "",
                "reference": "",
            }
        )

    herb_target = (
        matches.groupby(["herb", "target_symbol"], as_index=False)
        .agg(
            weight=("target_symbol", "size"),
            source_database=("herb_target_source", join_unique),
            evidence_grade=("evidence_grade", join_unique),
            confidence_score=("confidence_score", join_unique),
            reference=("reference", join_unique),
        )
    )
    for _, row in herb_target.iterrows():
        edges.append(
            {
                "source": node_id("herb", row["herb"]),
                "target": node_id("target", row["target_symbol"]),
                "source_label": row["herb"],
                "target_label": row["target_symbol"],
                "edge_type": "herb_targets_covid_host_target",
                "weight": row["weight"],
                "source_database": row["source_database"],
                "evidence_grade": row["evidence_grade"],
                "confidence_score": row["confidence_score"],
                "reference": row["reference"],
            }
        )

    for _, row in function.iterrows():
        for label in FUNCTION_LABELS:
            if truthy(row.get(label, "")):
                edges.append(
                    {
                        "source": node_id("target", row["target_symbol"]),
                        "target": node_id("function", label),
                        "source_label": row["target_symbol"],
                        "target_label": label,
                        "edge_type": "target_classified_as_function",
                        "weight": 1,
                        "source_database": "Reactome;rulebook",
                        "evidence_grade": "",
                        "confidence_score": "",
                        "reference": row.get("source_reference", ""),
                    }
                )

    nodes_df = pd.DataFrame(nodes).drop_duplicates("id").sort_values(["node_type", "label"])
    edges_df = pd.DataFrame(edges).drop_duplicates().sort_values(["edge_type", "source_label", "target_label"])

    for output in [args.nodes, args.figure5_nodes]:
        output.parent.mkdir(parents=True, exist_ok=True)
        nodes_df.to_csv(output, index=False, encoding="utf-8-sig")
    for output in [args.edges, args.figure5_edges]:
        output.parent.mkdir(parents=True, exist_ok=True)
        edges_df.to_csv(output, index=False, encoding="utf-8-sig")

    print(f"Wrote {args.nodes} and {args.edges}")
    print(f"Nodes: {len(nodes_df)}")
    print(nodes_df["node_type"].value_counts().to_string())
    print(f"Edges: {len(edges_df)}")
    print(edges_df["edge_type"].value_counts().to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
