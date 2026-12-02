#!/usr/bin/env python3
"""Calculate target projection network metrics from HERB-COVID matches."""

from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

import networkx as nx
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1] / "补充数据"
DEFAULT_MATCHES = REPO_ROOT / "results/tables/herb_covid_target_matches_evidence_graded.csv"
DEFAULT_FUNCTION = REPO_ROOT / "data/processed/target_function_annotation_reviewed.csv"
DEFAULT_EDGES = REPO_ROOT / "data/processed/target_projection_edges.csv"
DEFAULT_METRICS = REPO_ROOT / "results/metrics/network_centrality_metrics.csv"
DEFAULT_ALL_NODE_METRICS = REPO_ROOT / "results/metrics/figure5_network_all_node_metrics.csv"
DEFAULT_HUBS = REPO_ROOT / "results/metrics/figure5_candidate_hub_targets.csv"
DEFAULT_COMMUNITY = REPO_ROOT / "results/metrics/network_community_modularity.csv"


def build_projection(matches: pd.DataFrame) -> pd.DataFrame:
    pairs: dict[tuple[str, str], dict[str, object]] = {}
    for herb, group in matches.groupby("herb"):
        targets = sorted(set(group["target_symbol"]))
        for a, b in combinations(targets, 2):
            key = tuple(sorted((a, b)))
            if key not in pairs:
                pairs[key] = {"source": key[0], "target": key[1], "weight": 0, "shared_herbs": set()}
            pairs[key]["weight"] += 1
            pairs[key]["shared_herbs"].add(herb)
    rows = []
    for item in pairs.values():
        rows.append(
            {
                "source": item["source"],
                "target": item["target"],
                "weight": item["weight"],
                "shared_herbs": ";".join(sorted(item["shared_herbs"])),
            }
        )
    return pd.DataFrame(rows)


def percentile_rank(series: pd.Series) -> pd.Series:
    return series.rank(pct=True, method="average")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matches", type=Path, default=DEFAULT_MATCHES)
    parser.add_argument("--function", type=Path, default=DEFAULT_FUNCTION)
    parser.add_argument("--edges", type=Path, default=DEFAULT_EDGES)
    parser.add_argument("--metrics", type=Path, default=DEFAULT_METRICS)
    parser.add_argument("--all-node-metrics", type=Path, default=DEFAULT_ALL_NODE_METRICS)
    parser.add_argument("--hubs", type=Path, default=DEFAULT_HUBS)
    parser.add_argument("--community", type=Path, default=DEFAULT_COMMUNITY)
    args = parser.parse_args()

    matches = pd.read_csv(args.matches, dtype=str).fillna("")
    function = pd.read_csv(args.function, dtype=str).fillna("")
    projection = build_projection(matches)
    args.edges.parent.mkdir(parents=True, exist_ok=True)
    projection.to_csv(args.edges, index=False, encoding="utf-8-sig")

    graph = nx.Graph()
    for target in sorted(set(matches["target_symbol"])):
        graph.add_node(target)
    for _, row in projection.iterrows():
        graph.add_edge(row["source"], row["target"], weight=float(row["weight"]))

    degree = dict(graph.degree())
    weighted_degree = dict(graph.degree(weight="weight"))
    degree_centrality = nx.degree_centrality(graph)
    betweenness = nx.betweenness_centrality(graph, weight="weight", normalized=True)
    closeness = nx.closeness_centrality(graph)
    clustering = nx.clustering(graph, weight="weight")
    try:
        eigenvector = nx.eigenvector_centrality(graph, weight="weight", max_iter=1000)
    except nx.NetworkXException:
        eigenvector = {node: 0 for node in graph.nodes}

    communities = list(nx.algorithms.community.greedy_modularity_communities(graph, weight="weight"))
    community_by_node = {}
    for index, community_nodes in enumerate(communities, start=1):
        for node in community_nodes:
            community_by_node[node] = index
    modularity = nx.algorithms.community.modularity(graph, communities, weight="weight") if communities else 0

    metrics = pd.DataFrame(
        {
            "target": list(graph.nodes),
            "degree": [degree[node] for node in graph.nodes],
            "weighted_degree": [weighted_degree[node] for node in graph.nodes],
            "degree_centrality": [degree_centrality[node] for node in graph.nodes],
            "betweenness_centrality": [betweenness[node] for node in graph.nodes],
            "closeness_centrality": [closeness[node] for node in graph.nodes],
            "eigenvector_centrality": [eigenvector[node] for node in graph.nodes],
            "clustering_coefficient": [clustering[node] for node in graph.nodes],
            "community": [community_by_node.get(node, "") for node in graph.nodes],
        }
    )
    metrics = metrics.merge(
        function[["target_symbol", "target_name", "primary_category", "PSH", "BIR", "IV", "formula_count", "herb_count", "herb_edge_count"]],
        left_on="target",
        right_on="target_symbol",
        how="left",
    ).drop(columns=["target_symbol"])

    for column in ["degree", "weighted_degree", "degree_centrality", "betweenness_centrality", "closeness_centrality", "eigenvector_centrality"]:
        metrics[f"{column}_percentile"] = percentile_rank(metrics[column].astype(float))
    metrics["hub_score"] = metrics[
        [
            "degree_centrality_percentile",
            "betweenness_centrality_percentile",
            "closeness_centrality_percentile",
            "eigenvector_centrality_percentile",
            "weighted_degree_percentile",
        ]
    ].mean(axis=1)
    metrics = metrics.sort_values(["hub_score", "weighted_degree", "target"], ascending=[False, False, True])

    args.metrics.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(args.metrics, index=False, encoding="utf-8-sig")
    metrics.to_csv(args.all_node_metrics, index=False, encoding="utf-8-sig")

    hubs = metrics[(metrics["hub_score"] >= 0.9) | (metrics["weighted_degree_percentile"] >= 0.9)].copy()
    hubs.to_csv(args.hubs, index=False, encoding="utf-8-sig")

    community = metrics[["target", "community"]].copy()
    community["modularity_method"] = "networkx greedy_modularity_communities"
    community["network_modularity"] = modularity
    community.to_csv(args.community, index=False, encoding="utf-8-sig")

    print(f"Wrote {args.edges}")
    print(f"Projection nodes: {graph.number_of_nodes()} edges: {graph.number_of_edges()}")
    print(f"Wrote {args.metrics}")
    print(f"Candidate hubs: {len(hubs)}")
    print(f"Modularity: {modularity:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
