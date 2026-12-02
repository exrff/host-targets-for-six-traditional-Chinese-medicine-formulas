"""Replay the final analysis in a temporary copy and compare it with the archived results."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = "补充数据"
PROCESSED = "data/processed"
TABLES = "results/tables"
METRICS = "results/metrics"
NULL = "null_model"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest(root, manifest):
    for relative, expected in manifest.items():
        path = root / relative
        if not path.is_file() or digest(path) != expected:
            raise ValueError(f"Missing or changed snapshot file: {relative}")


def check_table(reference, actual, keys, selected=None):
    def load(path):
        table = pd.read_csv(path)
        if selected:
            table = table[selected]
        return table.sort_values(keys).reset_index(drop=True)

    pd.testing.assert_frame_equal(load(reference), load(actual), check_dtype=False, atol=1e-11, rtol=1e-8)


def apply_review_inputs(path, stage, manifest):
    with ZipFile(path) as archive:
        expected = set(manifest)
        if set(archive.namelist()) != expected:
            raise ValueError("The input archive does not match the manifest of this release")
        for name, sha in manifest.items():
            dest = stage / name
            data = archive.read(name)
            if hashlib.sha256(data).hexdigest() != sha or dest.exists():
                raise ValueError(f"Unexpected review input: {name}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)


def replay(stage, baseline, full=False):
    data = stage / DATA
    reference = baseline / DATA
    scratch = stage / "核对"
    scratch.mkdir(exist_ok=True)
    env = os.environ.copy()
    env.update(MPLBACKEND="Agg", PYTHONUTF8="1", PYTHONHASHSEED="0")

    def run(relative, *arguments):
        subprocess.run([sys.executable, str(stage / relative), *map(str, arguments)],
                       cwd=stage, env=env, check=True)

    def fresh_analysis(script, options, checks):
        # Keep frozen source files byte-identical. Write recomputations under 核对.
        arguments = [item for pair in options.items() for item in pair]
        run(f"源码/{script}.py", *arguments)
        for name, actual, keys, columns in checks:
            check_table(reference / name, actual, keys, columns)

    edges = f"{TABLES}/herb_covid_target_matches_evidence_graded.csv"
    matches = scratch / "matches.csv"
    fresh_analysis("match_herb_targets_to_covid19",
                   {"--output": matches, "--summary": scratch / "match_summary.csv"},
                   [(edges, matches, ["formula_id", "herb", "target_symbol"], None)])
    auto = scratch / "automatic.csv"
    fresh_analysis("classify_targets_with_decision_tree",
                   {"--output-csv": auto, "--output-xlsx": scratch / "automatic.xlsx"},
                   [(f"{PROCESSED}/target_function_annotation_rule_based.csv", auto, ["target_symbol"],
                     ["target_symbol", "PSH", "BIR", "IV", "primary_category", "secondary_category", "matched_rules"])])
    reviewed = scratch / "reviewed.csv"
    fresh_analysis("apply_manual_review_to_classification",
                   {"--rule-based": auto, "--output-csv": reviewed, "--output-xlsx": scratch / "reviewed.xlsx"},
                   [(f"{PROCESSED}/target_function_annotation_reviewed.csv", reviewed, ["target_symbol"],
                     ["target_symbol", "PSH", "BIR", "IV", "primary_category", "secondary_category", "classification_source"])])
    network_edges, network_nodes = scratch / "network_edges.csv", scratch / "network_nodes.csv"
    fresh_analysis("build_network_tables",
                   {"--nodes": network_nodes, "--edges": network_edges, "--figure5-nodes": scratch / "figure5_nodes.csv",
                    "--figure5-edges": scratch / "figure5_edges.csv"},
                   [(f"{PROCESSED}/network_nodes.csv", network_nodes, ["id"], None),
                    (f"{PROCESSED}/network_edges.csv", network_edges, ["source","target","edge_type"], None)])
    metrics = scratch / "metrics.csv"
    fresh_analysis("calculate_network_metrics",
                   {"--metrics": metrics, "--edges": scratch / "projection.csv", "--all-node-metrics": scratch / "all.csv",
                    "--hubs": scratch / "hubs.csv", "--community": scratch / "communities.csv"},
                   [(f"{PROCESSED}/target_projection_edges.csv", scratch / "projection.csv", ["source","target"], None),
                    (f"{METRICS}/network_centrality_metrics.csv", metrics, ["target"],
                     ["target", "degree", "weighted_degree", "degree_centrality", "betweenness_centrality",
                      "closeness_centrality", "eigenvector_centrality", "clustering_coefficient", "hub_score"])])
    run("源码/verify_analyses.py", "--rerank")
    check_table(reference / "C级证据探索性重排.csv", data / "C级证据探索性重排.csv", ["target"], ["target","hub_score","degree","weighted_degree"])
    run(f"{DATA}/{NULL}/verify_results.py")
    if full:
        run(f"{DATA}/{NULL}/run_null_model.py")
        check_table(reference / NULL / "null_model_summary.csv", data / NULL / "null_model_summary.csv",
                    ["model", "sampling", "metric"])
        for script in sorted((stage / "源码").glob("plot*.py")):
            run(script.relative_to(stage))
        for filename, keys in {
            "figure3_herb_functional_region_counts.csv": ["formula_id"],
            "figure4_target_functional_region_counts_wide.csv": ["formula_id"],
            "figure8_formula_functional_profile.csv": ["formula_id"],
        }.items():
            table = pd.read_csv(reference / TABLES / filename)
            check_table(reference / TABLES / filename, scratch / "绘图计算表" / filename,
                        keys if keys[0] in table else [table.columns[0]])
    centrality = pd.read_csv(metrics)
    assert len(centrality) == 140 and centrality.sort_values("hub_score", ascending=False).iloc[0]["target"] == "NFKB1"
    mod = pd.read_csv(scratch / "communities.csv")["network_modularity"]
    assert np.isclose(mod.iloc[0], 0.1071, atol=0.00005)
    print("Verified: final match, classification, network, and exact permutation results." +
          (" Monte Carlo results and plot source tables also agree." if full else ""))


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--inputs", type=Path, help="Author-supplied local review-input ZIP")
    args.add_argument("--full", action="store_true", help="Replay the 200,000 draws and plots")
    options = args.parse_args()
    contents = json.loads((ROOT / "snapshot_manifest.json").read_text(encoding="utf-8"))
    verify_manifest(ROOT, contents["publication_candidate"])
    print(f"Verified {len(contents['publication_candidate'])} candidate release files.")
    if options.inputs is None:
        print("Row-level reproduction requires the separate review-input ZIP. See README.md.")
        return
    with TemporaryDirectory(prefix="six_formulas_reproduction_") as tmp:
        baseline = Path(tmp) / "baseline"
        baseline.mkdir()
        for name in contents["publication_candidate"]:
            dest = baseline / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / name, dest)
        apply_review_inputs(options.inputs, baseline, contents["review_inputs"])
        stage = Path(tmp) / "rerun"
        shutil.copytree(baseline, stage)
        replay(stage, baseline, options.full)


if __name__ == "__main__":
    main()


