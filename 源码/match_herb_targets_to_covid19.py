#!/usr/bin/env python3
"""Match evidence-graded HERB targets against the COVID-19 target master."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1] / "补充数据"
DEFAULT_HERB_EDGES = REPO_ROOT / "data/processed/herb_target_evidence_graded_edges.csv"
DEFAULT_COVID_TARGETS = REPO_ROOT / "data/processed/covid19_target_master.csv"
DEFAULT_OUTPUT = REPO_ROOT / "results/tables/herb_covid_target_matches_evidence_graded.csv"
DEFAULT_SUMMARY = REPO_ROOT / "results/tables/herb_covid_target_match_summary.csv"


def join_unique(values: pd.Series) -> str:
    return ";".join(sorted({str(value) for value in values if str(value) and str(value) != "nan"}))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--herb-edges", type=Path, default=DEFAULT_HERB_EDGES)
    parser.add_argument("--covid-targets", type=Path, default=DEFAULT_COVID_TARGETS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    args = parser.parse_args()

    herb_edges = pd.read_csv(args.herb_edges, dtype=str).fillna("")
    covid_targets = pd.read_csv(args.covid_targets, dtype=str).fillna("")

    covid_summary = (
        covid_targets.groupby("target_symbol", as_index=False)
        .agg(
            covid_target_name=("target_name", join_unique),
            covid_sources=("source_database", join_unique),
            covid_evidence_types=("evidence_type", join_unique),
            covid_references=("reference", join_unique),
            covid_source_record_count=("source_record_id", "nunique"),
        )
    )

    matches = herb_edges.merge(covid_summary, left_on="target_symbol", right_on="target_symbol", how="inner")
    matches["match_type"] = "exact_HGNC_symbol"
    matches["covid_source"] = matches["covid_sources"]
    matches["herb_target_source"] = matches["source_database"]

    columns = [
        "formula_id",
        "herb",
        "herb_entity_type",
        "ingredient",
        "target_symbol",
        "target_name",
        "covid_target_name",
        "covid_source",
        "herb_target_source",
        "match_type",
        "evidence_grade",
        "evidence_type",
        "confidence_score",
        "reference",
        "covid_references",
        "covid_source_record_count",
        "curation_note",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    matches[columns].drop_duplicates().to_csv(args.output, index=False, encoding="utf-8-sig")

    summary = (
        matches.groupby(["target_symbol", "target_name"], as_index=False)
        .agg(
            formula_ids=("formula_id", join_unique),
            formula_count=("formula_id", "nunique"),
            herbs=("herb", join_unique),
            herb_count=("herb", "nunique"),
            herb_edge_count=("target_symbol", "size"),
            evidence_grades=("evidence_grade", join_unique),
            herb_evidence_types=("evidence_type", join_unique),
            covid_sources=("covid_sources", join_unique),
            covid_evidence_types=("covid_evidence_types", join_unique),
            covid_source_record_count=("covid_source_record_count", "max"),
        )
        .sort_values(["formula_count", "herb_count", "herb_edge_count", "target_symbol"], ascending=[False, False, False, True])
    )
    summary.to_csv(args.summary, index=False, encoding="utf-8-sig")

    print(f"Wrote {args.output}")
    print(f"Matched edge rows: {len(matches)}")
    print(f"Wrote {args.summary}")
    print(f"Matched unique targets: {matches['target_symbol'].nunique()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
