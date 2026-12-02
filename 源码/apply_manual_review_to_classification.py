#!/usr/bin/env python3
"""Apply manual review recommendations to the rule-based target classification table."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1] / "补充数据"
DEFAULT_RULE_BASED = REPO_ROOT / "data/processed/target_function_annotation_rule_based.csv"
DEFAULT_MANUAL = REPO_ROOT / "data/processed/1target_function_annotation_manual_reviewed.xlsx"
DEFAULT_OUTPUT_CSV = REPO_ROOT / "data/processed/target_function_annotation_reviewed.csv"
DEFAULT_OUTPUT_XLSX = REPO_ROOT / "data/processed/target_function_annotation_reviewed.xlsx"

MODULES = ["PSH", "BIR", "IV"]


def clean(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def split_categories(primary: str, secondary: str) -> set[str]:
    categories = set()
    for value in [primary, secondary]:
        for item in clean(value).split(";"):
            item = item.strip()
            if item in MODULES:
                categories.add(item)
    return categories


def apply_review(row: pd.Series) -> pd.Series:
    manual_primary = clean(row.get("manual_recommended_primary_category", ""))
    manual_secondary = clean(row.get("manual_recommended_secondary_category", ""))
    manual_status = clean(row.get("manual_review_status", ""))
    manual_rationale = clean(row.get("manual_classification_rationale", "")) or clean(row.get("manual_override_reason", ""))

    if manual_primary:
        row["primary_category"] = manual_primary
        row["secondary_category"] = manual_secondary
        categories = split_categories(manual_primary, manual_secondary)
        for module in MODULES:
            row[module] = "TRUE" if module in categories else "FALSE"
        if manual_primary == "unresolved":
            for module in MODULES:
                row[module] = "FALSE"
            row["ambiguity_level"] = "Unresolved"
        elif len(categories) <= 1:
            row["ambiguity_level"] = "Low"
        elif len(categories) == 2:
            row["ambiguity_level"] = "Medium"
        else:
            row["ambiguity_level"] = "High"
        if manual_rationale:
            row["classification_rationale"] = manual_rationale
        row["review_status"] = manual_status or "manual_reviewed"
        row["classification_source"] = "manual_review_applied"
    else:
        row["review_status"] = clean(row.get("review_status", "")) or "rule_based_pending_review"
        row["classification_source"] = "rule_based_no_manual_review"
    return row


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rule-based", type=Path, default=DEFAULT_RULE_BASED)
    parser.add_argument("--manual", type=Path, default=DEFAULT_MANUAL)
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV)
    parser.add_argument("--output-xlsx", type=Path, default=DEFAULT_OUTPUT_XLSX)
    args = parser.parse_args()

    rule = pd.read_csv(args.rule_based, dtype=str).fillna("")
    manual = pd.read_excel(args.manual, sheet_name="Sheet1", dtype=str).fillna("")
    manual_columns = [
        "target_symbol",
        "review_priority",
        "manual_override",
        "manual_recommended_primary_category",
        "manual_recommended_secondary_category",
        "manual_override_reason",
        "manual_classification_rationale",
        "manual_review_status",
        "manual_confidence",
    ]
    missing = [column for column in manual_columns if column not in manual.columns]
    if missing:
        raise ValueError(f"Manual review file is missing required columns: {missing}")

    manual_review = manual[manual_columns].rename(
        columns={column: f"review_{column}" for column in manual_columns if column != "target_symbol"}
    )
    merged = rule.merge(manual_review, on="target_symbol", how="left")
    for column in manual_columns:
        if column == "target_symbol":
            continue
        review_column = f"review_{column}"
        merged[review_column] = merged[review_column].fillna("")
        merged[column] = merged[review_column]
        merged = merged.drop(columns=[review_column])

    reviewed = merged.apply(apply_review, axis=1)
    reviewed["manual_review_file"] = args.manual.relative_to(REPO_ROOT).as_posix()

    front_columns = [
        "target_symbol",
        "target_name",
        "PSH",
        "BIR",
        "IV",
        "primary_category",
        "secondary_category",
        "decision_tree_path",
        "matched_rules",
        "classification_rationale",
        "evidence_keywords",
        "pathway",
        "ambiguity_level",
        "source_reference",
        "rule_version",
        "classification_source",
        "curator",
        "review_status",
        "review_priority",
        "manual_override",
        "manual_recommended_primary_category",
        "manual_recommended_secondary_category",
        "manual_override_reason",
        "manual_classification_rationale",
        "manual_review_status",
        "manual_confidence",
        "manual_review_file",
        "manual_override_reason",
    ]
    front_columns = list(dict.fromkeys([column for column in front_columns if column in reviewed.columns]))
    remaining_columns = [column for column in reviewed.columns if column not in front_columns]
    reviewed = reviewed[front_columns + remaining_columns]

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    reviewed.to_csv(args.output_csv, index=False, encoding="utf-8-sig")
    reviewed.to_excel(args.output_xlsx, index=False)

    print(f"Wrote {args.output_csv}")
    print(f"Wrote {args.output_xlsx}")
    print("Rows:", len(reviewed))
    print("Classification source:")
    print(reviewed["classification_source"].value_counts().to_string())
    print("Primary category:")
    print(reviewed["primary_category"].value_counts().to_string())
    print("Review status:")
    print(reviewed["review_status"].value_counts().to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
