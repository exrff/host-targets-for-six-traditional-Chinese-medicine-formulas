#!/usr/bin/env python3
"""Classify HERB-COVID targets with an auditable PSH/BIR/IV decision tree."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1] / "补充数据"
DEFAULT_MATCH_SUMMARY = REPO_ROOT / "results/tables/herb_covid_target_match_summary.csv"
DEFAULT_TARGET_PATHWAY = REPO_ROOT / "data/processed/target_pathway_annotation_full.csv"
DEFAULT_OUTPUT_CSV = REPO_ROOT / "data/processed/target_function_annotation_rule_based.csv"
DEFAULT_OUTPUT_XLSX = REPO_ROOT / "data/processed/target_function_annotation_rule_based.xlsx"

RULE_VERSION = "psh_bir_iv_classification_tree_v1"

IV_RULES = {
    "IV.direct_sars_cov_2": ["sars-cov-2", "sars cov 2", "covid-19"],
    "IV.viral_lifecycle": [
        "viral entry",
        "viral replication",
        "viral transcription",
        "viral translation",
        "translation of viral",
        "viral assembly",
        "viral release",
        "viral life cycle",
    ],
    "IV.host_virus_interaction": ["host-virus", "host virus", "sars-cov-2-host interactions", "viral host factor"],
    "IV.antiviral_state": ["antiviral", "interferon-stimulated gene", "interferon stimulated gene"],
    "IV.entry_factor": ["ace2", "s protein", "spike protein", "tmprss2"],
}

PSH_RULES = {
    "PSH.anti_inflammatory_resolution": [
        "anti-inflammatory",
        "inflammatory resolution",
        "interleukin-10 signaling",
        "interleukin-4 and interleukin-13 signaling",
        "suppression of inflammation",
    ],
    "PSH.tissue_protection_repair": [
        "repair",
        "regeneration",
        "wound",
        "cytoprotection",
        "cellular response to stress",
        "cellular responses to stress",
        "cellular responses to stimuli",
    ],
    "PSH.barrier_vascular_matrix": [
        "barrier",
        "junction",
        "epithelial",
        "endothelial",
        "extracellular matrix",
        "ecm",
        "angiogenesis",
        "hemostasis",
        "coagulation",
    ],
    "PSH.stress_metabolic_homeostasis": [
        "oxidative stress",
        "reactive oxygen",
        "detoxification",
        "heme oxygenase",
        "mitochondrial",
        "metabolism",
        "homeostasis",
        "autophagy",
    ],
    "PSH.cell_death_control": ["apoptosis", "cell death", "survival", "senescence", "programmed cell death"],
}

BIR_RULES = {
    "BIR.immune_system": ["immune system", "innate immune", "adaptive immune"],
    "BIR.cytokine_coordination": ["cytokine signaling", "signaling by interleukins", "interleukin-1", "interleukin-17"],
    "BIR.interferon_antigen": ["interferon", "antigen presentation"],
    "BIR.leukocyte_recruitment": [
        "leukocyte",
        "neutrophil",
        "macrophage",
        "t cell",
        "b cell",
        "nk cell",
        "cell recruitment",
        "chemokine",
    ],
    "BIR.complement_pattern_recognition": [
        "complement",
        "toll-like receptor",
        "tlr",
        "nod-like receptor",
        "inflammasome",
        "c-type lectin",
        "dectin",
    ],
}

TARGET_HINTS = {
    "ACE2": {"IV": ["IV.entry_factor"], "reason": "ACE2 is a SARS-CoV-2 entry host factor."},
    "TMPRSS2": {"IV": ["IV.entry_factor"], "reason": "TMPRSS2 is a SARS-CoV-2 entry host protease."},
    "IFNG": {"BIR": ["BIR.interferon_antigen"], "IV": ["IV.antiviral_state"], "reason": "IFNG supports immune activation and antiviral interferon state."},
    "IFNB1": {"BIR": ["BIR.interferon_antigen"], "IV": ["IV.antiviral_state"], "reason": "IFNB1 supports immune activation and antiviral interferon state."},
    "IL10": {"PSH": ["PSH.anti_inflammatory_resolution"], "reason": "IL10 is treated as anti-inflammatory resolution/self-healing evidence."},
}


@dataclass
class RuleHit:
    module: str
    rule_id: str
    keyword: str


def normalize(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value)


def match_rules(text: str, module: str, rules: dict[str, list[str]]) -> list[RuleHit]:
    lowered = text.lower()
    hits: list[RuleHit] = []
    for rule_id, keywords in rules.items():
        for keyword in keywords:
            if keyword.lower() in lowered:
                hits.append(RuleHit(module=module, rule_id=rule_id, keyword=keyword))
    return hits


def join_unique(values: list[str]) -> str:
    return ";".join(sorted({value for value in values if value}))


def classify(row: pd.Series) -> dict[str, str]:
    evidence_text = " | ".join(
        [
            normalize(row.get("target_symbol")),
            normalize(row.get("target_name")),
            normalize(row.get("pathway")),
            normalize(row.get("covid_evidence_types")),
        ]
    )
    target = normalize(row.get("target_symbol"))

    hits = []
    hits.extend(match_rules(evidence_text, "IV", IV_RULES))
    hits.extend(match_rules(evidence_text, "PSH", PSH_RULES))
    hits.extend(match_rules(evidence_text, "BIR", BIR_RULES))

    hint_reason = ""
    if target in TARGET_HINTS:
        hint = TARGET_HINTS[target]
        hint_reason = hint["reason"]
        for module in ["PSH", "BIR", "IV"]:
            for rule_id in hint.get(module, []):
                hits.append(RuleHit(module=module, rule_id=rule_id, keyword=hint_reason))

    labels = {hit.module for hit in hits}
    if not labels:
        labels = {"unresolved"}

    if "IV" in labels:
        primary = "IV"
    elif "PSH" in labels:
        primary = "PSH"
    elif "BIR" in labels:
        primary = "BIR"
    else:
        primary = "unresolved"

    ordered_labels = [label for label in ["PSH", "BIR", "IV"] if label in labels]
    secondary = ";".join([label for label in ordered_labels if label != primary])
    ambiguity = "Unresolved" if "unresolved" in labels else ("Low" if len(ordered_labels) == 1 else ("Medium" if len(ordered_labels) == 2 else "High"))

    matched_rules = join_unique([hit.rule_id for hit in hits])
    keywords = join_unique([hit.keyword for hit in hits])
    path_steps = ["ROOT"]
    path_steps.append("IV:hit" if "IV" in labels else "IV:no_hit")
    path_steps.append("PSH:hit" if "PSH" in labels else "PSH:no_hit")
    path_steps.append("BIR:hit" if "BIR" in labels else "BIR:no_hit")
    path_steps.append(f"PRIMARY:{primary}")

    rationale = []
    if "IV" in labels:
        rationale.append("IV assigned by direct SARS-CoV-2, viral lifecycle, host-virus interaction, antiviral-state, or entry-factor rule.")
    if "PSH" in labels:
        rationale.append("PSH assigned by self-healing, tissue-protection, anti-inflammatory resolution, stress-response, barrier, metabolic, or cell-death-control rule.")
    if "BIR" in labels:
        rationale.append("BIR assigned by immune defense, immune activation, cytokine coordination, interferon, leukocyte, complement, or pattern-recognition rule.")
    if "unresolved" in labels:
        rationale.append("No classification tree rule was matched; manual review is required.")
    if hint_reason:
        rationale.append(f"Target-specific hint: {hint_reason}")

    return {
        "PSH": "TRUE" if "PSH" in labels else "FALSE",
        "BIR": "TRUE" if "BIR" in labels else "FALSE",
        "IV": "TRUE" if "IV" in labels else "FALSE",
        "primary_category": primary,
        "secondary_category": secondary,
        "classification_rationale": " ".join(rationale),
        "evidence_keywords": keywords,
        "decision_tree_path": " > ".join(path_steps),
        "matched_rules": matched_rules,
        "ambiguity_level": ambiguity,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--match-summary", type=Path, default=DEFAULT_MATCH_SUMMARY)
    parser.add_argument("--target-pathway", type=Path, default=DEFAULT_TARGET_PATHWAY)
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT_CSV)
    parser.add_argument("--output-xlsx", type=Path, default=DEFAULT_OUTPUT_XLSX)
    args = parser.parse_args()

    summary = pd.read_csv(args.match_summary, dtype=str).fillna("")
    target_pathway = pd.read_csv(args.target_pathway, dtype=str).fillna("")
    pathway_by_target = (
        target_pathway.groupby("target_symbol", as_index=False)
        .agg(
            pathway=("pathway_name", lambda values: ";".join(sorted(set(values)))),
            source_reference=("pathway_id", lambda values: ";".join(sorted(set(values)))),
        )
        if not target_pathway.empty
        else pd.DataFrame(columns=["target_symbol", "pathway", "source_reference"])
    )
    table = summary.merge(pathway_by_target, on="target_symbol", how="left")
    table["pathway"] = table["pathway"].fillna("")
    table["source_reference"] = table["source_reference"].fillna("")

    class_rows = pd.DataFrame([classify(row) for _, row in table.iterrows()])
    table = pd.concat([table.reset_index(drop=True), class_rows], axis=1)
    table["rule_version"] = RULE_VERSION
    table["curator"] = "decision_tree"
    table["review_status"] = table["ambiguity_level"].map(
        {
            "Low": "automated_low_ambiguity_pending_spot_check",
            "Medium": "automated_medium_ambiguity_requires_review",
            "High": "automated_high_ambiguity_requires_review",
            "Unresolved": "unresolved_requires_manual_review",
        }
    )
    table["manual_override"] = "FALSE"
    table["manual_override_reason"] = ""

    output_columns = [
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
        "curator",
        "review_status",
        "manual_override",
        "manual_override_reason",
        "formula_ids",
        "formula_count",
        "herbs",
        "herb_count",
        "herb_edge_count",
        "evidence_grades",
        "herb_evidence_types",
        "covid_sources",
        "covid_evidence_types",
        "covid_source_record_count",
    ]

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    table[output_columns].to_csv(args.output_csv, index=False, encoding="utf-8-sig")
    table[output_columns].to_excel(args.output_xlsx, index=False)

    print(f"Wrote {args.output_csv}")
    print(f"Wrote {args.output_xlsx}")
    print(table["primary_category"].value_counts().to_string())
    print(table["ambiguity_level"].value_counts().to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
