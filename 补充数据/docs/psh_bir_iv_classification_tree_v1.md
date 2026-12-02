# PSH/BIR/IV Classification Tree v1

This document defines the rule-based decision tree used to classify HERB-COVID matched targets into PSH, BIR, and IV modules.

The classifier is designed to be reproducible and auditable. It is not a replacement for biological review; instead, it provides the primary rule-based assignment and leaves review fields for manual quality control.

## Inputs

The decision tree uses:

- HERB-COVID matched target summary: `results/tables/herb_covid_target_match_summary.csv`
- Reactome target-pathway annotation: `data/processed/target_pathway_annotation_full.csv`
- PSH/BIR/IV rulebook: `docs/psh_bir_iv_rulebook_v1.md`

## Core Principle

Classification is multi-label. A target can be assigned to one, two, or all three modules if independent rule evidence is present.

Anti-inflammatory activity, inflammatory resolution, suppression of excessive inflammation, and protection from immune-mediated tissue injury are assigned to PSH, not BIR. BIR requires separate immune defense, immune activation, immune surveillance, or immune coordination evidence.

## Decision Tree

```text
Target
|
|-- Step 1. Direct IV evidence?
|   |-- Hit if Reactome/pathway/target evidence contains:
|   |      SARS-CoV-2, viral entry, viral replication,
|   |      viral transcription/translation/assembly/release,
|   |      host-virus interaction, antiviral state,
|   |      ACE2/S protein, or curated viral host-factor target hints.
|   |-- If hit: IV = TRUE
|
|-- Step 2. PSH evidence?
|   |-- Hit if evidence contains:
|   |      anti-inflammatory regulation, inflammatory resolution,
|   |      tissue protection, cytoprotection, oxidative stress response,
|   |      apoptosis/cell-death control, autophagy, mitochondrial recovery,
|   |      metabolic homeostasis, epithelial/endothelial barrier,
|   |      ECM remodeling, angiogenesis, coagulation/hemostasis.
|   |-- If hit: PSH = TRUE
|
|-- Step 3. BIR evidence?
|   |-- Hit if evidence contains:
|   |      innate/adaptive immune activation, cytokine coordination,
|   |      interferon signaling, antigen presentation, leukocyte recruitment,
|   |      macrophage/T/B/NK cell regulation, complement,
|   |      TLR/NLR/inflammasome defense signaling.
|   |-- If hit: BIR = TRUE
|   |-- Anti-inflammatory-only evidence does not trigger BIR.
|
|-- Step 4. Primary category
|   |-- If direct IV evidence: primary = IV
|   |-- Else if PSH: primary = PSH
|   |-- Else if BIR: primary = BIR
|   |-- Else: primary = unresolved
|
|-- Step 5. Ambiguity
|   |-- 1 label: Low
|   |-- 2 labels: Medium
|   |-- 3 labels: High
|   |-- 0 labels: Unresolved
```

## Outputs

The classification tree produces:

- `data/processed/target_function_annotation_rule_based.csv`
- `data/processed/target_function_annotation_rule_based.xlsx`

Required audit fields include:

- `decision_tree_path`
- `matched_rules`
- `evidence_keywords`
- `classification_rationale`
- `rule_version`
- `review_status`
- `manual_override`
- `manual_override_reason`

## Review Policy

Manual review is required for:

- all `unresolved` targets;
- all `High` ambiguity targets;
- all candidate hubs;
- all targets where the manuscript makes a mechanistic claim.
