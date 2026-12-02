# PSH/BIR/IV Rulebook v1

This rulebook defines how targets should be assigned to PSH, BIR, and IV during the full reanalysis.

The definitions should follow the conceptual framework of the manuscript, with one important clarification for this reanalysis: anti-inflammatory activity is assigned to the PSH module, not to the BIR module. In this rulebook, anti-inflammatory effects are interpreted as part of host self-healing, inflammatory resolution, and tissue-protective recovery.

## Categories

### PSH: Promoting Self-Healing / Intrinsic Repair Capacity

Assign PSH when target evidence supports one or more of:

- tissue repair;
- epithelial or endothelial barrier restoration;
- cytoprotection;
- anti-apoptotic signaling;
- oxidative stress response;
- mitochondrial recovery;
- metabolic homeostasis;
- vascular stabilization;
- extracellular matrix remodeling during recovery;
- resolution of inflammation.
- anti-inflammatory regulation;
- suppression of excessive inflammatory injury;
- negative regulation of inflammatory cytokine damage;
- protection from immune-mediated tissue injury.

Example evidence keywords:

```text
tissue repair
barrier integrity
cytoprotection
oxidative stress
mitochondrial function
angiogenesis
ECM remodeling
resolution
anti-inflammatory
negative regulation of inflammation
inflammatory resolution
tissue-protective inflammation control
homeostasis
```

### BIR: Balancing Immune Response

Assign BIR when target evidence supports host immune defense, immune surveillance, immune activation, or immune coordination against infection. BIR should not be used merely because a target is anti-inflammatory.

Assign BIR when target evidence supports one or more of:

- cytokine regulation;
- innate immune activation;
- adaptive immune regulation;
- leukocyte recruitment;
- complement activation;
- interferon signaling;
- antigen presentation;
- pathogen clearance;
- immune surveillance;
- immune cell differentiation or activation;
- immune homeostasis.

Example evidence keywords:

```text
cytokine
chemokine
immune activation
interferon
complement
leukocyte migration
antigen presentation
pathogen clearance
immune surveillance
macrophage
T cell
B cell
NK cell
```

Exclusion rule for BIR:

```text
If the evidence mainly indicates anti-inflammatory activity, inflammatory resolution, suppression of cytokine storm, reduced immune-mediated tissue damage, or protection from excessive inflammation, assign PSH rather than BIR.
```

### IV: Direct or Indirect Antiviral Inhibition

Assign IV when target evidence supports one or more of:

- viral entry;
- viral replication;
- viral assembly or release;
- viral protease/polymerase activity;
- host factor required for viral life cycle;
- interferon-induced antiviral state;
- nucleotide synthesis required for viral replication;
- experimentally observed antiviral effect.

Example evidence keywords:

```text
viral entry
viral replication
antiviral
host-virus interaction
interferon-stimulated gene
viral protease
viral polymerase
nucleotide synthesis
ACE2/S protein
```

## Multi-Label Rules

Multi-label classification is allowed. A target should receive all categories supported by evidence.

Examples:

- IL10 should usually be PSH when the supporting evidence emphasizes anti-inflammatory signaling, inflammatory resolution, or reduction of immune-mediated tissue damage. It may also receive BIR only when explicit evidence supports broader immune coordination or immune homeostasis beyond anti-inflammatory recovery.
- IFNG can be BIR and IV because it regulates immune activation and antiviral interferon responses.
- ACE/ACE2-related mechanisms may be PSH, BIR, and IV depending on the specific pathway evidence.

## Primary Category Rule

If a target has multiple labels, assign a primary category according to the most direct evidence:

1. Direct antiviral life-cycle evidence -> IV primary.
2. Direct repair, homeostasis, anti-inflammatory, or inflammatory-resolution evidence -> PSH primary.
3. Direct immune defense, antigen presentation, leukocyte recruitment, interferon immune activation, or pathogen clearance evidence -> BIR primary.
4. If evidence is balanced, mark as `multi-functional`.

Anti-inflammatory priority rule:

```text
When a target has both immune and anti-inflammatory descriptions, classify the anti-inflammatory/recovery component as PSH. Only add BIR if there is separate evidence for immune defense, immune activation, immune surveillance, or pathogen clearance.
```

## Ambiguity Level

| Level | Meaning |
| --- | --- |
| Low | One clear category with direct evidence |
| Medium | Two categories or partly context-dependent evidence |
| High | Three categories, conflicting evidence, or broad pleiotropic target |
| Unresolved | Insufficient evidence for confident assignment |

## Evidence Requirements

Each classification row must include:

```text
target_symbol
target_name
PSH
BIR
IV
primary_category
secondary_category
classification_rationale
evidence_keywords
pathway
ambiguity_level
source_reference
curator
review_status
```

## Review Process

Recommended review process:

1. First-pass automated annotation from pathway and GO keywords.
2. Manual review of all multi-label and high-ambiguity targets.
3. Independent second review for cytokines, chemokines, and pleiotropic signaling targets.
4. Final disagreement resolution with recorded rationale.
