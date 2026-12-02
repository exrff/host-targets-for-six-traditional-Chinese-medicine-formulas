import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "补充数据"

def rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))

def flags(row):
    return tuple(row[k].lower() in ("true", "1", "yes") for k in ("PSH", "BIR", "IV"))

def label_totals(genes, annotations):
    return [sum(annotations[g][i] for g in genes) for i in range(3)]

def main():
    manifest = json.loads((DATA/"null_model/run_manifest.json").read_text(encoding="utf-8"))
    for info in manifest["inputs"].values():
        assert hashlib.sha256((DATA / info["path"]).read_bytes()).hexdigest() == info["sha256"], info
    edges = rows("results/tables/herb_covid_target_matches_evidence_graded.csv")
    reviewed = rows("data/processed/target_function_annotation_reviewed.csv")
    rule = rows("data/processed/target_function_annotation_rule_based.csv")
    key = "target_symbol"
    after = {r[key]: flags(r) for r in reviewed}
    before = {r[key]: flags(r) for r in rule}
    assert len(after) == len(before) == 140 and after.keys() == before.keys()
    counts = label_totals(after, after)
    assert counts == [109, 76, 25]
    pairs = {(r["herb"], r[key], r["evidence_grade"]) for r in edges}
    assert len(edges) == 770 and len(pairs) == 418
    c = [r for r in edges if r["evidence_grade"] == "C"]
    c_genes = {r[key] for r in c}
    c_herbs = {r["herb"] for r in c}
    c_stats = {}
    for formula in sorted({r["formula_id"] for r in c}):
        e = [r for r in c if r["formula_id"] == formula]
        herbs = {r["herb"] for r in e}
        genes = {r[key] for r in e}
        profiles = [tuple(any(after[r[key]][i] for r in e if r["herb"] == herb) for i in range(3)) for herb in herbs]
        c_stats[formula] = [len(herbs), len(genes), *map(sum, zip(*profiles))]
    priorities = [
        dict(Counter(next((k for k in order if r[k].lower() in ("true","1","yes")), "unresolved") for r in rule))
        for order in (("IV", "PSH", "BIR"), ("IV", "BIR", "PSH"))
    ]
    strict_flags = {
        r[key]: tuple(sum(part.startswith(k+".") for part in set(r["matched_rules"].split(";"))) >= 2
                      for k in ("PSH", "BIR", "IV")) for r in rule
    }
    result = dict(automatic_primary_counts=priorities, two_rule_counts=label_totals(strict_flags, strict_flags),
                  two_rule_unresolved=sum(not any(v) for v in strict_flags.values()),
automatic_totals=label_totals(before, before), reviewed_totals=counts,
                  automatic_unresolved=sum(not any(v) for v in before.values()),
                  reviewed_unresolved=sum(not any(v) for v in after.values()),
                  label_changes=sum(before[g]!=after[g] for g in before),
                  reviewed_rows=sum(r["classification_source"]=="manual_review_applied" for r in reviewed),
                  C_herbs=len(c_herbs), C_targets=len(c_genes), C_labels=label_totals(c_genes, after),
                  C_stats=c_stats, C_rows=len(c), zero_experimental=sum(r["evidence_grade"] in ("A","B") for r in edges))
    (ROOT/"核对"/"统计核对.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False))
    if __import__("sys").argv[1:] == ["--rerank"]:
        from tempfile import TemporaryDirectory
        from subprocess import run
        from sys import executable
        with TemporaryDirectory() as name:
            stage=Path(name)
            inputs=stage/"evidence_C.csv"
            with inputs.open("w",encoding="utf-8",newline="") as file:
                writer=csv.DictWriter(file,fieldnames=list(c[0]))
                writer.writeheader()
                writer.writerows(c)
            out = ROOT/"补充数据"/"C级证据探索性重排.csv"
            run([executable, str(Path(__file__).with_name("calculate_network_metrics.py")),
                 "--matches", str(inputs), "--function", str(DATA/"data/processed/target_function_annotation_reviewed.csv"),
                 "--metrics", str(out), "--edges", str(stage/"edges.csv"),
                 "--all-node-metrics", str(stage/"all.csv"), "--hubs", str(stage/"hubs.csv"),
                 "--community", str(stage/"community.csv")], check=True)
if __name__ == "__main__":
    main()

