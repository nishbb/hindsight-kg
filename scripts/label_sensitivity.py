"""How much do the results depend on the outcome definition?

Two questions from the limitations list, answered from archived ClinVar submission summaries:
  1. Conflict-only downgrades: what if an edge counts as downgraded only when the 2026 aggregate
     is VUS or benign (conflict-only outcomes dropped), or only conflict-only outcomes count?
  2. Per-condition outcomes: what if the 2026 class is computed only from submissions whose MedGen
     concept equals the condition the edge had at T?
Also counts how often a submitter present at T itself moved out of P/LP (same SCV accession).

The per-condition aggregate follows ClinVar's precedence (guideline, expert panel, criteria
provided, other), and is checked against ClinVar's own aggregate before use. The GBMs
are refitted on every definition (same gene-grouped folds as M3). The GNN never uses outcomes, so
its scores do not change.

Usage: python scripts/label_sensitivity.py [--n-boot 500]
Outputs: results/label_sensitivity/*.csv|json
"""

from __future__ import annotations

import argparse
import gzip
import re
from collections import defaultdict

import pandas as pd

from kggc.data.clinvar import classify
from kggc.eval.baselines import gbm_cv_oof, gene_folds
from kggc.eval.features import NEIGHBOR, TABULAR
from kggc.eval.metrics import auroc, bootstrap_ci, paired_bootstrap_delta
from kggc.utils import PROC_DIR, RAW_DIR, RESULTS_DIR, write_json

METHODS = {
    "review stars": ("stars", -1),
    "gnomAD v2.1.1 AF": ("log10_gnomad_af", 1),
    "R-GCN score": ("gnn_rgcn", -1),
}
GBMS = {
    "GBM tabular": TABULAR,
    "GBM tabular + R-GCN": TABULAR + ["gnn_rgcn"],
    "GBM tabular + neighbour counts": TABULAR + NEIGHBOR,
    "GBM tabular + neighbour counts + R-GCN": TABULAR + NEIGHBOR + ["gnn_rgcn"],
}
PAIRS = [
    ("GBM tabular", "GBM tabular + R-GCN"),
    ("GBM tabular + neighbour counts", "GBM tabular + neighbour counts + R-GCN"),
]
CUI = re.compile(r"\b(CN?\d{6,7})\b")


def tier(status: str) -> int:
    s = status.lower()
    if "practice guideline" in s:
        return 3
    if "expert panel" in s:
        return 2
    return 1 if s.startswith("criteria provided") else 0


def aggregate(subs: list[tuple[str, int]]) -> str | None:
    """subs: (class, tier). Highest tier wins; mixed classes within it are a conflict."""
    subs = [s for s in subs if s[0] in ("PLP", "VUS", "BLB")]
    if not subs:
        return None
    top = max(t for _, t in subs)
    classes = {c for c, t in subs if t == top}
    if len(classes) == 1:
        return classes.pop()
    # without assertion criteria ClinVar reports mixed classes as conflicting as well
    return "CONFLICT"


def read_submissions(snap: str, want: set[int]) -> dict[int, list[dict]]:
    path = RAW_DIR / "clinvar" / f"submission_summary_{snap}.txt.gz"
    out: dict[int, list[dict]] = defaultdict(list)
    header = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#VariationID\t"):
                    header = line[1:].rstrip("\n").split("\t")
                continue
            f = line.rstrip("\n").split("\t")
            vid = int(f[0])
            if vid not in want:
                continue
            r = dict(zip(header, f))
            if r.get("ContributesToAggregateClassification", "yes") == "no" and snap == "2026-11":
                contributes = False
            else:
                contributes = True
            out[vid].append(
                {
                    "cls": classify(r["ClinicalSignificance"]),
                    "tier": tier(r["ReviewStatus"]),
                    "cuis": set(CUI.findall(r["ReportedPhenotypeInfo"])),
                    "scv": r["SCV"].split(".")[0],
                    "contributes": contributes,
                }
            )
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=500)
    args = ap.parse_args()
    out = RESULTS_DIR / "label_sensitivity"
    out.mkdir(parents=True, exist_ok=True)

    d = pd.read_parquet(PROC_DIR / "edge_scores.parquet")
    d["vid"] = d["variation_id"].astype(int)
    want = set(d["vid"])
    now, then = read_submissions("2026-11", want), read_submissions("2020-01", want)
    d["cui"] = d["condition_xrefs"].str.extract(r"MedGen:(CN?\d+)", expand=False)

    agg_all, agg_cond, self_moved, n_then = [], [], [], []
    for vid, cui in zip(d["vid"], d["cui"]):
        subs = now.get(vid, [])
        used = [s for s in subs if s["contributes"]]
        agg_all.append(aggregate([(s["cls"], s["tier"]) for s in used]))
        # a submission can be out of the variant-level aggregate only because of tier, so keep all
        cond = [(s["cls"], s["tier"]) for s in subs if cui in s["cuis"]]
        agg_cond.append(aggregate(cond))
        old = {s["scv"] for s in then.get(vid, []) if s["cls"] == "PLP"}
        n_then.append(len(old))
        self_moved.append(any(s["scv"] in old and s["cls"] in ("VUS", "BLB") for s in subs))
    d["agg_all"], d["agg_cond"], d["self_moved"] = agg_all, agg_cond, self_moved
    d["n_plp_scv_T"] = n_then

    chk = d[d["agg_all"].notna()]
    agreement = float((chk["agg_all"] == chk["latest_clnsig_class"]).mean())
    down = d[d["label"] == "downgraded"]
    plp, vus = d[d["clnsig_class"] == "PLP"], d[d["clnsig_class"] == "VUS"]
    cond_ok = d[d["agg_cond"].notna()]
    summary = {
        "n_edges": int(len(d)),
        "aggregate_rebuild_agreement_with_clinvar": agreement,
        "n_checked": int(len(chk)),
        "downgraded": int(len(down)),
        "downgraded_latest_class": down["latest_clnsig_class"].value_counts().to_dict(),
        "downgraded_where_a_T_submitter_moved_out_of_PLP": int(down["self_moved"].sum()),
        "conflict_only_where_a_T_submitter_moved": int(
            down.loc[down["latest_clnsig_class"] == "CONFLICT", "self_moved"].sum()
        ),
        "per_condition_available": int(len(cond_ok)),
        "per_condition_differs_from_variant_level": int(
            (cond_ok["agg_cond"] != cond_ok["latest_clnsig_class"]).sum()
        ),
        "variant_downgraded_but_condition_still_PLP": int(
            ((cond_ok["label"] == "downgraded") & (cond_ok["agg_cond"] == "PLP")).sum()
        ),
        "variant_downgraded_with_condition_class": int((cond_ok["label"] == "downgraded").sum()),
        "variant_stable_PLP_but_condition_downgraded": int(
            (
                (cond_ok["label"] == "stable_pathogenic")
                & cond_ok["agg_cond"].isin(["VUS", "BLB", "CONFLICT"])
            ).sum()
        ),
        "models_refitted": True,
    }

    def define(pool, cls_col, pos, neg):
        s = pool[pool[cls_col].isin(pos + neg)]
        return s, s[cls_col].isin(pos).astype(int).to_numpy()

    defs = {
        ("downgrade", "original (VUS, benign or conflict)"): define(
            plp, "latest_clnsig_class", ["VUS", "BLB", "CONFLICT"], ["PLP"]
        ),
        ("downgrade", "consensus only (VUS or benign)"): define(
            plp, "latest_clnsig_class", ["VUS", "BLB"], ["PLP"]
        ),
        ("downgrade", "conflict only"): define(plp, "latest_clnsig_class", ["CONFLICT"], ["PLP"]),
        ("downgrade", "per condition"): define(
            plp, "agg_cond", ["VUS", "BLB", "CONFLICT"], ["PLP"]
        ),
        ("downgrade", "per condition, consensus only"): define(
            plp, "agg_cond", ["VUS", "BLB"], ["PLP"]
        ),
        ("upgrade", "original"): define(vus, "latest_clnsig_class", ["PLP"], ["VUS"]),
        ("upgrade", "per condition"): define(vus, "agg_cond", ["PLP"], ["VUS"]),
    }
    rows, deltas = [], []
    for (task, name), (s, y) in defs.items():
        up = task == "upgrade"
        scores = {}
        for m, (col, sign) in METHODS.items():
            sg = sign * (-1 if up else 1)  # raw features flip direction for upgrades
            v = (sg * s[col]).to_numpy(float)
            if pd.isna(v).any():
                continue
            scores[m] = v
        f = s.copy()
        f["y"] = y
        f["gnn_rgcn"] = f["gnn_rgcn"].fillna(f["gnn_rgcn"].median())
        fold = gene_folds(f["gene_id"].to_numpy(), 5, seed=0)
        for m, cols in GBMS.items():
            scores[m] = gbm_cv_oof(f, cols, fold)
        for m, v in scores.items():
            lo, hi = bootstrap_ci(y, v, auroc, n_boot=args.n_boot, seed=0)[-2:]
            rows.append(
                dict(task=task, outcome=name, method=m, n=len(y), positives=int(y.sum()),
                     auroc=auroc(y, v), lo=lo, hi=hi)
            )  # fmt: skip
        for a, b in PAIRS:
            dl, lo, hi, pv = paired_bootstrap_delta(y, scores[a], scores[b], auroc, args.n_boot, 0)
            deltas.append(dict(task=task, outcome=name, baseline=a, delta=dl, lo=lo, hi=hi, p=pv))
    R = pd.DataFrame(rows)
    R.to_csv(out / "auroc_by_definition.csv", index=False)
    write_json(summary | {"gnn_delta": deltas}, out / "summary.json")
    print(summary)
    print(R.pivot_table(index=["task", "outcome", "positives"], columns="method", values="auroc").round(3).to_string())  # fmt: skip
    for x in deltas:
        print(x)


if __name__ == "__main__":
    main()
