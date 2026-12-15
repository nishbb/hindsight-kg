"""Disease-area case studies on the saved M3 scores (CPU, minutes, no API calls unless --agent).

Every area is the MONDO 2019 subtree of one root. For each area this writes the edges, AUROC with
bootstrap CIs (only when at least --min-pos edges were revised), a confusion table of the GNN-only
conformal rule, the top revised genes, and one page of plain text generated from those numbers.

Usage:
  python scripts/case_studies.py                              # all areas in configs/case_studies.yaml
  python scripts/case_studies.py --area long_qt
  python scripts/case_studies.py --root MONDO:0007947 --name marfan
  python scripts/case_studies.py --area long_qt --agent 40    # also audit 40 edges with the LLM
Outputs: results/case_studies/<area>/, results/case_studies/summary.csv
"""

from __future__ import annotations

import argparse

import pandas as pd
import yaml

from kggc.data.obo import parse_obo
from kggc.eval.baselines import gbm_cv_oof, gene_folds, task_frame
from kggc.eval.features import NEIGHBOR, TABULAR
from kggc.eval.metrics import auroc, bootstrap_ci, paired_bootstrap_delta
from kggc.utils import PROC_DIR, RAW_DIR, RESULTS_DIR

METHODS = {
    "review stars": ("stars", -1),
    "R-GCN score": ("gnn_rgcn", -1),
    "GBM tabular": ("oof::GBM tabular", 1),
    "GBM tabular + R-GCN": ("oof::GBM tabular + GNN (rgcn)", 1),
    "GBM tabular + neighbour counts": ("oof::nb", 1),
    "GBM tabular + neighbour counts + R-GCN": ("oof::nb_gnn", 1),
}
PAIRS = [
    ("GBM tabular", "GBM tabular + R-GCN"),
    ("GBM tabular + neighbour counts", "GBM tabular + neighbour counts + R-GCN"),
]
TRUTH = {
    "downgraded": "downgrade",
    "upgraded": "upgrade",
    "stable_pathogenic": "keep",
    "stable_vus": "keep",
}


def subtree(mondo, root: str) -> set[str]:
    kids: dict[str, list[str]] = {}
    for t in mondo.values():
        for p in t.is_a:
            kids.setdefault(p, []).append(t.id)
    out, stack = {root}, [root]
    while stack:
        for k in kids.get(stack.pop(), ()):
            if k not in out:
                out.add(k)
                stack.append(k)
    return out


def add_neighbour_oof(d: pd.DataFrame) -> pd.DataFrame:
    """Out-of-fold scores of the two neighbour-count models, refitted exactly as in M3."""
    for task in ("downgrade", "upgrade"):
        f = task_frame(d, task)
        f["gnn_rgcn"] = f["gnn_rgcn"].fillna(f["gnn_rgcn"].median())
        fold = gene_folds(f["gene_id"].to_numpy(), 5, seed=0)
        for col, cols in (
            ("oof::nb", TABULAR + NEIGHBOR),
            ("oof::nb_gnn", TABULAR + NEIGHBOR + ["gnn_rgcn"]),
        ):
            p = pd.Series(gbm_cv_oof(f, cols, fold), index=f["variation_id"])
            m = d["variation_id"].isin(p.index)
            d.loc[m, col] = p.reindex(d.loc[m, "variation_id"]).to_numpy()
    return d


def gnn_rule(cls: str, s: str) -> str:
    """Same rule as M5 config (a)."""
    if cls == "PLP":
        return {"blb": "downgrade", "plp": "keep"}.get(s, "needs_review")
    return {"plp": "upgrade", "blb": "keep"}.get(s, "needs_review")


def run_agent(e: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    from kggc.agent.agent import AgentConfig, CachedLLM, audit_edge
    from kggc.agent.tools import TimeTTools

    # balanced over the four outcomes where they exist, so accuracy is not driven by prevalence
    per = max(1, n // e["label"].nunique())
    s = pd.concat([g.sample(min(per, len(g)), random_state=seed) for _, g in e.groupby("label")])
    names = ["dossier", "literature_search", "kg_neighborhood", "gnn_score", "gnn_explain"]
    tools, llm = TimeTTools("rgcn"), CachedLLM(AgentConfig(tools=names))
    rows = []
    for vid, lab in zip(s["variation_id"], s["label"]):
        r = audit_edge(llm, tools, int(vid), 6, names)
        rows.append(
            {
                "variation_id": vid,
                "truth": TRUTH[lab],
                "verdict": r["verdict"],
                "confidence": r["confidence"],
                "rationale": r["rationale"],
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--area")
    ap.add_argument("--root")
    ap.add_argument("--name")
    ap.add_argument("--agent", type=int, default=0, help="edges to audit with the LLM agent")
    ap.add_argument("--min-pos", type=int, default=20)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    if bool(args.root) != bool(args.name):
        ap.error("--root and --name go together")

    areas = yaml.safe_load(open("configs/case_studies.yaml"))["areas"]
    full = not (args.root or args.area)
    if args.root:
        areas = {args.name: {"root": args.root}}
    elif args.area:
        areas = {args.area: areas[args.area]}
    mondo = parse_obo(RAW_DIR / "mondo" / "mondo_2019-11-25.obo")
    d = pd.read_parquet(PROC_DIR / "edge_scores.parquet")
    d = add_neighbour_oof(d)
    base = RESULTS_DIR / "case_studies"
    allrows = []
    for area, cfg in areas.items():
        root = cfg["root"]
        if root not in mondo:
            raise SystemExit(f"{root} is not in MONDO 2019-11-25")
        e = d[d["mondo_id"].isin(subtree(mondo, root))].copy()
        if e.empty:
            raise SystemExit(f"{root}: no labelled edges")
        out = base / area
        out.mkdir(parents=True, exist_ok=True)
        e["gnn_verdict"] = [gnn_rule(c, s) for c, s in zip(e["clnsig_class"], e["gnn_rgcn_set"])]
        cols = ["variation_id", "name", "gene_symbol", "condition_name", "clnsig", "review_status", "consequence", "label", "latest_clnsig", "gnn_rgcn", "gnn_rgcn_set", "gnn_verdict"]  # fmt: skip
        e[cols].to_csv(out / "edges.csv", index=False)
        rows, txt = [], [f"# Case study: {mondo[root].name} ({root})", ""]
        vc = e["label"].value_counts()
        txt.append(
            f"{len(e):,} time-T ClinVar edges in the MONDO 2019 subtree: "
            + ", ".join(f"{int(vc.get(k, 0)):,} {k.replace('_', ' ')}" for k in TRUTH)
            + "."
        )
        for task, cls, pos in (("downgrade", "PLP", "downgraded"), ("upgrade", "VUS", "upgraded")):
            p = e[e["clnsig_class"] == cls]
            y = (p["label"] == pos).astype(int).to_numpy()
            k = int(y.sum())
            txt += ["", f"## {task.capitalize()}s: {k} of {len(p):,}", ""]
            if k < args.min_pos or len(p) - k < args.min_pos:
                txt.append(
                    f"Not evaluated: fewer than {args.min_pos} edges in one class. Descriptive only."
                )
            else:
                txt += ["| method | AUROC (95% CI) |", "|---|---|"]
                v = {}
                for m, (col, sign) in METHODS.items():
                    sg = sign * (-1 if task == "upgrade" and not col.startswith("oof::") else 1)
                    v[m] = (sg * p[col]).to_numpy(float)
                    a, lo, hi = bootstrap_ci(y, v[m], auroc, args.n_boot, args.seed)
                    rows.append(dict(area=area, root=root, task=task, n=len(p), positives=k, method=m, auroc=a, lo=lo, hi=hi))  # fmt: skip
                    txt.append(f"| {m} | {a:.3f} ({lo:.3f} to {hi:.3f}) |")
                for x, z in PAIRS:
                    dl, lo, hi, _ = paired_bootstrap_delta(y, v[x], v[z], auroc, args.n_boot, args.seed)  # fmt: skip
                    rows.append(dict(area=area, root=root, task=task, n=len(p), positives=k, method=f"delta: {x} to + R-GCN", auroc=dl, lo=lo, hi=hi))  # fmt: skip
                    txt.append(f"\n{x}, adding the R-GCN: {dl:+.3f} ({lo:+.3f} to {hi:+.3f}).")
            r = p[p["label"] == pos]
            caught, fp = int((r["gnn_verdict"] == task).sum()), int(((p["label"] != pos) & (p["gnn_verdict"] == task)).sum())  # fmt: skip
            txt.append(f"\nGNN-only rule: caught {caught} of {k}, with {fp} false alarms among {len(p) - k:,} stable edges; {int((p['gnn_verdict'] == 'needs_review').sum()):,} sent to review.")  # fmt: skip
            if k:
                g = r["gene_symbol"].value_counts().head(5)
                txt.append("\nGenes with most: " + ", ".join(f"{a} ({b})" for a, b in g.items()) + ".")  # fmt: skip
                if task == "downgrade":
                    lc = r["latest_clnsig_class"].value_counts()
                    txt.append(f"2026 class of downgraded edges: {int(lc.get('CONFLICT', 0))} conflicting, {int(lc.get('VUS', 0))} VUS, {int(lc.get('BLB', 0))} benign.")  # fmt: skip
        if args.agent:
            ag = run_agent(e, args.agent, args.seed)
            ag.to_csv(out / "agent_verdicts.csv", index=False)
            ok, keep = int((ag.verdict == ag.truth).sum()), int((ag.truth == "keep").sum())
            txt += ["", "## Audit agent", "", f"{ok} of {len(ag)} correct; always answering keep would get {keep}."]  # fmt: skip
        (out / "report.md").write_text("\n".join(txt) + "\n")
        pd.DataFrame(rows).to_csv(out / "metrics.csv", index=False)
        allrows += rows
        print("\n".join(txt), "\n")
    if full:
        pd.DataFrame(allrows).to_csv(base / "summary.csv", index=False)


if __name__ == "__main__":
    main()
