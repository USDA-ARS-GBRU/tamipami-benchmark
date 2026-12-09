#!/usr/bin/env python
"""
Step 2 of the parameter grid: apply every (min_depletion, min_expected, q) to the cached tables, summarize by family, run
the leave-one-family-out analysis, and write the tables, figure and report in parameter_grid/results/.

    python parameter_grid/02_grid_and_report.py      # after 01_cache_and_check.py
"""
import itertools
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from grid_lib import (CACHE, DEFAULT, FAMILIES, MIN_DEPLETION, MIN_EXPECTED, OUT, Q, REPO, cap_mask, load_tables,  # noqa: E402
                      select)

sys.path.insert(0, str(REPO))
from provenance import record, tamipami_info  # noqa: E402

PARAMS = ["min_depletion", "min_expected", "q"]
GRID = list(itertools.product(MIN_DEPLETION, MIN_EXPECTED, Q))


def run_grid():
    meta = pd.read_csv(CACHE / "datasets.csv", keep_default_na=False)
    tables = load_tables()
    caps = {i: cap_mask(tables[i], k) for i, k in zip(meta.id, meta.k)}
    parsed = [(m, set(m.truth.split("|")) - {""}, set(m.truth_canonical.split("|")) - {""}) for m in meta.itertuples()]
    rows = []
    for g, (d, e, q) in enumerate(GRID, 1):
        for m, truth, canon in parsed:
            t = tables[m.id]
            chosen = set(t["kmers"].to_numpy()[select(t, caps[m.id], d, e, q)])
            n = len(chosen)
            negative = m.family == "null" or m.group == "no_signal"
            rows.append((d, e, q, m.family, m.group, m.dataset, m.k, bool(m.primary), n,
                         len(chosen & truth) / len(truth) if truth else np.nan,
                         len(chosen & canon) / len(canon) if canon else np.nan,
                         len(chosen & truth) / n if m.family == "htpamda" and n else np.nan,
                         n == 0, n if negative else np.nan, float(n > 0) if negative else np.nan))
        print(f"grid point {g}/{len(GRID)}", end="\r", flush=True)
    r = pd.DataFrame(rows, columns=PARAMS + ["family", "group", "dataset", "k", "primary", "n_selected", "recall",
                                             "recall_canonical", "precision", "empty", "false_calls", "any_false_call"])
    # one row per dataset and k; the simulated replicates are aggregated (n_selected and empty are then means)
    g = r.groupby(PARAMS + ["family", "group", "dataset", "k", "primary"], sort=False)
    tidy = g.agg(n_runs=("n_selected", "size"), n_selected=("n_selected", "mean"), recall=("recall", "mean"),
                 recall_canonical=("recall_canonical", "mean"), precision=("precision", "mean"), empty=("empty", "mean"),
                 false_calls=("false_calls", lambda x: x.sum(min_count=1)),
                 frac_runs_any_call=("any_false_call", "mean")).reset_index()
    tidy.insert(3, "is_default", [tuple(x) == DEFAULT for x in tidy[PARAMS].to_numpy()])
    tidy.to_csv(OUT / "grid_results.csv", index=False)
    return tidy


def negatives(x, prefix):
    runs = int(x.n_runs.sum())
    with_call = int(round((x.frac_runs_any_call * x.n_runs).sum()))
    return {f"{prefix}_false_calls": int(x.false_calls.sum()), f"{prefix}_runs_with_call": with_call,
            f"{prefix}_runs": runs, f"{prefix}_false_call_rate": with_call / runs}


def family_summary(tidy):
    rows = []
    for p, g in tidy.groupby(PARAMS, sort=False):
        own, htp = g[g.family == "own"], g[g.family == "htpamda"]
        za = g[(g.family == "zhang") & (g.group == "active") & g.primary]
        row = dict(zip(PARAMS, p), is_default=p == DEFAULT,
                   own_recall=own.recall.mean(), own_recall_ascas12a_tttv_only=own.recall_canonical.mean(),
                   own_empty=int(own["empty"].sum()),
                   htpamda_recall=htp.recall.mean(), htpamda_precision=htp.precision.mean(),
                   htpamda_min_precision=htp.precision.min(), htpamda_empty=int(htp["empty"].sum()),
                   zhang_recall=za.recall.mean(), zhang_detected=int((za.recall > 0).sum()), zhang_active=len(za))
        row.update(negatives(g[g.group == "no_signal"], "nosignal"))
        row.update(negatives(g[g.family == "null"], "null"))
        for grp in ("null_real", "sim_amatnpb_depth", "sim_low_depth"):
            row[f"{grp}_false_calls"] = int(g[g.group == grp].false_calls.sum())
        row["zero_false_calls"] = row["nosignal_false_calls"] == 0 and row["null_false_calls"] == 0
        row["mean_recall"] = pd.concat([own, htp, za]).recall.mean()  # over all truth sets
        row["mean_recall_family_weighted"] = np.mean([row["own_recall"], row["htpamda_recall"], row["zhang_recall"]])
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "family_summary.csv", index=False)
    return s


def distance_to_default(p):
    """L1 distance on rank-scaled parameters (each parameter's grid values scaled to 0..1 by rank)."""
    return sum(abs(v.index(x) - v.index(d)) / (len(v) - 1) for v, x, d in zip((MIN_DEPLETION, MIN_EXPECTED, Q), p, DEFAULT))


def choose(tidy, summary, train, weighting="per_truth_set"):
    """The pre-fixed rule: zero false calls in the training families' null / no-signal data, then the highest mean recall
    over their truth sets; ties to the point closest to the defaults, then the more conservative one."""
    truth = tidy[tidy.family.isin(train) & tidy.primary & tidy.recall.notna()]
    if weighting == "per_truth_set":
        recall = truth.groupby(PARAMS).recall.mean()
    else:
        recall = truth.groupby(PARAMS + ["family"]).recall.mean().groupby(PARAMS).mean()
    s = summary.set_index(PARAMS)
    ok = pd.Series(True, index=s.index)
    if "zhang" in train:
        ok &= s.nosignal_false_calls == 0
    if "null" in train:
        ok &= s.null_false_calls == 0
    eligible = recall.reindex(s.index)[ok].round(12)
    if eligible.empty:
        return None, 0, 0, np.nan
    best = eligible[eligible == eligible.max()]
    ranked = sorted(best.index, key=lambda p: (round(distance_to_default(p), 12), -p[0], -p[1], p[2]))
    return ranked[0], int(ok.sum()), len(best), float(eligible.max())


def held_out(tidy, summary):
    s = summary.set_index(PARAMS)
    keep = {"own": ["own_recall", "own_recall_ascas12a_tttv_only", "own_empty"],
            "htpamda": ["htpamda_recall", "htpamda_precision", "htpamda_empty"],
            "zhang": ["zhang_recall", "zhang_detected", "nosignal_false_calls", "nosignal_runs_with_call", "nosignal_runs"],
            "null": ["null_false_calls", "null_runs_with_call", "null_runs", "null_real_false_calls",
                     "sim_amatnpb_depth_false_calls", "sim_low_depth_false_calls"]}
    rows = []
    for weighting in ("per_truth_set", "family_weighted"):
        for out in FAMILIES:
            train = [f for f in FAMILIES if f != out]
            p, n_eligible, n_tied, train_recall = choose(tidy, summary, train, weighting)
            for label, point in (("chosen", p), ("default", DEFAULT)):
                row = dict(recall_weighting=weighting, held_out=out, parameters=label, n_eligible=n_eligible,
                           n_tied_at_best=n_tied)
                if point is not None:
                    train_mean = tidy[tidy.family.isin(train) & tidy.primary & tidy.recall.notna()
                                      & np.logical_and.reduce([tidy[c] == v for c, v in zip(PARAMS, point)])]
                    means = train_mean.groupby("family").recall.mean()
                    row.update(zip(PARAMS, point))
                    row["train_mean_recall"] = train_mean.recall.mean() if weighting == "per_truth_set" else means.mean()
                    row["train_zero_false_calls"] = bool(
                        ("zhang" not in train or s.loc[point].nosignal_false_calls == 0)
                        and ("null" not in train or s.loc[point].null_false_calls == 0))
                    row.update({c: s.loc[point][c] for c in keep[out]})
                rows.append(row)
    h = pd.DataFrame(rows)
    h.to_csv(OUT / "held_out.csv", index=False)
    return h


TABLE_COLS = PARAMS + ["own_recall", "htpamda_recall", "htpamda_precision", "zhang_detected", "nosignal_false_calls",
                       "nosignal_runs_with_call", "null_false_calls", "null_runs_with_call", "mean_recall", "zero_false_calls"]


def summary_table(tidy, summary):
    """Supplementary Table S7: defaults, one parameter changed at a time, best and worst points, and the range."""
    s = summary.set_index(PARAMS, drop=False)
    rows = [("default", s.loc[DEFAULT])]
    for j, (name, values) in enumerate(zip(PARAMS, (MIN_DEPLETION, MIN_EXPECTED, Q))):
        for v in values:
            if v != DEFAULT[j]:
                p = tuple(v if i == j else DEFAULT[i] for i in range(3))
                rows.append((f"only {name} changed", s.loc[p]))
    best = choose(tidy, summary, list(FAMILIES))[0]
    if best is not None:
        rows.append(("best: rule applied to all four families", s.loc[best]))
    rows.append(("worst: lowest mean recall", summary.sort_values("mean_recall", kind="stable").iloc[0]))
    rows.append(("worst: most false calls", summary.assign(t=summary.nosignal_false_calls + summary.null_false_calls)
                 .sort_values("t", ascending=False, kind="stable").iloc[0]))
    out = [{"row": label, **{c: r[c] for c in TABLE_COLS}} for label, r in rows]
    for label, f in (("minimum over all 75 grid points", "min"), ("maximum over all 75 grid points", "max")):
        out.append({"row": label, **{c: getattr(summary[c], f)() for c in TABLE_COLS[3:-1]}})
    pd.DataFrame(out).to_csv(OUT / "summary_table.csv", index=False)


def figure(summary):
    panels = [("mean_recall", "Mean recall (44 truth sets)", "Blues", 1.0),
              ("nosignal_false_call_rate", "False-call rate, no-signal runs", "Oranges", None),
              ("null_false_call_rate", "False-call rate, null controls", "Oranges", None)]
    qs = (0.05, 0.01, 0.10)
    fig, axes = plt.subplots(len(qs), len(panels), figsize=(12, 10.5), constrained_layout=True)
    for j, (col, title, cmap, vmax) in enumerate(panels):
        top = vmax or max(summary[col].max(), 0.01)  # one color scale per column
        for i, q in enumerate(qs):
            ax = axes[i, j]
            m = summary[summary.q == q].pivot(index="min_depletion", columns="min_expected", values=col)
            im = ax.imshow(m.to_numpy(), cmap=cmap, vmin=0, vmax=top, origin="lower", aspect="auto")
            for (a, b), v in np.ndenumerate(m.to_numpy()):
                label = f"{v:.2f}" if vmax else ("0" if v == 0 else "<0.1%" if v < 0.001 else f"{100 * v:.1f}%")
                ax.text(b, a, label, ha="center", va="center", fontsize=8, color="white" if v > 0.6 * top else "black")
            if q == DEFAULT[2]:
                ax.add_patch(Rectangle((MIN_EXPECTED.index(DEFAULT[1]) - 0.5, MIN_DEPLETION.index(DEFAULT[0]) - 0.5), 1, 1,
                                       fill=False, ec="black", lw=2.5))
            ax.set_xticks(range(len(m.columns)), m.columns)
            ax.set_yticks(range(len(m.index)), [f"{v:.2f}" for v in m.index])
            ax.set_title(f"{title}\nq = {q:.2f}" + (" (default)" if q == DEFAULT[2] else ""), fontsize=9)
            if i == len(qs) - 1:
                ax.set_xlabel("min_expected (reads)")
            if j == 0:
                ax.set_ylabel("min_depletion")
        fig.colorbar(im, ax=axes[:, j], shrink=0.5, location="bottom")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"parameter_grid_heatmaps.{ext}", dpi=200)
    plt.close(fig)


def git(*args):
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True).stdout.strip()


def report(summary, held):
    d = summary[summary.is_default].iloc[0]
    n = len(summary)
    tp = tamipami_info()
    zhang = summary.zhang_detected == 28
    prec = summary.htpamda_precision >= 0.9
    L = ["Parameter grid and leave-one-family-out analysis (Supplementary Table S7)", "",
         "The default parameters were chosen during development on these datasets. This is a robustness and sensitivity",
         "analysis, not an independent test.", "",
         f"tamipami {tp['version']} ({tp['source']}), commit {tp['commit']}",
         f"tamipami-benchmark HEAD {git('rev-parse', 'HEAD')}"
         + (" plus uncommitted changes (including these scripts)" if git("status", "--porcelain") else ""),
         "", f"Grid: {n} points; min_depletion {MIN_DEPLETION}, min_expected {MIN_EXPECTED}, q {Q}; 50% cap kept.", "",
         "== Defaults (0.10, 50, 0.05) ==",
         f"Zhang published TAM called: {d.zhang_detected}/28",
         f"HT-PAMDA mean precision {d.htpamda_precision:.3f} (lowest dataset {d.htpamda_min_precision:.3f}), recall {d.htpamda_recall:.3f}",
         f"Own enzymes mean recall {d.own_recall:.3f}",
         f"No-signal: {d.nosignal_false_calls} calls in {d.nosignal_runs_with_call}/{d.nosignal_runs} run-by-k tests",
         f"Null controls: {d.null_false_calls} calls in {d.null_runs_with_call}/{d.null_runs} tests (real pairs "
         f"{d.null_real_false_calls}, simulated AmaTnpB depth {d.sim_amatnpb_depth_false_calls}, simulated low depth "
         f"{d.sim_low_depth_false_calls})",
         f"Zero false calls in all null and no-signal data: {'yes' if d.zero_false_calls else 'NO'}", "",
         f"== Grid points (of {n}) matching the defaults ==",
         f"Zhang 28/28: {int(zhang.sum())}",
         f"HT-PAMDA mean precision >= 0.9: {int(prec.sum())}",
         f"Zero calls in null controls: {int((summary.null_false_calls == 0).sum())}",
         f"All three (Zhang 28/28, precision >= 0.9, zero null-control calls): {int((zhang & prec & (summary.null_false_calls == 0)).sum())}",
         f"Zhang 28/28, precision >= 0.9, null-control calls <= default ({d.null_false_calls}): "
         f"{int((zhang & prec & (summary.null_false_calls <= d.null_false_calls)).sum())}",
         f"As the previous line, and no-signal calls <= default ({d.nosignal_false_calls}): "
         f"{int((zhang & prec & (summary.null_false_calls <= d.null_false_calls) & (summary.nosignal_false_calls <= d.nosignal_false_calls)).sum())}",
         f"Zhang 28/28, precision >= 0.9, zero null AND zero no-signal calls: {int((zhang & prec & summary.zero_false_calls).sum())}",
         f"Grid points with zero null and no-signal calls, any recall: {int(summary.zero_false_calls.sum())}", "",
         "== Range over the whole grid =="]
    for c in ("mean_recall", "own_recall", "htpamda_recall", "htpamda_precision", "zhang_recall", "zhang_detected",
              "nosignal_false_calls", "null_false_calls"):
        L.append(f"{c}: {summary[c].min():.4g} to {summary[c].max():.4g} (default {d[c]:.4g})")
    cols = ["mean_recall", "own_recall", "htpamda_recall", "htpamda_precision", "zhang_detected", "nosignal_false_calls",
            "null_false_calls"]
    for name in PARAMS:
        others = [p for p in PARAMS if p != name]
        base = np.logical_and.reduce([summary[p] == DEFAULT[PARAMS.index(p)] for p in others])
        L += ["", f"== {name}: others at default ==", summary[base][[name] + cols].to_string(index=False, float_format="%.3f"),
              f"-- {name}: mean over all settings of the other two --",
              summary.groupby(name)[cols].mean().reset_index().to_string(index=False, float_format="%.3f")]
    def at(**change):
        point = dict(zip(PARAMS, DEFAULT), **change)
        return summary[np.logical_and.reduce([summary[k] == v for k, v in point.items()])].iloc[0]

    L += ["", "== Direction in which each parameter fails (others at default) =="]
    for name, values, note in (("min_depletion", MIN_DEPLETION, "low: false calls; high: lost recall"),
                               ("min_expected", MIN_EXPECTED, "low: false calls; high: lost recall (no effect on HT-PAMDA)"),
                               ("q", Q, "low: slightly lower recall; high: more false calls (smallest effect of the three)")):
        L.append(f"{name} ({note})")
        for v in (values[0], DEFAULT[PARAMS.index(name)], values[-1]):
            r = at(**{name: v})
            L.append(f"  {v:g}: mean recall {r.mean_recall:.3f}, Zhang {r.zhang_detected}/28, no-signal calls "
                     f"{r.nosignal_false_calls}, null calls {r.null_false_calls}")
    L += ["", "== Leave one family out ==",
          "Rule (fixed before the grid was run): zero false calls in the null / no-signal data of the other three families,",
          "then highest mean recall over their truth sets; ties to the smallest L1 distance from the defaults on rank-scaled",
          "parameters, then the more conservative point. family_weighted averages the family means instead (sensitivity)."]
    for (w, out), g in held.groupby(["recall_weighting", "held_out"], sort=False):
        L.append(f"\n[{w}] held out: {out} (eligible points {g.n_eligible.iloc[0]}, tied at best {g.n_tied_at_best.iloc[0]})")
        for r in g.to_dict("records"):
            vals = ", ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()
                             if k not in ("recall_weighting", "held_out", "parameters", "n_eligible", "n_tied_at_best")
                             and not (isinstance(v, float) and np.isnan(v)))
            L.append(f"  {r['parameters']}: {vals or 'no eligible grid point'}")
    (OUT / "report.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    tidy = run_grid()
    summary = family_summary(tidy)
    held = held_out(tidy, summary)
    summary_table(tidy, summary)
    figure(summary)
    report(summary, held)
    record(OUT, __file__)


if __name__ == "__main__":
    main()
