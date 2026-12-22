#!/usr/bin/env python
"""
Step 1 of the parameter grid: run TAMIPAMI's sampler once per dataset (package seed), cache the k-mer tables, and check
that the grid's selection function reproduces the package's own selection. Exits with an error if any check fails.

Inputs are the committed counts of the existing analyses; no FASTQ is read.

    python parameter_grid/01_cache_and_check.py [--jobs 8]
"""
import argparse
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from tamipami.pam import pamSeqExp

from grid_lib import CACHE, COLS, DEFAULT, MIN_DEPLETION, MIN_EXPECTED, OUT, REPO, cap_mask, load_tables, save_tables, select

for d in ("", "downsampling", "null_control", "xiang_tnpb", "htpamda/tamipami_comparison"):
    sys.path.insert(0, str(REPO / d))
from provenance import record  # noqa: E402
import kt_lib  # noqa: E402
from run_downsampling import TRUTH_MOTIFS, motif_kmers  # noqa: E402
from run_null_control import EXCLUDED_CONTROLS, SCENARIOS, SEED as SIM_SEED, kmers  # noqa: E402
from run_zhang_tamipami import CONTROL_RUN, load_runs, truth_kmers_at  # noqa: E402

SIM_REPS = 500
SIM_USED = {SCENARIOS[0][0]: "sim_amatnpb_depth", SCENARIOS[2][0]: "sim_low_depth"}


def job(family, group, dataset, ctl, exp, position, k, truth=(), canon=(), primary=True, run=""):
    return dict(family=family, group=group, dataset=dataset, k=k, run=run, truth="|".join(sorted(truth)),
                truth_canonical="|".join(sorted(canon)), primary=primary), (ctl, exp, position)


def own_jobs():
    data = json.loads((REPO / "downsampling/results/counts_5mer.json").read_text())
    for key in sorted(data, key=int):
        e = data[key]
        name = e["enzyme"].replace("SpyCas9", "SpCas9")
        if name == "SpCas9":
            name = f"SpCas9 exp {key}"
            assert e["files"][0] == "LibraryRTW554_R1_001.fastq.gz"  # control 1
        motifs = TRUTH_MOTIFS.get(e["enzyme"], [e["motif"]])
        yield job("own", "active", name, e["control"], e["experiment"], e["orientation"], len(e["motif"]),
                  set().union(*map(motif_kmers, motifs)), motif_kmers(e["motif"]), run=key)


def htpamda_jobs():
    counts = kt_lib.load_counts()
    rates = kt_lib.RATES["original"]
    for enzyme, (sample, _) in kt_lib.ENZYMES.items():
        hts = kt_lib.ht_scores(rates, sample)
        cut = kt_lib.cut_set(hts, "original", kt_lib.ht_floor(rates))
        for s in kt_lib.SECONDS:
            ctl = kt_lib.pooled_counts(counts, "control", kt_lib.LANES)
            exp = kt_lib.pooled_counts(counts, kt_lib.sample_key(enzyme, s), kt_lib.LANES)
            yield job("htpamda", "active", f"{enzyme} {s}s", ctl, exp, kt_lib.ORIENTATION, 4, set(hts.index[cut]), run=f"{enzyme}_{s}")


def zhang_jobs():
    z = REPO / "xiang_tnpb"
    runs = load_runs(z / "runs.tsv", z / "truth_tams.tsv")
    load = lambda r: json.loads((z / "results/counts" / f"{r}.json").read_text())["counts"]
    ctl = load(CONTROL_RUN)
    for r in runs[runs.group.isin(["active_28", "no_signal_36"])].itertuples():
        exp = load(r.run)
        for k in (3, 4, 5):
            if r.group == "active_28":
                yield job("zhang", "active", r.enzyme, ctl, exp, "5prime", k, truth_kmers_at(r.truth_tam, k, kmers(k)),
                          primary=k == len(r.truth_tam), run=r.run)
            else:
                yield job("zhang", "no_signal", r.enzyme, ctl, exp, "5prime", k, run=r.run)


def null_jobs():
    lab = json.loads((REPO / "null_control/results/lab_control_5mer.json").read_text())
    keys = [x for x in lab if lab[x]["library"] == "RTW574" and x not in EXCLUDED_CONTROLS]
    for a, b in itertools.permutations(keys, 2):
        for k in (3, 4, 5):
            yield job("null", "null_real", f"{a} (control) vs {b} (cut)", lab[a]["counts"], lab[b]["counts"],
                      lab[a]["orientation"], k, run=f"{a} (control) vs {b} (cut)")
    # simulated nulls: the same random stream as null_control/run_null_control.py (the unused middle scenario is drawn too)
    names5 = kmers(5)
    comp = sum(np.array([lab[x]["counts"][m] for m in names5], float) for x in lab if lab[x]["library"] == "RTW574")
    p5 = (comp + 0.5) / (comp + 0.5).sum()
    rng = np.random.default_rng(SIM_SEED)
    for sname, nc, ne in SCENARIOS:
        for r in range(SIM_REPS):
            ctl = dict(zip(names5, rng.multinomial(nc, p5)))
            exp = dict(zip(names5, rng.multinomial(ne, p5)))
            if sname in SIM_USED:
                for k in (3, 4, 5):
                    yield job("null", SIM_USED[sname], SIM_USED[sname], ctl, exp, "5prime", k, run=f"rep{r}")


def tables_for(args):
    """One sampler run (all k) on one count pair; returns {id: table} with the package's own default selection."""
    (ctl, exp, position), wanted = args
    obj = pamSeqExp(ctl=ctl, exp=exp, position=position)
    out = []
    for i, k in wanted:
        t = obj.multikmerdict[k]
        s = t[["kmers", *COLS]].copy()
        s["package_default"] = obj.selected_mask(k)
        # non-default parameters through the package method (it has no q argument), for the reproduction check
        extra = {(d, e): np.asarray(obj.selected_mask(k, min_depletion=d, min_expected=e), bool)
                 for d, e in itertools.product(MIN_DEPLETION, MIN_EXPECTED)} if i in CHECK_IDS else None
        out.append((i, s.reset_index(drop=True), extra))
    return out


CHECK_IDS = frozenset()


def init(ids):
    global CHECK_IDS
    CHECK_IDS = ids


def committed_checks(meta, n_default, selected):
    """Compare the default selection with the committed results of the existing analyses."""
    rows = []

    def add(name, expected, got):
        rows.append(dict(source=name, n_compared=len(expected), n_mismatch=int(sum(a != b for a, b in zip(expected, got)))))

    m = meta.assign(n=meta.id.map(n_default))
    zs = pd.read_csv(REPO / "xiang_tnpb/results/summary.csv")
    j = m[m.family == "zhang"].merge(zs[["run", "k", "n_selected"]], on=["run", "k"])
    add("xiang_tnpb/results/summary.csv", list(j.n_selected), list(j.n))
    sr = pd.read_csv(REPO / "htpamda/tamipami_comparison/results/set_recovery.csv").query("reference == 'original'")
    sr = sr.assign(run=sr.enzyme + "_" + sr.timepoint_s.astype(str))
    j = m[m.family == "htpamda"].merge(sr[["run", "n_selected"]], on="run")
    add("htpamda set_recovery.csv (original)", list(j.n_selected), list(j.n))
    dr = pd.read_csv(REPO / "downsampling/results/downsampling_runs.csv", dtype={"experiment": str}).query("fraction == 1.0")
    dr = dr.drop_duplicates("experiment").set_index("experiment")
    own = m[m.family == "own"]
    add("downsampling_runs.csv (full depth, selected k-mers)", [str(dr.selected_default[r]).replace("nan", "") for r in own.run],
        [selected[i] for i in own.id])
    nr = pd.read_csv(REPO / "null_control/results/null_real_lab_controls.csv")
    j = m[m.group == "null_real"].merge(nr[["run", "k", "n_selected"]], on=["run", "k"])
    add("null_real_lab_controls.csv", list(j.n_selected), list(j.n))
    ns = pd.read_csv(REPO / "null_control/results/null_simulated_runs.csv")
    ns = ns[ns.scenario.isin(SIM_USED)].assign(group=lambda d: d.scenario.map(SIM_USED))
    j = m[m.group.isin(SIM_USED.values())].merge(ns[["group", "run", "k", "n_selected"]], on=["group", "run", "k"])
    add("null_simulated_runs.csv", list(j.n_selected), list(j.n))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)

    metas, groups = [], {}  # one sampler run per count pair
    for i, (meta, counts) in enumerate(itertools.chain(own_jobs(), htpamda_jobs(), zhang_jobs(), null_jobs())):
        metas.append({"id": i, **meta})
        key = (meta["family"], meta["group"], meta["dataset"], meta["run"])
        groups.setdefault(key, (counts, []))[1].append((i, meta["k"]))
    meta = pd.DataFrame(metas)
    meta.to_csv(CACHE / "datasets.csv", index=False)
    # datasets for the non-default reproduction check: all own and HT-PAMDA, every 8th Zhang, the real nulls
    check_ids = frozenset(meta.id[meta.family.isin(["own", "htpamda"]) | (meta.group == "null_real")]) | frozenset(
        meta.id[meta.family == "zhang"][::8])
    print(f"{len(meta)} datasets (dataset x k), {len(groups)} sampler runs", flush=True)
    with ProcessPoolExecutor(args.jobs, initializer=init, initargs=(check_ids,)) as pool:
        results = [x for res in pool.map(tables_for, groups.values(), chunksize=4) for x in res]

    family = dict(zip(meta.id, meta.group.where(meta.family == "null", meta.family)))
    for name in sorted(set(family.values())):
        save_tables(CACHE / f"{name}.npz", [(i, t) for i, t, _ in results if family[i] == name])
    (CACHE / ".gitignore").write_text("# large (about 1,000 simulated replicates); rebuilt exactly by 01_cache_and_check.py\n"
                                      "sim_*.npz\n")

    # ---- reproduction check, on tables read back from the cache --------------------------------------------------
    tables = load_tables()
    n_default, selected, bad_default, bad_grid, n_grid = {}, {}, [], [], 0
    extras = {i: e for i, _, e in results if e is not None}
    ks = dict(zip(meta.id, meta.k))
    for i, t in tables.items():
        cap = cap_mask(t, ks[i])
        mask = select(t, cap, *DEFAULT)
        n_default[i] = int(mask.sum())
        selected[i] = "|".join(sorted(t.kmers[mask]))
        if not np.array_equal(mask, t.package_default.to_numpy(bool)):
            bad_default.append(i)
        for (d, e), expected in extras.get(i, {}).items():
            n_grid += 1
            if not np.array_equal(select(t, cap, d, e, DEFAULT[2]), expected):
                bad_grid.append((i, d, e))
    committed = committed_checks(meta, n_default, selected)
    lines = [f"default parameters vs pamSeqExp.selected_mask: {len(tables)} datasets, {len(bad_default)} mismatches",
             f"min_depletion x min_expected at q = 0.05 vs pamSeqExp.selected_mask: {len(extras)} datasets, "
             f"{n_grid} comparisons, {len(bad_grid)} mismatches",
             "default selection vs committed results:", committed.to_string(index=False)]
    (OUT / "reproduction_check.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    record(OUT, __file__)
    if bad_default or bad_grid or committed.n_mismatch.sum() or (committed.n_compared == 0).any() or len(tables) != len(meta):
        sys.exit("REPRODUCTION CHECK FAILED: stop and examine reproduction_check.txt")


if __name__ == "__main__":
    main()
