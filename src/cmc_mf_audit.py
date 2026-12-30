"""Paired diagnostics for the CMC global and escaper mass functions."""
from collections import defaultdict

import numpy as np
import pandas as pd

from cmc_binary_index import check_index, singles
from cmc_transfer import fit_pair, nearest


def singles_esc(esc, binaries):
    """Subtract the ordered binary subsequence, respecting repeated times, masses and energies."""
    if np.any(np.diff(esc[:, 0]) < 0) or np.any(np.diff(binaries[:, 0]) < 0):
        raise ValueError("Unordered escape events")
    starts = np.searchsorted(esc[:, 0], binaries[:, 0])
    keep = np.ones(len(esc), dtype=bool)
    previous = -1
    for start, (t, mass, energy) in zip(starts, binaries, strict=True):
        j = max(previous + 1, start)
        while j < len(esc) and esc[j, 0] == t:
            if esc[j, 1] == mass and esc[j, 2] == energy:
                keep[j] = False
                previous = j
                break
            j += 1
        else:
            raise ValueError("Binary escape event absent from cache")
    return esc[keep]


def paired_rows(path, binary_path, candidates, versions):
    """Leave all matching decisions and epochs unchanged when changing the MF."""
    rows = []
    by_epoch = defaultdict(list)
    for r in candidates:
        if r["version"] == "registry" and r["age_ok"]:
            by_epoch[r["snapshot"]].append(r)
    with np.load(path, allow_pickle=False) as f, np.load(binary_path, allow_pickle=False) as b:
        check_index(f, b)
        events = f["esc"]
        lone = singles_esc(events, b["esc"])
        names, times = list(f["names"]), f["times"]
        for snapshot, group in by_epoch.items():
            i = names.index(snapshot)
            ms = f[f"ms{i}"]
            lone_ms = singles(ms, b[f"ms{i}"])
            for r in group:
                if r["age"] != times[i] or r["sha"] != str(f["sha"]):
                    raise ValueError("Snapshot identity mismatch")
                key = {k: r[k] for k in ("cluster", "model", "snapshot", "age", "sha",
                                          "mass", "rh", "rg", "z",
                                          "distance", "structure_ok", "time_supported")}
                for ref in versions[r["cluster"]]:
                    lo, hi = ref["lo"], ref["hi"]
                    item = dict(key, source=ref["mf_source"], lo=lo, hi=hi,
                                alpha_obs=ref["alpha_obs"], alpha_err=ref["alpha_err"],
                                ms_end=ref.get("ms_end"), approved_for_mlr=False,
                                hi_above_iso_ms=hi > ref["ms_end"] if "ms_end" in ref else None)
                    for mode, members, esc in (("components", ms, events), ("singles", lone_ms, lone)):
                        try:
                            fit = fit_pair(members, times[i], esc, lo, hi)[0]
                        except ValueError as exc:
                            if mode == "components" and ref["version"] == "registry":
                                raise
                            rows.append(dict(item, binary_policy=mode, rejection=str(exc)))
                            continue
                        if mode == "components" and ref["version"] == "registry":
                            if any(r[k] != fit[k] for k in fit):
                                raise ValueError("Registry fit changed in paired analysis")
                        rows.append(dict(item, **fit, binary_policy=mode, rejection="",
                                         alpha_gap=fit["alpha_gc"]-ref["alpha_obs"]))
    return rows


def summarize_pairs(rows, versions):
    """One structure-matched epoch per model, fixed before comparing any fitted slopes."""
    data = pd.DataFrame(rows)
    if data.empty or data.duplicated(["cluster", "model", "snapshot", "source", "binary_policy"]).any():
        raise ValueError("Missing or duplicated paired MF data")
    data["selected"] = False
    summary = []
    for name, (target, paper) in versions.items():
        group = data.loc[data.cluster == name]
        base = group[(group.source == target["mf_source"]) & (group.binary_policy == "components")]
        pool = base[base.structure_ok].to_dict("records")
        chosen = nearest(target, pool, k=len(pool))
        ref = dict(cluster=name, differences=target["mf_differences"], age_epochs=len(base),
                   structural_epochs=len(pool), models=len(chosen),
                   ids=",".join(str(r["model"]) for r in chosen), approved_for_mlr=False)
        for row in chosen:
            data.loc[(data.cluster == name) & (data.model == row["model"]) &
                     (data.snapshot == row["snapshot"]), "selected"] = True
        for label, obs in (("catalog", target), ("b1", paper)):
            for k in ("lo", "hi", "alpha_obs", "alpha_err"):
                ref[f"{label}_{k}"] = obs[k]
            sub = data[(data.cluster == name) & (data.source == obs["mf_source"]) & data.selected]
            for mode in ("components", "singles"):
                matched = sub[sub.binary_policy == mode]
                if len(matched) != len(chosen):
                    raise ValueError("Unpaired MF samples")
                if not chosen or matched.rejection.ne("").any():
                    continue
                prefix = f"{label}_{mode}_"
                ref[prefix+"delta_median"] = matched.delta.median()
                ref[prefix+"min_abs_gap"] = matched.alpha_gap.abs().min()
                ref[prefix+"bracket"] = matched.alpha_gap.min() <= 0 <= matched.alpha_gap.max()
            if chosen and sub.rejection.eq("").all():
                d = sub.pivot(index="model", columns="binary_policy", values="delta")
                ref[label+"_max_abs_shift"] = (d.singles-d.components).abs().max()
        summary.append(ref)
    return pd.DataFrame(summary), data
