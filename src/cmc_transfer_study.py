"""Two-stage CMC transfer study. Diagnostics only, never writes production priors."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cmc_calibration import radius_fit
from cmc_snapshot_cache import parser_id, parser_matches, read_json
from cmc_transfer import (WINDOW, broken_k, distance, features, fit_sample,
                          k_cut, mass_curve_k, nearest, predictions, validate)
from empirical_population import measured_constraint
from fetch_isochrone import validate_returned_model
from population_model import read_isochrone
from project_paths import ROOT, SOURCE
from provenance import sha256_file
from selection_bridge import DEFAULT_STUDY

REGISTRY = ROOT / "configs/population_registry_v1.json"
SAMPLE = ("NGC288 NGC7099 Pal5 NGC2298 NGC6397 NGC3201 NGC5904 NGC5466 "
          "NGC6144 NGC6093 NGC6171 NGC6121 NGC7078 NGC6366 NGC6304 NGC6341").split()
# VandenBerg et al. 2013, Table 2: (adopted age, fit error) in Gyr.
AGES = {"NGC288": (11.5, .38), "NGC3201": (11.5, .38), "NGC5466": (12.5, .25),
        "NGC5904": (11.5, .25), "NGC6121": (11.5, .38), "NGC6144": (12.75, .50),
        "NGC6171": (12, .75), "NGC6304": (11.25, .38), "NGC6341": (12.75, .25),
        "NGC6366": (11, .5), "NGC6397": (13, .25), "NGC7078": (12.75, .25),
        "NGC7099": (13., .25)}
# Baumgardt et al. (2023), Table B1. These are MF values only, not new age inputs.
TABLE_B1 = ROOT / "configs/cmc_mf_table_b1.csv"
MF_FIELDS = ("lo", "hi", "alpha_obs", "alpha_err")


def paper_rows():
    table = pd.read_csv(TABLE_B1).set_index("cluster", verify_integrity=True)
    if set(table.index) != set(SAMPLE):
        raise ValueError("Incomplete Table B1 sample")
    for name, row in table.iterrows():
        if (not np.isfinite(row[list(MF_FIELDS)]).all() or not 0 < row.lo < row.hi
                or row.alpha_err <= 0 or not np.isfinite(row.alpha_med)
                or (row.lo < .4) != np.isfinite(row.alpha_low)):
            raise ValueError(f"{name}: inconsistent Table B1 mass function")
    return table.to_dict("index")


def mf_versions(info, paper):
    """Keep the published mass limits, total slope and uncertainty together."""
    changes = [key for key in MF_FIELDS if info[key] != paper[key]]
    base = dict(info, mf_differences=",".join(changes), mf_source="parameter.html")
    alternate = dict(base, **{k: paper[k] for k in MF_FIELDS}, mf_source="Table B1",
                     version="B1_M4_sensitivity" if info["cluster"] == "NGC6121" else "B1_sensitivity")
    if paper["lo"] < .4 < paper["hi"]:
        broken = dict(alpha_low=paper["alpha_low"], alpha_med=paper["alpha_med"])
        alternate.update(broken)
        if not changes:
            base.update(broken)
    return base, alternate


def target_rows(survey, master, iso, responses=None):
    paper = paper_rows()
    survey_rows = pd.read_csv(survey/"CMC_29.csv").set_index("cluster", verify_integrity=True)
    reg = {i["cluster"]: i for i in read_json(REGISTRY)["clusters"]}
    obs = pd.read_csv(master).set_index("id", verify_integrity=True)
    html = survey/"parameter.html"
    for name in SAMPLE:
        row = survey_rows.loc[name]
        ref = reg[name]["global_mf"]
        constraint = measured_constraint(html, name)
        for field in ("source_sha256", "slope_mean", "slope_sigma", "measured_mass_range_msun",
                      "convention", "indirect_estimate"):
            if ref[field] != constraint[field]:
                raise ValueError(f"{name}: registry and observed MF differ: {field}")
        if not np.allclose([row.alpha_gc, row.alpha_err, row.m_min, row.m_max, row.age_Gyr],
                           [ref["slope_mean"], ref["slope_sigma"], *ref["measured_mass_range_msun"],
                            reg[name]["age"]["age_gyr"]]):
            raise ValueError(f"{name}: survey version mismatch")
        if name in AGES and AGES[name][0] != row.age_Gyr:
            raise ValueError(f"{name}: age uncertainty from a different fit")
        star = obs.loc[name]
        age = 1000*row.age_Gyr
        tol = AGES[name][1]*1000 if name in AGES else 50.
        info = features(row.mass_Msun, row.rhm_pc, row.rg_proxy_kpc, row.Z_proxy, age)
        info.update(cluster=name, age_tolerance_myr=tol, age_policy="VandenBerg2013_table2"
                    if name in AGES else "legacy_50Myr_diagnostic_only",
                    alpha_obs=row.alpha_gc, alpha_err=row.alpha_err,
                    lo=row.m_min, hi=row.m_max, version="registry",
                    iso_sha=None, response_sha=None)
        curve = None
        if responses is not None:
            path = responses/f"{name}.csv"
            p = pd.read_csv(path)
            curve = (p.mass_msun.to_numpy(), p.probability.to_numpy())
            info["response_sha"] = sha256_file(path)
        iso_path = iso/f"{name}.dat"
        if iso_path.is_file():
            meta = read_json(iso_path.with_suffix(".json"))
            info["iso_sha"] = sha256_file(iso_path)
            if meta["sha256"] != info["iso_sha"] or meta["av"] != 0:
                raise ValueError("Require unchanged unreddened PARSEC files")
            table = read_isochrone(iso_path)
            validate_returned_model(table, age*1e6, round(np.log10(row.Z_proxy/.02), 4))
            ms = table.loc[table.label == 1].groupby("Mass").Gmag.mean()
            apparent = ms + 10 + 5*np.log10(star.R_sun) + .83627*3.1*star.ebv
            info.update(ms_end=float(ms.index.max()), ms_brightest=float(apparent.min()))
            visible = np.flatnonzero(apparent.values < 20.)
            if len(visible):
                j = visible[0]
                if np.any(apparent.values[j:] >= 20.):
                    raise ValueError(f"{name}: disjoint MS, supply a response curve")
                info["g20_cut"] = float(ms.index[0] if j == 0 else
                    np.interp(20., apparent.values[j-1:j+1][::-1], ms.index[j-1:j+1][::-1]))
        base, alt = mf_versions(info, paper[name])
        yield base, curve
        if name == "NGC6121":
            yield alt, curve


def domain(target, curve):
    lo, hi = target["lo"], target["hi"]
    cuts = {"ms06": .6}
    if curve is not None:
        mass_curve_k(0, lo, hi, curve)
        cuts["response"] = None
    if "g20_cut" in target and target["g20_cut"] < min(hi, target["ms_end"]):
        cuts["g20"] = max(lo, target["g20_cut"])
    return cuts


def k_prediction(key, cut, alpha, lo, hi, target, curve):
    if key == "response":
        return mass_curve_k(alpha, lo, hi, curve)
    # No MS extrapolation beyond the target turnoff. Denominator remains the
    # mass in the declared interval, as for the held-out simulation.
    result = k_cut(alpha, lo, hi, cut)
    if key == "g20":
        result -= k_cut(alpha, lo, hi, max(cut, target["ms_end"]))
    return result


def evaluate_model(file, model, spec, targets, pin):
    records, rejected = [], []
    with np.load(file, allow_pickle=False) as f:
        sha = str(f["sha"])
        cache_parser = str(f["parser"])
        if (pin["id"] != model or pin["sha256"] != sha or int(f["model"]) != model
                or not parser_matches(cache_parser)
                or not np.isclose(float(f["rv_pc"]), spec.rv_pc, rtol=.001)):
            raise ValueError(f"{model}: wrong input provenance")
        t = f["times"]
        dyn = f["history"]
        if int(dyn[0, 1]) != int(spec.N):
            raise ValueError(f"{model}: initial N mismatch")
        # A restarted history is usable only if its final monotonic segment
        # independently brackets the WHOLE calibration window. Never sort it.
        restarts = np.flatnonzero(np.diff(dyn[:, 0]) < 0)
        if len(restarts):
            dyn = dyn[restarts[-1]+1:]
        esc = f["esc"]
        if np.any(np.diff(esc[:, 0]) < 0):
            raise ValueError(f"{model}: unordered escape history")
        snapshots = [f[f"ms{i}"] for i in range(len(t))]
        for target, curve in targets:
            lo, hi = target["lo"], target["hi"]
            cuts = domain(target, curve)
            ctx = dict(cluster=target["cluster"], version=target["version"], model=model)
            late = np.flatnonzero(t >= 10000)
            if not len(late):
                rejected.append(dict(**ctx, reason="No late snapshot"))
                continue
            gaps = abs(t-target["age"])
            selected = [i for i in late if gaps[i] <= target["age_tolerance_myr"]]
            for i in selected or [late[np.argmin(gaps[late])]]:
                try:
                    if dyn[-1, 0] < t[i] or dyn[0, 0] > t[i]-WINDOW:
                        raise ValueError("Dynamics do not bracket the window")
                    rad = radius_fit(dyn[:, 0], dyn[:, 2], dyn[:, 3], t[i], WINDOW)
                    pars = features(rad["mass_msun"], rad["half_mass_radius_pc"], spec.rg_kpc, spec.Z, t[i])
                    mf, lost = fit_sample(snapshots[:i+1], t[:i+1], esc, lo, hi)
                except ValueError as exc:
                    rejected.append(dict(**ctx, epoch=t[i], reason=str(exc)))
                    continue
                r = dict(**ctx, **pars, **mf, sha=sha, age_gap=gaps[i], age_ok=bool(selected),
                         last_segment_start=dyn[0, 0], history_restarts=len(restarts),
                         snapshot=str(f["names"][i]), distance=distance(target, pars),
                         eta=rad["radius_eta"], log_radius_rms=rad["log_radius_rms"],
                         log_mass_span=rad["log_mass_span"], alpha_gap=mf["alpha_gc"]-target["alpha_obs"],
                         filling_ratio=pars["filling"]/target["filling"],
                         dyn_age_ratio=pars["age_over_trh"]/target["age_over_trh"])
                # Sensitivity only: drop the leftmost coarse interval instead
                # of extending its population estimate several Gyr.
                r["short_window"] = None
                r["short_gamma"] = None
                if not mf["time_supported"]:
                    left = np.searchsorted(t, t[i]-WINDOW)
                    span = t[i]-t[left]
                    if i-left >= 2 and span >= 500 and max(np.diff(t[left:i+1])) <= 1000:
                        try:
                            short, _ = fit_sample(snapshots[:i+1], t[:i+1], esc, lo, hi, window=span)
                            r.update(short_window=span, short_gamma=short["gamma"])
                        except ValueError as exc:
                            r["short_rejection"] = str(exc)
                r["structure_ok"] = (r["distance"] <= 2 and .5 <= r["filling_ratio"] <= 2
                                     and .5 <= r["dyn_age_ratio"] <= 2)
                for k, cut in cuts.items():
                    if k == "response":
                        count = np.interp(lost, *curve).sum()
                    elif k == "g20":
                        count = ((lost >= cut) & (lost <= target["ms_end"])).sum()
                        r["ms_end"] = target["ms_end"]
                    else:
                        count = (lost >= cut).sum()
                    r[k+"_truth"] = float(count/lost.sum())
                records.append(r)
    return records, rejected, cache_parser


def analyze(target, curve, samples):
    ctx = dict(cluster=target["cluster"], version=target["version"])
    subset = [r for r in samples if all(r[k] == v for k, v in ctx.items())]
    age_ok = [r for r in subset if r["age_ok"]]
    fine = [r for r in age_ok if r["time_supported"]]
    viable = [r for r in fine if r["structure_ok"]]
    cuts = domain(target, curve)
    result = dict(target, n_epochs=len(age_ok), n_models=len(set(r["sha"] for r in age_ok)),
                  n_time_models=len(set(r["sha"] for r in fine)),
                  n_struct_models=len(set(r["sha"] for r in viable)), source_verified=False,
                  approved_for_mlr=False, g20_status="MS_proxy" if "g20" in cuts else
                  ("no_MS_support" if target["iso_sha"] else "no_isochrone"))
    for pool in [viable, fine, age_ok, subset]:
        if pool:
            break
    if pool:
        donors = nearest(target, pool)
        result["exploratory_ids"] = ",".join(str(d["model"]) for d in donors)
        result["nearest_D"] = donors[0]["distance"]
        result["alpha_bracketed"] = bool(viable and
            min(d["alpha_gc"] for d in viable) <= target["alpha_obs"] <= max(d["alpha_gc"] for d in viable))
        result["gamma_min"] = min(d["gamma"] for d in donors)
        result["gamma_max"] = max(d["gamma"] for d in donors)
        result["exploratory_gamma"] = predictions(donors)["exposure"]
        result["alpha_esc_scenario"] = target["alpha_obs"]+result["exploratory_gamma"]
        result["pool"] = ("structural" if viable else "time_only" if fine else
                          "sparse_time" if age_ok else "outside_age")
    cv = []
    for scope, rows in (("nearest_age_stress", subset), ("age_window", age_ok), ("time_supported", fine)):
        # Single nearest-age epoch in each model, independent of escape slope,
        # target structural similarity and all CV errors.
        single = {}
        for r in sorted(rows, key=lambda r: (r["age_gap"], r["age"])):
            single.setdefault(r["sha"], r)
        cv.extend(validate(list(single.values()), dict(ctx, scope=scope),
                           target["lo"], target["hi"], cuts, curve))
    sens = []
    result["n_cv_age_folds"] = len({v["model"] for v in cv if v["scope"] == "age_window"})
    result["n_cv_time_folds"] = len({v["model"] for v in cv if v["scope"] == "time_supported"})
    result["n_cv_stress_folds"] = len({v["model"] for v in cv if v["scope"] == "nearest_age_stress"})
    result["alpha_in_age_range"] = bool(age_ok and
        min(d["alpha_gc"] for d in age_ok) <= target["alpha_obs"] <= max(d["alpha_gc"] for d in age_ok))
    for method, delta in predictions(donors).items() if pool else []:
        a = target["alpha_obs"]+delta
        lo, hi = target["lo"], target["hi"]
        for key, cut in cuts.items():
            item = dict(ctx, method=method, diagnostic=key, delta=delta, alpha_esc=a)
            for name, dx in (("minus_sigma", -1), ("reference", 0), ("plus_sigma", 1)):
                item[name] = k_prediction(key, cut, a+dx*target["alpha_err"], lo, hi, target, curve)
            if key != "response" and "alpha_low" in target and lo < .4 < hi:
                left, right = target["alpha_low"], target["alpha_med"]
                item["broken_source"] = "Table B1"
                def broken(x):
                    return broken_k(left+delta, right+delta, lo, hi, x)
                item["broken_reference"] = broken(cut)-(broken(target["ms_end"]) if key == "g20" else 0)
            sens.append(item)
    return result, cv, sens


def summarize(cv):
    rows = []
    group = ["scope", "version", "method"]
    for keys, data in cv.groupby(group):
        for metric in ["error_alpha"]+[k for k in cv if k.endswith("_error_dex")]:
            ok = data.dropna(subset=[metric])
            if ok.empty:
                continue
            # Repeated stellar-mass ranges and target ages are not independent trials.
            # Equal weight per held-out archive, then per target within the archive.
            avg = ok.groupby("model")[metric].mean()
            mse = ok[metric].pow(2).groupby(ok.model).mean()
            rows.append(dict(zip(group, keys), metric=metric, n_models=len(avg),
                             n_clusters=ok.cluster.nunique(), n_folds=len(ok),
                             bias=avg.mean(), rmse=np.sqrt(mse.mean())))
    return pd.DataFrame(rows)


def run(a):
    targets = list(target_rows(a.survey, a.master, a.iso, a.responses))
    comparisons = []
    if a.binary_index:
        from cmc_mf_audit import paired_rows, summarize_pairs
        paper = paper_rows()
        versions = {t["cluster"]: mf_versions(t, paper[t["cluster"]])
                    for t, _ in targets if t["version"] == "registry"}
    specs = pd.read_csv(a.survey/"Kremer_A1.csv").set_index("model_id", verify_integrity=True)
    files = {int(p.stem.split("_")[1]): p for p in a.cache.glob("model_*.npz")}
    pins = {int(p.stem.split("_")[1]): read_json(p)
            for p in (a.survey/"exploratory").glob("fit_*.json")}
    if not pins or pins.keys() != files.keys() or len({p["sha256"] for p in pins.values()}) != len(pins):
        raise ValueError("Need complete, distinct archive set")
    a.out.mkdir(parents=True, exist_ok=False)
    samples, rejected, cache_parsers = [], [], {}
    for model, path in sorted(files.items()):
        good, bad, cache_parsers[model] = evaluate_model(path, model, specs.loc[model], targets, pins[model])
        if a.binary_index:
            comparisons.extend(paired_rows(path, a.binary_index/path.name, good, versions))
        samples.extend(good)
        rejected.extend(bad)
        print(f"CMC {model}: {len(good)} usable, {len(bad)} rejected", flush=True)
    results, cv, sensitivity = [], [], []
    for target, curve in targets:
        r, v, s = analyze(target, curve, samples)
        results.append(r)
        cv.extend(v)
        sensitivity.extend(s)
    scores = pd.DataFrame(cv)
    if scores.empty:
        raise ValueError("Insufficient independent archives for validation")
    summary = summarize(scores)
    main = pd.DataFrame(results)
    main = main[main.version == "registry"]
    for name, data in [("targets", main), ("candidates", samples), ("rejected", rejected),
                       ("M4_versions", [r for r in results if r["cluster"] == "NGC6121"]),
                       ("sensitivity", sensitivity), ("folds", scores), ("validation", summary)]:
        pd.DataFrame(data).to_csv(a.out/f"{name}.csv", index=False, encoding="utf-8-sig")
    inputs = [Path(__file__), SOURCE/"cmc_transfer.py", REGISTRY, TABLE_B1,
              a.master, a.survey/"parameter.html", a.survey/"Kremer_A1.csv", a.survey/"CMC_29.csv"]
    if a.binary_index:
        audit, pairs = summarize_pairs(comparisons, versions)
        audit.to_csv(a.out/"mf_summary.csv", index=False, encoding="utf-8-sig")
        pairs.to_csv(a.out/"mf_pairs.csv", index=False, encoding="utf-8-sig")
        inputs.extend([SOURCE/"cmc_binary_index.py", SOURCE/"cmc_mf_audit.py"])
        inputs.extend(a.binary_index/p.name for p in files.values())
    if set(cache_parsers.values()) != {parser_id()}:
        inputs.append(ROOT/"configs/cmc_cache_compatibility.json")
    report = dict(sample=SAMPLE, independent_models=len(files), window_myr=WINDOW,
                  mf_method="unbinned_truncated_dNdm_MS_0_1_inclusive",
                  binary_policy="components", paired_mf_audit=bool(a.binary_index),
                  observed_binary_equivalence_verified=False,
                  hashes={str(p): sha256_file(p) for p in inputs}, parser=parser_id(),
                  cache_parsers=cache_parsers,
                  archives={k: v["sha256"] for k, v in pins.items()},
                  source_verified=False, approved_for_mlr=False, full_gaia_selection_validated=False,
                  supplied_response=a.responses is not None, status="diagnostics_complete")
    (a.out/"status.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf8")
    print(summary.query("version=='registry'").to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--survey", type=Path, default=ROOT/"outputs/cmc_survey")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--binary-index", type=Path, help="Add paired catalogue/Table B1 and singles checks")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--iso", type=Path, required=True, help="Folder of per-cluster PARSEC .dat/.json")
    p.add_argument("--responses", type=Path, help="Optional per-cluster MS detection probability CSVs")
    p.add_argument("--master", type=Path, default=DEFAULT_STUDY/"catalogs/master_clusters.csv",
                   help="Cluster catalogue (defaults to the study selected by GC_TIDAL_STUDY)")
    run(p.parse_args())
