import gzip
import io
import json
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from cmc_binary_index import BinaryRows, build, singles
from cmc_mf_audit import paired_rows, singles_esc, summarize_pairs
from cmc_snapshot_cache import (convert, escapers, parser_id, parser_matches,
                                source_digest)
from cmc_transfer import (exposure_weights, features, fit_pair, fit_sample, k_cut, broken_k,
                          mass_curve_k, nearest, predictions, validate)
from cmc_transfer_study import REGISTRY, SAMPLE, analyze, mf_versions, paper_rows, summarize
from provenance import sha256_file


class CacheTests(unittest.TestCase):
    def test_repository_paths_and_compatibility(self):
        config = Path(__file__).resolve().parents[1] / "configs"
        self.assertEqual(REGISTRY, config / "population_registry_v1.json")
        clusters = json.loads(REGISTRY.read_text(encoding="utf-8-sig"))["clusters"]
        self.assertTrue(set(SAMPLE).issubset({r["cluster"] for r in clusters}))
        compat = json.loads((config / "cmc_cache_compatibility.json").read_text())
        self.assertTrue(parser_matches(parser_id()))
        for current, previous in compat.items():
            with patch("cmc_snapshot_cache.parser_id", return_value=current):
                for old in previous:
                    self.assertTrue(parser_matches(old))
            with patch("cmc_snapshot_cache.parser_id", return_value="changed"):
                for old in previous:
                    self.assertFalse(parser_matches(old))
        self.assertFalse(parser_matches("unreviewed"))

    def test_parser_source_line_endings(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "source.py"
            path.write_bytes(b"n = 1\n")
            digest = source_digest(path)
            path.write_bytes(b"n = 1\r\n")
            self.assertEqual(digest, source_digest(path))
            path.write_bytes(b"n = 2\n")
            self.assertNotEqual(digest, source_digest(path))

    def test_build_reuse_and_reject_changed_cache(self):
        header = (b"#1:t #2:m[MSUN] #3:binflag #4:m0[MSUN] #5:m1[MSUN] #6:startype "
                  b"#7:bin_startype0 #8:bin_startype1 #9:E\n")
        with TemporaryDirectory() as tmp:
            survey = Path(tmp)
            root, cache = survey / "exploratory", survey / "cache"
            root.mkdir()
            cache.mkdir()
            archive = root / "example.tar.gz"
            members = {
                "initial.conv.sh": b"timeunitsmyr=1000\nlengthunitparsec=1\nmassunitmsun=2\nmstarunitmsun=1\n",
                "initial.dyn.dat": b"# header\n#1:t #2:N #3:M #4:r_h\n8 5 2 1\n10 4 1 1\n",
                "initial.esc.dat": header + b"9 .4 0 0 0 1 na na -1\n9 .7 1 .4 .3 na 1 12 -1\n",
                "initial.snap1.dat.gz": gzip.compress(b"# t=10\n" + header +
                    b"10 .6 0 0 0 1 na na -1\n10 1 1 .4 .6 na 0 1 -1\n"),
            }
            with tarfile.open(archive, "w:gz") as tar:
                for name, data in members.items():
                    entry = tarfile.TarInfo(name)
                    entry.size = len(data)
                    tar.addfile(entry, io.BytesIO(data))
            pin = dict(id=1, path=archive.name, sha256=sha256_file(archive))
            for name in ("fit_1.json", "1.json"):
                (root / name).write_text(json.dumps(pin))
            task = (survey, cache, 1)
            self.assertIn("1 snapshots", convert(task))
            self.assertEqual(convert(task), "cached")
            dest = cache / "model_1.npz"
            index = survey/"binary"
            index.mkdir()
            self.assertIn("1 snapshots", build((survey, cache, index, 1))[1])
            self.assertEqual(build((survey, cache, index, 1))[1], "cached")
            with np.load(dest) as f, np.load(index/dest.name) as b:
                np.testing.assert_allclose(f["ms0"], [.4, .6, .6])
                np.testing.assert_allclose(b["ms0"], [.4, .6])
                np.testing.assert_allclose(singles(f["ms0"], b["ms0"]), [.6])
                np.testing.assert_allclose(b["esc"], [[9000, .4, -1]])
                np.testing.assert_allclose(singles_esc(f["esc"], b["esc"]), [[9000, .4, -1]])
                self.assertEqual(str(f["parser"]), parser_id())
            np.savez(index/dest.name, index_parser="unknown")
            with self.assertRaisesRegex(ValueError, "Binary index"):
                build((survey, cache, index, 1))
            for change in (dict(model=2), dict(parser="unknown"), dict(sha="wrong")):
                meta = dict(sha=pin["sha256"], model=1, parser=parser_id())
                np.savez(dest, **(meta | change))
                with self.assertRaisesRegex(ValueError, "Cache changed"):
                    convert(task)


class TransferTests(unittest.TestCase):
    def test_mf_versions_move_limits_and_slope_together(self):
        paper = paper_rows()
        reg = json.loads(REGISTRY.read_text(encoding="utf-8-sig"))["clusters"]
        changed = {}
        for item in reg:
            name = item["cluster"]
            if name not in SAMPLE:
                continue
            mf = item["global_mf"]
            lo, hi = mf["measured_mass_range_msun"]
            base, alt = mf_versions(dict(cluster=name, version="registry", lo=lo, hi=hi,
                                    alpha_obs=mf["slope_mean"], alpha_err=mf["slope_sigma"]), paper[name])
            if base["mf_differences"]:
                changed[name] = base["mf_differences"]
                self.assertNotIn("alpha_low", base)
            if name == "NGC6121":
                self.assertEqual((base["lo"], base["alpha_obs"]), (.44, -.33))
                self.assertEqual((alt["lo"], alt["alpha_obs"], alt["alpha_low"]), (.14, -.34, -.49))
            if name == "NGC6304":
                self.assertNotIn("alpha_low", alt)
        self.assertEqual(changed, dict(NGC288="alpha_err", NGC6397="alpha_err", NGC7099="alpha_obs",
                                      NGC6121="lo,alpha_obs", NGC6171="alpha_obs"))

    def test_binary_subtraction_requires_exact_multiplicity(self):
        a = np.array([.2, .2, .2, .3, .4, .4])
        np.testing.assert_array_equal(singles(a, [.2, .4, .2]), [.2, .3, .4])
        with self.assertRaises(ValueError):
            singles(a, [.3, .3])
        e = np.array([[1, .2, 1], [1, .4, 1], [2, .2, 1]])
        np.testing.assert_array_equal(singles_esc(e, e[1:]), e[:1])
        with self.assertRaises(ValueError):
            singles_esc(e, e[[0, 0]])
        with self.assertRaises(ValueError):
            singles_esc(e, e[[2, 0]])

    def test_archive_to_matched_mf_summary(self):
        with TemporaryDirectory() as folder:
            survey = Path(folder)
            root, cache, index = [survey/p for p in ("exploratory", "cache", "index")]
            for p in (root, cache, index):
                p.mkdir()
            archive = root/"mock.tar.gz"
            header = (b"#1:t #2:m[MSUN] #3:binflag #4:m0[MSUN] #5:m1[MSUN] #6:startype "
                      b"#7:bin_startype0 #8:bin_startype1 #9:E\n")
            single = b"9 .3 0 0 0 1 na na -1\n9 .6 0 0 0 0 na na -1\n"*40
            binary = b"9 .5 1 .2 .3 na 0 1 -1\n"*10
            files = {"initial.conv.sh": b"timeunitsmyr=1000\nlengthunitparsec=1\nmassunitmsun=2\nmstarunitmsun=1\n",
                     "initial.dyn.dat": b"# header\n#1:t #2:N #3:M #4:r_h\n8 200 2 1\n10 100 1 1\n",
                     "initial.esc.dat": header+single+binary,
                     "initial.snap2.dat.gz": gzip.compress(b"# t=10\n"+header+single+binary*2)}
            with tarfile.open(archive, "w:gz") as tar:
                for name, content in files.items():
                    entry = tarfile.TarInfo(name)
                    entry.size = len(content)
                    tar.addfile(entry, io.BytesIO(content))
            pin = dict(id=1, path=archive.name, sha256=sha256_file(archive))
            for name in ("fit_1.json", "1.json"):
                (root/name).write_text(json.dumps(pin))
            convert((survey, cache, 1))
            build((survey, cache, index, 1))
            path = cache/"model_1.npz"
            with np.load(path) as f:
                fit = fit_pair(f["ms0"], 10000, f["esc"], .2, .8)[0]
            target = dict(features(1e5, 3, 5, .002, 10000), cluster="C", version="registry", lo=.2,
                          hi=.8, alpha_obs=-.4, alpha_err=.2, mf_source="catalog", mf_differences="lo")
            versions = {"C": (target, dict(target, lo=.15, version="B1", mf_source="paper"))}
            model = dict(target, **fit, model=1, sha=pin["sha256"], snapshot="initial.snap2.dat.gz",
                         age_ok=True, structure_ok=True, distance=0., time_supported=False)
            rows = paired_rows(path, index/path.name, [model], versions)
            result, detail = summarize_pairs(rows, versions)
            self.assertEqual(len(detail), 4)
            self.assertTrue(detail.selected.all())
            self.assertAlmostEqual(result.iloc[0].catalog_singles_delta_median, 0.)
            self.assertGreater(result.iloc[0].catalog_max_abs_shift, .01)
            self.assertFalse(result.iloc[0].approved_for_mlr)

    def test_delta_window_and_closed_mass_range(self):
        ms = np.array([.1, .2, .3, .4, .6, .8, .9])
        events = np.array([[8000, .4, 1], [8001, .2, -1], [8500, .3, -1], [9000, .4, 1],
                           [9999, .6, 1], [10000, .8, 1], [10001, .3, 1], [9000, .9, 1]])
        result, lost, _ = fit_pair(ms, 10000, events, .2, .8, 5)
        self.assertEqual(result["n_esc"], 5)
        self.assertEqual(result["n_gc"], 5)
        self.assertAlmostEqual(result["delta"], 0)
        np.testing.assert_array_equal(lost, ms[1:-1])
        with self.assertRaises(ValueError):
            fit_pair(ms, 10000, events, .2, .8, 6)

    def test_simultaneous_paired_selection(self):
        base = dict(features(1e5, 3, 5, .002, 12000), cluster="C", lo=.2, hi=.8, alpha_obs=-.4,
                    alpha_err=.2, mf_differences="", mf_source="catalog")
        refs = (base, dict(base, mf_source="paper"))
        rows = [dict(base, source=t["mf_source"], model=i, sha=str(i), snapshot=str(age), age=age,
                     structure_ok=i == 1, binary_policy=mode, alpha_gap=-.4, rejection="", delta=d)
                for t in refs for mode, d in (("singles", -.3), ("components", -.5))
                for i, age in ((1, 12000), (1, 12100), (2, 12000))]
        report, data = summarize_pairs(rows, {"C": refs})
        self.assertEqual(data.selected.sum(), 4)
        self.assertEqual(set(data[data.selected].snapshot), {"12000"})
        self.assertFalse(report.iloc[0].catalog_components_bracket)
        self.assertAlmostEqual(report.iloc[0].catalog_max_abs_shift, .2)

    def test_scope(self):
        self.assertEqual(len(set(SAMPLE)), 16)
        self.assertNotIn('NGC362', SAMPLE)

    def test_sparse_ages_not_silently_promoted(self):
        target = dict(features(1e5, 3, 5, .002, 12000), cluster="mock", version="registry",
                      lo=.2, hi=.8, alpha_obs=-.4, alpha_err=.2, iso_sha="fixture",
                      ms_end=.76, g20_cut=.62)
        samples = [dict(target, model=i, sha=str(i), age_ok=i < 2, age_gap=i, distance=0.,
                        structure_ok=True, time_supported=False, ms06_truth=.3, g20_truth=.25,
                        n_esc=400, delta=-.5, gamma=-.6, alpha_gc=-1., alpha_esc=-1.5)
                   for i in range(5)]
        row, cv, sens = analyze(target, None, samples)
        self.assertEqual(row['pool'], 'sparse_time')
        self.assertFalse(row['approved_for_mlr'])
        self.assertFalse(row['alpha_bracketed'])
        self.assertEqual(row['n_cv_age_folds'], 0)
        self.assertEqual(row['n_cv_stress_folds'], 5)
        self.assertEqual({v['scope'] for v in cv}, {'nearest_age_stress'})
        self.assertEqual(len(sens), 10)
        base = next(r for r in cv if r['method']=='zero')
        self.assertAlmostEqual(base['g20_pred'], k_cut(-1,.2,.8,.62)-k_cut(-1,.2,.8,.76))

    def test_zero_visibility(self):
        target = dict(cluster="mock", version="registry", lo=.3, hi=.8, iso_sha="fixture")
        row, cv, sens = analyze(target, None, [])
        self.assertEqual(row['g20_status'], 'no_MS_support')
        self.assertFalse(cv or sens)

    def test_exposure_clipped_and_linear(self):
        t = np.array([0., 1., 5., 6.])
        w = exposure_weights(t, 3.)
        self.assertAlmostEqual(w.sum(), 3.)
        self.assertAlmostEqual(w @ t, (6**2-3**2)/2)
        self.assertEqual(w[0], 0.)
        for t in [[1, 1, 3], [1, 2]]:
            with self.assertRaises(ValueError):
                exposure_weights(t, 3)

    def test_transfer_recovery(self):
        p = (np.arange(20000)+.5)/20000
        # cluster m^-1, escaping population m^-1.5
        ms = .2*4**p
        lost = (.2**(-.5)+p*(.8**(-.5)-.2**(-.5)))**(-2)
        esc = np.column_stack([11000+2000*p, lost, np.zeros(len(p))])
        rows, masses = fit_sample([ms]*4, np.array([11000., 11500., 12500., 13000.]),
                                  esc, .2, .8)
        self.assertAlmostEqual(rows['gamma'], -.5, places=4)
        self.assertAlmostEqual(rows['delta'], -.5, places=4)
        self.assertTrue(rows['time_supported'])
        self.assertEqual(len(masses), len(lost))
        sparse, _ = fit_sample([ms]*2, [9000., 13000.], esc, .2, .8)
        self.assertFalse(sparse['time_supported'])

    def test_retains_component_units_and_energy(self):
        s = (b'#1:t #2:m #3:binflag #4:m0[MSUN] #5:m1[MSUN] #6:startype '
             b'#7:bin_startype0 #8:bin_startype1 #9:E\n'
             b'1 1 0 0 0 1 na na 0\n9 1 0 0 0 1 na na -1\n'
             b'10 2 1 0.4 0.6 na 0 1 1\n')
        np.testing.assert_allclose(escapers(io.BytesIO(s), 1000., .5),
                                   [[9000,.5,-1],[10000,.4,1],[10000,.6,1]])
        np.testing.assert_allclose(escapers(BinaryRows(io.BytesIO(s)), 1000., .5),
                                   [[10000,.4,1],[10000,.6,1]])

    def test_response(self):
        for alpha in (-1., -2., -.5):
            k = k_cut(alpha, .2, .8, .6)
            self.assertAlmostEqual(broken_k(alpha, alpha, .2, .8, .6), k)
            m = np.array([.2, .4, .8])
            self.assertAlmostEqual(mass_curve_k(alpha, .2, .8, (m,m)), 1.)
            with self.assertRaises(ValueError):
                mass_curve_k(alpha, .1, .8, (m,m))

    def test_excludes_related_snapshots_and_labels(self):
        pool = [dict(features(10000+i, 3, 8, .002, 12000), model=i, sha=str(i),
                     alpha_gc=-1., alpha_esc=-1.5, delta=-.5, gamma=-.5, n_esc=200,
                     ms06_truth=k_cut(-1.5,.2,.8,.6)) for i in range(5)]
        self.assertEqual(len(nearest(pool[0], [pool[0], dict(pool[0], model=88),
                                               pool[1], pool[1]])), 1)
        pool[0].update(delta=-4., gamma=-3.)
        self.assertEqual(predictions(nearest(pool[0], pool))['exposure'], -.5)
        ctx = dict(cluster='mock', version='test', scope='time_supported')
        cv = validate(pool, ctx, .2, .8, {'ms06': .6})
        for r in cv:
            self.assertNotIn(str(r['model']), r['train_ids'].split(','))
        summary = summarize(pd.DataFrame(cv))
        self.assertEqual(len(cv), 25)
        self.assertEqual(summary[summary.method == "minus_half"].rmse.max(), 0.)
        with self.assertRaises(ValueError):
            validate(pool + [pool[0]], ctx, .2, .8, {'ms06': .6})
