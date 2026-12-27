import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

import adaptive_rates as ar
from joint_grid import analyse


class AdaptiveTests(unittest.TestCase):
    def test_brackets_and_cap(self):
        def next_rates(q, cap=200):
            return ar.refine(pd.DataFrame({ar.RATE:[0.,1.,2.,3.,4.],'q':q}),cap,.1)
        self.assertEqual(next_rates([3,0,2,0,3]),[.5,1.5,2.5,3.5])
        self.assertIn(5.,next_rates([4,3,2,1,0]))
        self.assertIn(3.5,next_rates([4,3,2,1,0],4))
        self.assertEqual(ar.initial_rates(1),[.1,.25,.5,1.])
        self.assertEqual(next_rates([0,4,6,7,8]),[.5])

    def test_legacy_protected(self):
        with tempfile.TemporaryDirectory() as d:
            folder=Path(d)/'offset_0/grid'
            folder.mkdir(parents=True)
            (folder/'plan.json').write_text('{}')
            self.assertFalse(ar.use_adaptive(d,'auto'))
            with self.assertRaises(ValueError):
                ar.use_adaptive(d,'adaptive')

    def test_portable_comparison_defaults_to_shared_adaptive_grid(self):
        import portable_cluster
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            ar.save(root/'portable_manifest.json',{})
            with patch('adaptive_rates.search') as search:
                portable_cluster.run(root,root,dict(cluster='test',analysis_kind='model_comparison',
                                                    cluster_age_myr=11000.),8,4)
            self.assertEqual(list(search.call_args.args[1]),['offset_0','offset_minus0p5','offset_minus1'])
            self.assertEqual(search.call_args.kwargs['response_workers'],4)

    def test_missing_node(self):
        with self.assertRaises(ValueError):
            ar.surface([dict(scenario='A',rate_msun_myr=1.,duration_myr=100.,log_marginal_likelihood=2.)],
                       {'A':1},[0,1],[100])

    def test_search_with_real_poisson_integral_and_synthetic_templates(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            for name in ('selection.json','maps.npz','config.json'):
                (root/name).write_text('{}')
            key=json.dumps({'escape_slope_offset':0})
            prior=root/'prior.json'
            ar.save(prior,dict(scenario_weights={key:1},response_configs=['mock']))
            calls=[]
            def simulate(config,specs,selection,path,*,rates,times,**kwargs):
                calls.append(rates)
                if path.exists():return
                path.mkdir(parents=True)
                files=[]
                for rate in rates:
                    for t in times:
                        f=path/f'{rate}_{t}.npz'
                        desc=dict(observation_identity='obs',selection_sha256='sel',mass_basis='living',
                            model_version='test',dynamics_family_identity='family',amplitude_policy='fixed_reference_rate',
                            dynamics_mass_history=dict(stellar_rate_msun_myr=rate),
                            lookback_window=dict(duration_myr=t),scenario=json.loads(key))
                        np.savez(f,counts=[7,100],background=[1.,100.],signal_draws=[[10*rate,0.]],
                                 reference_mdot=rate,selection_description=json.dumps(desc))
                        files.append(f)
                ar.save(path/'applicability.json',[])
                analyse(files,path/'scores')
            folder=root/'out'
            def run(step=.1):
                ar.search(folder,{'offset_0':prior},root/'config.json',root,times=[100.,200.],seeds=[1],
                          workers=1,response_workers=1,cluster_age_myr=5000.,ceiling=1.,step=step,rounds=2)
            with patch('run_joint_study.run',simulate):
                run()
                path=folder/'offset_0/comparison'
                f=pd.read_csv(path/'likelihood_grid.csv')
                meta=json.loads(ar.read(path/'comparison.json'))
                self.assertLess(abs(meta['best_sampled_node'][ar.RATE]-.6),.09)
                self.assertEqual(f[f[ar.RATE]==0].q.nunique(),1)
                self.assertTrue((f.q>=0).all())
                self.assertEqual(f.q.min(),0.)
                self.assertEqual(len(set(sum(calls,[]))),sum(map(len,calls)))
                self.assertNotIn(0,sum(calls,[]))
                ar.check_axes(f,meta['plan']['adaptive'])
                self.assertTrue((path/'likelihood_grid.png').exists())
                run()
                pd.testing.assert_frame_equal(f,pd.read_csv(path/'likelihood_grid.csv'))
                with self.assertRaisesRegex(ValueError,'plan changed'):
                    run(.05)
