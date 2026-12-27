import json
import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import adaptive_rates as ar
from adaptive_checks import backgrounds,integrate
from cmc_library import library
from provenance import sha256_file
from joint_grid import analyse


class Checks(unittest.TestCase):
    def test_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            manifest=root/'archives.json'
            (root/'a').write_bytes(b'test')
            entry=dict(Z=.002,rg_kpc=8,path='a',sha256=sha256_file(root/'a'),source_verified=True)
            ar.save(manifest,dict(archives=[entry,dict(entry,Z=.02)]))
            def get():
                return library(manifest,root/'cache',12000,2000,[.2,.8],[.002,8],[.1,.1])
            with patch('cmc_library.read_model',return_value=dict(source_sha256=entry['sha256'])) as read:
                self.assertEqual(list(map(len,get())),[1,1])
                get()
                self.assertEqual(read.call_count,1)
            (root/'a').write_bytes(b'changed')
            with self.assertRaises(ValueError):get()

    def test_background(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            np.savez(root/'maps.npz',fitmask=np.ones((2,2),bool),background=np.full((2,2),100.))
            shapes=backgrounds(root,None,np.full(4,100.),.2)
            np.testing.assert_allclose(shapes.sum(axis=1),400)
            r=integrate(np.rint(shapes[2]),np.zeros((1,4)),shapes)
            self.assertEqual(np.argmax(r['shape_weights']),2)
            self.assertAlmostEqual(sum(r['shape_weights']),1.)

    def test_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for f in ('config','selection.json'): ar.save(root/f,{})
            np.savez(root/'maps.npz',fitmask=np.ones((2,2),bool),background=np.ones((2,2)))
            ar.save(root/'prior',dict(scenario_weights={'{}':1.},response_configs=['mock']))
            intervals=[]
            def simulate(config,specs,selection,path,*,rates,times,interval_myr,**kwargs):
                intervals.append(interval_myr)
                path.mkdir(parents=True)
                files=[]
                for r in rates:
                    for t in times:
                        for seed in (1,2):
                            f=path/f'{r}_{t}_{seed}.npz'
                            desc=dict(observation_identity='obs',selection_sha256='sel',mass_basis='living',
                                model_version='test',dynamics_family_identity='family',amplitude_policy='fixed_reference_rate',
                                dynamics_mass_history=dict(stellar_rate_msun_myr=r),response_sampling_identity='a',
                                dynamics_sampling_identity=str(seed),lookback_window=dict(duration_myr=t),scenario={})
                            signal=r*(30*seed if interval_myr==.25 else 10)
                            np.savez(f,counts=[7,1,1,1],background=np.ones(4),signal_draws=[[signal,0.,0.,0.]],
                                     reference_mdot=r,selection_description=json.dumps(desc))
                            files.append(f)
                ar.save(path/'applicability.json',[])
                analyse(files,path/'scores')
            out=root/'out'
            with patch('run_joint_study.run',simulate):
                ar.search(out,{'model':root/'prior'},root/'config',root,times=[100.,200.],seeds=[1,2],
                          workers=1,response_workers=1,cluster_age_myr=5000.,ceiling=1.,rounds=0,
                          tilt=.2,recovery_trials=1,particle_rounds=2)
            self.assertEqual(intervals,[.25,.125])
            self.assertTrue(json.loads(ar.read(out/'adaptive_status.json'))['sampling_passed'])
            reports=json.loads(ar.read(out/'model/comparison/recovery/summary.json'))
            self.assertEqual(len(reports['cases']),5)
            self.assertFalse(reports['physical_rate_measurement_validated'])

