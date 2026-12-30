import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import adaptive_rates
import mlr_delta as delta
import portable_cluster as portable
import run_priority_model
from joint_grid import analyse
from population_model import Population
from provenance import sha256_file


class ClusterTransferTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.iso = self.root / 'inputs/calibration_inputs/isochrone.dat'
        self.iso.parent.mkdir(parents=True)
        self.iso.write_text('# Mini Mass int_IMF Gmag G_BPmag G_RPmag label\n' +
            ''.join(f'{x} {m} {i} {i} {i+.3} {i-.5} 1\n'
                    for i,(x,m) in enumerate(zip([.1,.2,.3,.4,.5,.6,.8],[.1,.2,.2,.2,.5,.6,.8]))))
        portable.dump(self.iso.with_suffix('.json'),dict(sha256=sha256_file(self.iso),age_years=1e10,metallicity_mh=-1.))
        self.ref = self.root/'inputs/populations/offset_0/response_2.json'
        portable.dump(self.ref,dict(quality='quality',errors=dict(path='p',metadata='m'),
            completeness=dict(path='sky'),parallax_zero_point_mas=-.017))
        portable.dump(self.ref.parent/'population_prior.json',dict(isochrone_sha256=sha256_file(self.iso)))
        self.html = self.root/'inputs/mf_source.html'
        self.out = self.root/'results'

    def catalog(self, cluster):
        portable.dump(self.root/'inputs/coupled_dynamics.json',
                      dict(name=cluster,mass_evolution=dict(mode='linear_escape',dynamical_to_population_mass=1.)))
        gc,sigma,lo,hi = delta.read(delta.CONFIG)['clusters'][cluster]['catalog']
        cells = [cluster]+['x']*18+[f'{lo} - {hi}',f'{gc} +/- {sigma}']
        self.html.write_text('<tr>'+''.join(f'<td>{v}</td>' for v in cells)+'</tr>')

    def test_full_registry(self):
        all_cases = {c:delta.scenarios(c) for c in delta.read(delta.CONFIG)['clusters']}
        self.assertEqual(len(all_cases),16)
        self.assertEqual(sum(map(len,all_cases.values())),75)
        self.assertEqual(sum(len(delta.scenarios(c,'fixed')) for c in all_cases),49)
        self.assertEqual(sum('offset_cmc_median' in s for s in all_cases.values()),14)
        for cases in all_cases.values():
            self.assertEqual(cases['offset_0']['delta'],0.)
            for r in cases.values():
                self.assertFalse(r['approved_for_mlr'])
                self.assertAlmostEqual(r['alpha_gc']+r['delta'],r['alpha_esc'])
        self.assertEqual(len(all_cases['NGC6341']),7)
        self.assertTrue(all(s['radius_eta']==0 for s in all_cases['Pal5'].values()))
        for cases in all_cases.values():
            for item in cases.values():
                if 'cmc_pair' not in item:
                    continue
                pair=item['cmc_pair']
                self.assertEqual(item['delta'],cases[item['fixed_control']]['delta'])
                self.assertEqual([pair['model'],pair['age_myr']],item['donors'][0][:2])
                self.assertEqual(pair['radius_eta'],item['radius_eta'])
                self.assertEqual(pair['escape_slope_offset'],item['delta'])
                self.assertEqual(pair['age_compatible'],item['cluster']!='NGC2298')
        self.assertAlmostEqual(all_cases['NGC6341']['offset_cmc_median']['delta'],-.5793828810860333)
        self.assertAlmostEqual(all_cases['NGC3201']['offset_cmc_median']['delta'],-.4433325948842284)
        self.assertEqual(all_cases['NGC2298']['offset_cmc74_exploratory']['role'],'exploratory')
        self.assertEqual({v['role'] for v in all_cases['Pal5'].values()},{'control','primary_reference','sensitivity'})

    def test_pal5_portable_reference_is_preselected(self):
        self.catalog('Pal5')
        info=dict(cluster='Pal5',analysis_kind='model_comparison',cluster_age_myr=11000.)
        portable.dump(self.root/'portable_manifest.json',info)
        (self.root/'portable_cluster.py').touch()
        portable.prepare(self.root,self.out,info)
        with patch('adaptive_rates.search') as search:
            portable.run(self.root,self.out,info,1)
        reports=delta.read(self.out/'run_status.json')['scenario_reports']
        self.assertEqual(reports,delta.read(self.out/'delta_plan.json')['scenario_reports'])
        self.assertEqual(reports['control']['delta'],0.)
        for role,model,offset in [('primary_reference','Gieles',-.546231718264351),
                                  ('sensitivity','Webb',-1.1483026315817073)]:
            name='offset_'+model.lower()
            self.assertEqual(reports[role]['report'],name+'/comparison/comparison.json')
            prior=delta.read(search.call_args.args[1][name])
            item=prior['delta_scenario']
            self.assertEqual(item['model'],model)
            self.assertEqual(item['role'],role)
            self.assertIn(model,delta.plot_label(item))
            self.assertEqual(item['delta_kind'],'tail_proxy')
            self.assertFalse(item['approved_for_mlr'])
            self.assertEqual(item['radius_eta'],0.)
            self.assertAlmostEqual(item['delta'],offset)
            self.assertAlmostEqual(delta.read(prior['response_configs'][2])['scenario']['empirical_mf_slope'],-.84+offset)

    def test_portable_m4_bind_and_resume(self):
        self.catalog('NGC6121')
        info = dict(cluster='NGC6121',analysis_kind='model_comparison',cluster_age_myr=11000.)
        portable.dump(self.root/'portable_manifest.json',info)
        (self.root/'portable_cluster.py').touch()
        portable.prepare(self.root,self.out,info)
        portable.prepare(self.root,self.out,info)
        with self.assertRaises(ValueError):
            portable.prepare(self.root,self.out,info,radius_mode='fixed')
        with patch('run_joint_study.run') as grid,patch('likelihood_comparison.compare'):
            portable.run(self.root,self.out,info,1,rate_grid='fixed')
        self.assertEqual(grid.call_count,6)
        for call in grid.call_args_list[-2:]:
            self.assertIsNone(call.kwargs['reuse_grid'])
            self.assertEqual(delta.read(call.args[0])['cmc_pair'],delta.read(call.args[1][2])['cmc_pair'])
        for name, slope, lower in [('offset_m4_b1_0',-.34,.14),('offset_m4_b1',-.844849860848984,.14),
                                  ('offset_0',-.33,.44),('offset_cmc_median',-1.4914613862787757,.44)]:
            prior = delta.read(self.out/name/'population_prior.json')
            self.assertEqual(prior['constraint']['measured_mass_range_msun'][0],lower)
            spec = delta.read(prior['response_configs'][2])
            self.assertAlmostEqual(spec['scenario']['empirical_mf_slope'],slope)
            self.assertTrue(Path(spec['quality']).is_relative_to(self.root))
            pop = Population.load(spec['population'])
            self.assertEqual(pop.metadata['mass_quadrature']['tied_nodes'],2)
        with patch('adaptive_rates.search') as search:
            portable.run(self.root,self.out,info,1)
            self.assertEqual(list(search.call_args.args[1]),list(delta.scenarios('NGC6121')))
        with self.assertRaises(ValueError):
            portable.prepare(self.root,self.out,info,'legacy')
        self.html.write_text('changed')
        with self.assertRaisesRegex(ValueError,'Changed delta inputs'):
            portable.prepare(self.root,self.out,info)

    def test_existing_run_and_unknown_cluster(self):
        with self.assertRaisesRegex(ValueError,'No matched radius history'):
            delta.select(self.out,'Pal5',radius_mode='paired')
        self.assertEqual(delta.select(self.out,'NGC362'),{})
        with self.assertRaises(ValueError):
            delta.select(self.out,'NGC362','cluster')
        (self.out/'offset_0').mkdir(parents=True)
        self.assertEqual(delta.select(self.out,'NGC288'),{})
        with self.assertRaises(ValueError):
            delta.select(self.out,'NGC288','cluster')
        with self.assertRaises(ValueError):
            delta.select(self.out,'NGC288',radius_mode='paired')

    def test_mismatched_radius_rejected_before_dynamics(self):
        from run_joint_study import run
        self.catalog('NGC288')
        config=self.root/'inputs/coupled_dynamics.json'
        bundles=delta.build(self.out,'NGC288',self.iso,self.ref,self.html,delta.scenarios('NGC288'))
        paired=delta.dynamics_for(config,bundles['offset_cmc_median_eta126'][0])
        with self.assertRaisesRegex(ValueError,'must be paired'):
            run(paired,bundles['offset_cmc_median'][1]['response_configs'],self.root,self.out,rates=[1.],times=[100.])
        with self.assertRaisesRegex(ValueError,'must be paired'):
            run(config,bundles['offset_cmc_median_eta126'][1]['response_configs'],self.root,self.out,rates=[1.],times=[100.])
        model=delta.read(paired)
        model['mass_evolution']['radius_eta']=0.
        portable.dump(paired,model)
        with self.assertRaisesRegex(ValueError,'Changed radius dynamics'):
            delta.dynamics_for(config,bundles['offset_cmc_median_eta126'][0])

    def test_wrong_global_mf_rejected(self):
        self.catalog('NGC288')
        self.html.write_text(self.html.read_text().replace('-0.66','-0.56'))
        with self.assertRaisesRegex(ValueError,'Global MF differs'):
            delta.build(self.out,'NGC288',self.iso,self.ref,self.html,delta.scenarios('NGC288'))

    def test_priority_fixed_reuse(self):
        self.catalog('Pal5')
        job = self.root/'job.json'
        portable.dump(job,dict(cluster='Pal5',study='dummy',code=str(delta.HERE),config=str(self.root/'inputs/coupled_dynamics.json'),
            selection='dummy',cluster_age_myr=10000.,frozen_sha256={},isochrone=str(self.iso),
            reference=str(self.ref),html=str(self.html)))
        portable.dump(self.out/'preflight.json',dict(job_sha256=sha256_file(job)))
        with patch.object(sys,'path',list(sys.path)),patch.dict(os.environ),patch('run_joint_study.run') as grid,patch('likelihood_comparison.compare') as compare:
            run_priority_model.run(job,self.out,1,rate_grid='fixed')
        self.assertEqual([c.args[1].parent.name for c in compare.call_args_list],
                         ['offset_0','offset_gieles','offset_webb'])
        self.assertEqual(delta.read(self.out/'run_status.json')['scenario_reports']['primary_reference']['scenario'],
                         'offset_gieles')
        self.assertEqual(grid.call_count,3)
        self.assertEqual(grid.call_args.kwargs['reuse_grid'],self.out/'offset_0/grid')

    def test_adaptive_gaussian_nodes_with_synthetic_counts(self):
        calls=self.run_synthetic('NGC288')
        self.assertIsNone(calls[2][1])
        self.assertAlmostEqual(calls[2][0]['mass_evolution']['radius_eta'],-.5581612844552379)

    def test_pal5_adaptive_reference_and_sensitivity(self):
        calls=self.run_synthetic('Pal5')
        self.assertEqual(calls[1][1],calls[2][1])
        for role,link in delta.read(self.out/'delta_plan.json')['scenario_reports'].items():
            self.assertEqual(delta.read(self.out/link['report'])['delta_scenario']['role'],role)

    def run_synthetic(self,cluster):
        self.catalog(cluster)
        bundles = delta.build(self.out,cluster,self.iso,self.ref,self.html,delta.scenarios(cluster))
        for name in ('selection.json','maps.npz'):
            (self.root/name).write_text('{}')

        calls=[]
        def simulate(config,specs,selection,path,*,rates,times,**kwargs):
            calls.append((delta.read(config),kwargs['reuse_grid']))
            self.assertEqual(delta.read(config).get('cmc_pair'),delta.read(specs[0]).get('cmc_pair'))
            path.mkdir(parents=True)
            files=[]
            for i,cfg in enumerate(specs):
                spec=delta.read(cfg)
                table=Population.load(spec['population']).table
                visible=table.number_per_msun[table.current_mass_msun>.5].sum()
                for rate in rates:
                    for t in times:
                        f=path/f'{i}_{rate}_{t}.npz'
                        desc=dict(observation_identity='obs',selection_sha256='sel',mass_basis='living',
                            model_version='test',dynamics_family_identity='family',amplitude_policy='fixed_reference_rate',
                            dynamics_mass_history=dict(stellar_rate_msun_myr=rate),
                            lookback_window=dict(duration_myr=t),scenario=spec['scenario'])
                        np.savez(f,counts=[7,100],background=[1.,100.],signal_draws=[[visible*rate*t*.05,0.]],
                                 reference_mdot=rate,selection_description=json.dumps(desc))
                        files.append(f)
            adaptive_rates.save(path/'applicability.json',[])
            analyse(files,path/'scores')

        with patch('run_joint_study.run',simulate):
            adaptive_rates.search(self.out,{n:p for n,(p,_) in bundles.items()},self.root/'inputs/coupled_dynamics.json',self.root,
                times=[100.,200.],seeds=[1],workers=1,response_workers=1,cluster_age_myr=10000.,ceiling=1.,rounds=0)
        profiles=[]
        for name,(_,prior) in bundles.items():
            folder=self.out/name/'comparison'
            self.assertGreater((folder/'likelihood_grid.png').stat().st_size,0)
            rep=delta.read(folder/'comparison.json')
            self.assertEqual(rep['delta_scenario'],prior['delta_scenario'])
            self.assertFalse(rep['target_parameter_posterior_computed'])
            self.assertFalse(rep['physical_rate_measurement_validated'])
            profiles.append((folder/'rate_profile.csv').read_text())
        self.assertNotEqual(profiles[0],profiles[1])
        self.assertEqual(len(calls),3)
        self.assertIsNotNone(calls[1][1])
        return calls

    def test_extrapolation_does_not_remove_grid_points(self):
        from run_joint_study import radius_support
        pair=delta.scenarios('NGC288')['offset_cmc_median_eta126']['cmc_pair']
        c=dict(mass_msun=100000.,cmc_pair=pair,mass_evolution=dict(dynamical_to_population_mass=1.))
        self.assertEqual(radius_support(c,2.,[100,1000,2000])['radius_extrapolated_times_myr'],[2000.])
        self.assertEqual(radius_support(c,.1,[1000,3000])['radius_extrapolated_times_myr'],[3000.])
