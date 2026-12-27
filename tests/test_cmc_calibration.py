import io
import unittest
import numpy as np
from cmc_calibration import match, main_sequence, radius_fit, slope
from mass_evolution import MassEvolution


class CalibrationTests(unittest.TestCase):
    def test_power(self):
        for alpha in [-2,-1,0.4]:
            p=(np.arange(1000)+.5)/1000
            k=alpha+1
            m=(.2**k+p*(.8**k-.2**k))**(1/k) if k else .2*4**p
            self.assertAlmostEqual(slope(m,.2,.8,100)[0],alpha,places=5)
        with self.assertRaises(ValueError):
            slope([.3],.2,.8,50)

    def test_components(self):
        h=b'#1:t #2:m #3:binflag #4:m0[MSUN] #5:m1[MSUN] #6:startype #7:bin_startype0 #8:bin_startype1\n'
        f=io.BytesIO(h+b'1 1 0 0 0 0 na na\n2 1 0 0 0 1 na na\n3 2 1 .25 .75 na 0 14\n')
        self.assertEqual(main_sequence(f,.5,(1,3)),[.5,.25])
        self.assertEqual(main_sequence(io.BytesIO(h.replace(b':m ',b':m[MSUN] ')+b'1 1 -100 0 0 1 na na\n')),[1.])

    def test_radius(self):
        t=np.arange(101)
        m=200-t
        fit=radius_fit(t,m,m**(-.5),100,100)
        self.assertAlmostEqual(fit['radius_eta'],-.5)
        e=MassEvolution(100,100,1,1,'test',-.5)
        self.assertAlmostEqual(e.radius_ratio(100),2**(-.5))
        with self.assertRaises(ValueError):
            radius_fit(t,m*0+1,m,100,100)

    def test_support(self):
        model=dict(source_sha256='aa',mass_msun=1,half_mass_radius_pc=1,alpha_gc=-1)
        self.assertEqual(match([model],model,[.1]*3,2)[0]['similarity_weight'],1.)
        with self.assertRaises(ValueError):
            match([model],dict(model,mass_msun=10),[.1]*3,2)

    def test_paired_input(self):
        import tempfile, json
        from pathlib import Path
        from cmc_calibration import prepare_pair
        from provenance import sha256_file
        from mass_evolution import from_config
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            html=root/'demo.html'
            html.write_text('<tr><td>Pal 5</td>'+'<td></td>'*18+
                            '<td>0.2-0.8</td><td>-0.7 ± 0.1</td></tr>',encoding='utf8')
            iso=root/'demo.csv'
            iso.write_text('Mini,Mass,int_IMF,Gmag,G_BPmag,G_RPmag,label\n'+
                           ''.join(f'{m},{m},{i},4,5,3,1\n' for i,m in enumerate([.1,.2,.4,.6,.8])))
            iso.with_suffix('.json').write_text(json.dumps(dict(sha256=sha256_file(iso),age_years=1e10,metallicity_mh=-1.)))
            ref=root/'spec.json'
            ref.write_text(json.dumps(dict(errors=dict(path='a',metadata='b'),completeness={},
                                            parallax_zero_point_mas=-.017)))
            cfg=dict(name='Pal5',mass_msun=10000,duration_myr=1000,reference_mdot_msun_myr=5,
                     mass_evolution=dict(mode='linear_escape',dynamical_to_population_mass=1.,
                                         population_mass_basis='isochrone_current_stellar_mass'))
            model=dict(source_sha256='fixture',age_myr=10000,window_myr=1000,escape_slope_offset=-.35,
                       radius_eta=.3,mass_range_msun=[.2,.8])
            out=root/'pair'
            prepare_pair(model,cfg,'Pal5',iso,ref,html,out)
            c=json.loads((out/'adopted_dynamics.json').read_text())
            spec=json.loads((out/'response_2.json').read_text())
            self.assertEqual(c['cmc_pair'],spec['cmc_pair'])
            self.assertAlmostEqual(spec['scenario']['empirical_mf_slope'],-1.05)
            self.assertEqual(from_config(c).radius_eta,.3)
            from unittest.mock import patch
            from cmc_library import run
            def save(name,data):
                f=root/name
                f.write_text(json.dumps(data))
                return f
            model.update(mass_msun=10000,half_mass_radius_pc=5,alpha_gc=-.7)
            config=save('config',dict(cfg,half_mass_radius_pc=5))
            save('manifest',{})
            opts=save('options',dict(manifest='manifest',targets=dict(Pal5=dict(Z=.002,rg_kpc=8)),
                      window_myr=1000,environment_log_tolerances=[.1,.1],scales=[.2,.2,.2],max_distance=1))
            job=save('job',dict(frozen_sha256={str(config):sha256_file(config)},cluster='Pal5',
                  config=str(config),study='demo',html=str(html),isochrone=str(iso),reference=str(ref),
                  cluster_age_myr=10000,selection='demo'))
            with patch('cmc_library.library',return_value=([model],[])):
                run(job,root/'prepared',opts,1,True)
            pair=root/'prepared/pair_0/inputs'
            self.assertEqual(json.loads((pair/'population_prior.json').read_text())['cmc_pair'],c['cmc_pair'])
