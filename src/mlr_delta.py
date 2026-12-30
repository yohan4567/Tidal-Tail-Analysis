"""Conditional, cluster-specific escape MF scenarios. Never pool across offsets."""
import json
import sys
from math import isclose, isfinite
from pathlib import Path
from statistics import median

from provenance import sha256_file

HERE = Path(__file__).resolve().parent
CONFIG = (HERE.parent if HERE.name == 'src' else HERE) / 'configs/mlr_delta_v1.json'
RADII = CONFIG.with_name('mlr_radius_v1.json')
LEGACY = {'offset_0': 0., 'offset_minus0p5': -.5, 'offset_minus1': -1.}


def load_frontend(choices):
    """Old bundles lack the transfer-aware builder. Keep their dynamics on sys.path."""
    sys.path.insert(0, str(HERE))
    try:
        import empirical_population, population_quadrature_repair, adaptive_rates, likelihood_comparison
        for module in (empirical_population, population_quadrature_repair, adaptive_rates, likelihood_comparison):
            if Path(module.__file__).resolve().parent != HERE:
                raise ValueError('Mixed delta implementation versions. Start a fresh Python process.')
    finally:
        sys.path.pop(0)
    if any(s.get('cmc_pair') for s in choices.values()):
        import run_joint_study
        if not hasattr(run_joint_study, 'radius_support'):
            raise ValueError('Frozen runner predates paired radii. Re-export the package or prepare a new job.')


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def scenarios(cluster, radius_mode='paired'):
    if radius_mode not in ('paired','fixed'):
        raise ValueError('Unknown radius policy')
    data = read(CONFIG)
    row = data['clusters'].get(cluster)
    if row is None:
        return {}
    result = {}

    def add(name, delta, role, donors=(), *, b1=False, note=''):
        gc, sigma, lo, hi = row['table_b1' if b1 else 'catalog']
        if not (0 < lo < hi and sigma > 0 and isfinite(gc + delta)):
            raise ValueError('Invalid MF inputs')
        for donor in donors:
            if not isclose(donor[-2] - donor[-3], donor[-1], abs_tol=1e-12):
                raise ValueError('Inconsistent simulated slope difference')
        item = dict(name=name, cluster=cluster, version=data['version'], role=role,
                    delta=delta, alpha_gc=gc, sigma_gc=sigma, alpha_esc=gc + delta,
                    mass_range_msun=[lo, hi], mf_source='Table B1' if b1 else 'parameter.html',
                    donors=list(donors), limitation=note, approved_for_mlr=False)
        if b1:
            item['table_b1_sha256'] = data['input_sha256']['configs/cmc_mf_table_b1.csv']
        result[name] = item

    add('offset_0', 0., 'control')
    if cluster == 'Pal5':
        models = row['near_0.3_4']
        if sorted(m[0] for m in models) != ['Gieles', 'Webb']:
            raise ValueError('Incomplete Pal5 proxies')
        # Keep the control first for trajectory reuse. Assign roles by donor,
        # independently of registry order and of the fitted likelihoods.
        by_name = {m[0]: m for m in models}
        for donor, role in [('Gieles','primary_reference'), ('Webb','sensitivity')]:
            model = by_name[donor]
            name = 'offset_' + donor.lower()
            add(name, model[-1], role, [model],
                note='Near-tail snapshot, unbinned fit. Tail composition need not equal release composition.')
            result[name].update(delta_kind='tail_proxy', model=donor,
                                snapshot_age_gyr=11.5 if donor=='Gieles' else 12.,
                                tail_radius_kpc=[0.3,4.0])
    elif cluster == 'NGC2298':
        model = row['diagnostic']
        add('offset_cmc74_exploratory', model[-1], 'exploratory', [model],
            note='CMC 74 fails age selection and has a discrepant global slope.')
    else:
        models = row['cmc']
        if len({m[0] for m in models}) != len(models):
            raise ValueError('Repeated CMC model in cluster calibration')
        center = median(m[-1] for m in models)
        note = 'Structure and age selected. Global slope match and transfer accuracy not established.'
        add('offset_cmc_median', center, 'cmc_single' if len(models)==1 else 'cmc_median',
            models, note=note)
        used = {center}
        for model in models:
            if model[-1] not in used:
                add(f'offset_cmc_{model[0]}', model[-1], 'cmc_sensitivity', [model], note=note)
                used.add(model[-1])
        if cluster == 'NGC6121':
            add('offset_m4_b1_0', 0., 'alternate_control', b1=True)
            add('offset_m4_b1', row['cmc_b1'][0][-1], 'alternate_mass_range',
                row['cmc_b1'], b1=True, note=note)
    # Keep every previous delta at fixed radius, including synthetic medians.
    # Only measured model epochs can add a companion varying-radius simulation.
    for item in result.values():
        item.update(radius_eta=0., radius_mode='fixed', radius_policy=radius_mode)
        if cluster == 'Pal5':
            item['radius_note']='Single-epoch tail snapshots do not constrain eta.'
    if radius_mode=='fixed' or cluster=='Pal5':
        return result
    radii = read(RADII)
    if radii['delta_registry_sha256'] != sha256_file(CONFIG):
        raise ValueError('Rebuild radius fits for this delta registry')
    for model in ([row['diagnostic']] if 'diagnostic' in row else row['cmc']) + row.get('cmc_b1',[]):
        fit, = [f for f in radii['fits'] if (f['model'],f['age_myr'])==tuple(model[:2])]
        if not isfinite(fit['radius_eta']) or fit['history_samples']<3 or fit['log_mass_span']<1e-6:
            raise ValueError('Unresolved CMC radius history')
        control, = [k for k,v in result.items() if v['radius_mode']=='fixed'
                    and model in v['donors'] and v['delta']==model[-1]]
        name = control + '_eta' + str(model[0])
        fixed = result[control]
        pair = dict(fit, escape_slope_offset=model[-1], cluster=cluster,
                    mf_source=fixed['mf_source'], age_compatible=cluster!='NGC2298')
        result[name] = dict(fixed, name=name, donors=[model], fixed_control=control,
                            radius_mode='cmc_power', radius_eta=fit['radius_eta'], cmc_pair=pair,
                            radius_note='Conditional 2 Gyr power law. Check mass range before interpretation.')
    return result


def report_roles(choices):
    """Expose the preselected result paths without choosing a winner by q."""
    if not any(item.get('role')=='primary_reference' for item in choices.values()):
        return {}
    return {'scenario_reports': {
        item['role']: dict(scenario=name, delta=item['delta'], alpha_esc=item['alpha_esc'],
                           report=f'{name}/comparison/comparison.json')
        for name,item in choices.items()
    }}


def plot_label(item):
    if not item or item.get('cluster')!='Pal5':
        return None
    labels = {'control':'Control', 'primary_reference':'Primary reference', 'sensitivity':'Sensitivity'}
    model = ' · ' + item['model'] + ' tail proxy' if item.get('model') else ''
    return f"Pal 5 · {labels[item['role']]}{model} · δ = {item['delta']:.4f}"


def select(out, cluster, mode='auto', radius_mode='auto'):
    """An existing three-offset run keeps its old inputs. Never switch mid-run."""
    plan = Path(out) / 'delta_plan.json'
    require_pairs = radius_mode=='paired'
    if require_pairs and mode=='legacy':
        raise ValueError('Paired radii require donor-specific offsets')
    if radius_mode=='auto':
        radius_mode = (read(plan)['scenarios']['offset_0'].get('radius_policy','fixed')
                       if plan.exists() else 'paired')
    choices = scenarios(cluster, radius_mode) if mode != 'legacy' else {}
    if require_pairs and not any(s.get('cmc_pair') for s in choices.values()):
        raise ValueError('No matched radius history for ' + cluster)
    if plan.exists():
        if not choices or read(plan)['scenarios'] != choices:
            raise ValueError('Delta plan changed. Use a new output directory.')
    elif any(Path(out).glob('offset_*')):
        if require_pairs or mode == 'cluster' or any(p.name not in LEGACY for p in Path(out).glob('offset_*')):
            raise ValueError('Existing run lacks its delta plan. Use a new output directory.')
        return {}
    if mode == 'cluster' and not choices:
        raise ValueError('No cluster-specific delta for ' + cluster)
    return choices


def build(out, cluster, iso, reference, html, choices, *, flat=False):
    from empirical_population import prepare
    from population_model import Population
    import numpy as np
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if not choices or choices != scenarios(cluster,choices['offset_0']['radius_policy']):
        raise ValueError('Unrecognized delta plan')
    plan = out / 'delta_plan.json'
    inputs = [CONFIG, iso, Path(iso).with_suffix('.json'), reference, html, Path(__file__),
              HERE / 'empirical_population.py', HERE / 'population_quadrature_repair.py']
    if any('cmc_pair' in v for v in choices.values()):
        inputs.append(RADII)
    identity = dict(cluster=cluster, scenarios=choices, flat=flat, order=5, **report_roles(choices),
                    input_sha256={str(Path(p).resolve()):sha256_file(p) for p in inputs},
                    physical_rate_measurement_validated=False)
    if plan.exists():
        if read(plan) != identity:
            raise ValueError('Changed delta inputs. Use a fresh output directory.')
    else:
        if any(out.glob('offset_*')):
            raise ValueError('Cannot combine new and previous scenarios')
        plan.write_text(json.dumps(identity, indent=2), encoding='utf-8')
    bundles = {}
    support = None
    for name, item in choices.items():
        folder = out / name if flat else out / name / 'population_bundle'
        path = folder / 'population_prior.json'
        if not path.exists():
            prepare(cluster, iso, reference, html, folder, offset=item['delta'], order=5,
                    transfer=item)
        prior = read(path)
        if (prior.get('delta_scenario') != item or len(prior['response_configs']) != 5
                or len(set(prior['response_configs'])) != 5 or len(prior['scenario_weights']) != 5
                or prior['escape_slope_offset'] != item['delta'] or prior.get('cmc_pair') != item.get('cmc_pair')):
            raise ValueError('Changed population scenario: ' + name)
        from empirical_population import normal_nodes
        slopes, weights = normal_nodes(item['alpha_esc'], item['sigma_gc'])
        for cfg, slope, weight in zip(prior['response_configs'], slopes, weights):
            spec = read(cfg)
            pop = Population.load(spec['population'])
            table = pop.table
            key = json.dumps(spec['scenario'], sort_keys=True)
            if (pop.metadata.get('delta_scenario') != item or key not in prior['scenario_weights']
                or spec.get('cmc_pair') != item.get('cmc_pair')
                or spec['scenario']['escape_slope_offset'] != item['delta']
                or not isclose(prior['scenario_weights'][key], weight, abs_tol=1e-14)
                or not isclose(spec['scenario']['empirical_mf_slope'], slope, abs_tol=1e-14)
                or not isclose(pop.metadata['empirical_mf_slope'], slope, abs_tol=1e-14)
                or not (table.number_per_msun > 0).all()
                or not np.isclose((table.current_mass_msun * table.number_per_msun).sum(), 1., atol=1e-12, rtol=0)):
                raise ValueError('Inconsistent population node: ' + cfg)
            values = table.drop(columns='number_per_msun')
            if support is None:
                support = values
            elif not support.equals(values):
                raise ValueError('Photometric support differs across scenarios')
        bundles[name] = (path, prior)
    return bundles


def dynamics_for(config, prior_path):
    """Bind one population to its radius history without mutating the base config."""
    prior = read(prior_path)
    item = prior['delta_scenario']
    c = read(config)
    evolution = c.get('mass_evolution',{})
    if (c.get('name') != item['cluster'] or evolution.get('mode') != 'linear_escape'
            or evolution.get('radius_eta',0.) != 0. or c.get('cmc_pair')):
        raise ValueError('Expected an unpaired fixed-radius cluster baseline')
    pair = item.get('cmc_pair')
    if (prior.get('cmc_pair') != pair or prior['escape_slope_offset'] != item['delta']
            or item != scenarios(item['cluster'], item['radius_policy'])[item['name']]):
        raise ValueError('Unrecognized delta/radius combination')
    if pair is None:
        return Path(config)
    path = Path(prior_path).with_name('adopted_dynamics.json')
    model = dict(c, cmc_pair=pair, mass_evolution=dict(evolution, radius_eta=pair['radius_eta'],
                 source_description=f"Conditional CMC {pair['model']} radius fit. Original linear escape conversion retained."))
    if path.exists():
        if read(path) != model:
            raise ValueError('Changed radius dynamics. Use a fresh output directory.')
    else:
        path.write_text(json.dumps(model,indent=2,allow_nan=False),encoding='utf-8')
    return path
