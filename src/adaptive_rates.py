"""Adaptive MLR search on independent batches of frozen positive-rate grids."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from provenance import sha256_file

RATE = 'rate_msun_myr'
TIME = 'duration_myr'
INITIAL = [0.1, 0.25, 0.5, 1., 2., 3., 5., 8., 12., 20., 30., 50., 80., 120., 200.]
METHOD = 'adaptive_integrated_v1'


def read(path):
    return Path(path).read_text(encoding='utf-8-sig')


def save(path, data):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False), encoding='utf-8')
    temp.replace(path)


def use_adaptive(out, mode):
    existing = list(Path(out).glob('*/grid/plan.json')) + list(Path(out).glob('*/comparison/comparison.json'))
    adaptive = (Path(out)/'adaptive_plan.json').exists()
    if existing and not adaptive:
        if mode == 'adaptive':
            raise ValueError('Choose a new output for adaptive rates. Existing fixed grid retained.')
        return False
    if adaptive and mode == 'fixed':
        raise ValueError('Adaptive run already exists, use a fresh output for fixed rates')
    return mode != 'fixed'


def initial_rates(ceiling):
    return sorted({r for r in INITIAL if r<min(30.,ceiling)}|{min(30.,float(ceiling))})


def check_axes(frame, info, scenarios=False):
    rates=info['rates'] if info else list(range(1,32,2))
    times=info['times_myr'] if info else list(range(100,2001,100))
    keys=[RATE,TIME]+(['scenario'] if scenarios else [])
    if (set(frame[RATE])!=set(rates) or set(frame[TIME])!=set(times)
            or len(frame)!=len(rates)*len(times)*(5 if scenarios else 1)
            or (scenarios and frame.scenario.nunique()!=5) or frame.duplicated(keys).any()):
        raise ValueError('Incomplete or duplicate comparison grid')


def refine(profile, ceiling, step):
    """Bisect brackets around local minima and q=1 crossings, including disconnected regions."""
    x = profile[RATE].to_numpy(float)
    q = profile.q.to_numpy(float)
    if len(x)<2 or x[0]!=0 or np.any(np.diff(x)<=0) or not np.isfinite([x,q]).all():
        raise ValueError('Invalid profile')
    indices = set()
    extra=set()
    if q[-1]<=1 and x[-1]<ceiling:
        extra.add(next((r for r in INITIAL if x[-1]<r<ceiling),float(ceiling)))
    for i, v in enumerate(q):
        if v<=1 and v<=min(q[max(i-1,0):i+2]) and (i==0 or v<q[i-1] or v<q[min(i+1,len(q)-1)]):
            indices.update((i-1,i))
        if i and (q[i-1]<=1)!=(v<=1):
            indices.add(i-1)
    return sorted(extra | {float(format((x[i]+x[i+1])/2,".6g")) for i in indices
                   if 0<=i<len(x)-1 and x[i+1]-x[i]>step+1e-9})


def surface(nodes, weights, rates, times):
    if not np.isclose(sum(weights.values()),1,rtol=0,atol=1e-10) or min(weights.values())<=0:
        raise ValueError('Invalid population weights')
    frame = pd.DataFrame(nodes)
    keys = [RATE,TIME,'scenario']
    if (frame.duplicated(keys).any() or len(frame)!=len(rates)*len(times)*len(weights)
            or set(frame[RATE])!=set(rates) or set(frame[TIME])!=set(times)
            or set(frame.scenario)!=set(weights) or not np.isfinite(frame.log_marginal_likelihood).all()):
        raise ValueError('Incomplete or duplicate nuisance grid')
    frame['weighted']=frame.log_marginal_likelihood+np.log(frame.scenario.map(weights))
    f=frame.groupby([RATE,TIME]).weighted.agg(logsumexp).reset_index(name='log_likelihood')
    f['q']=2*(f.log_likelihood.max()-f.log_likelihood)
    return f


def profiles(frame):
    return tuple(frame.groupby(k,as_index=False).q.min() for k in (RATE,TIME))


def add_null(score, weights, times, selection=None, tilt=0.):
    # One background-only integral; copies keep a rectangular table. T is unidentified at R=0.
    from bayesian_grid import _load_node, marginal_background
    n, _, b = _load_node(score['diagnostics'][0],score['pixel_groups'])
    from adaptive_checks import backgrounds,integrate
    null=integrate(n,np.zeros((1,len(n))),backgrounds(selection,score['pixel_groups'],b,tilt))
    return [dict(scenario=s,rate_msun_myr=0.,duration_myr=t,**null) for s in weights for t in times]


def publish(folder, batches, nodes, f, prior, plan, history, pending):
    from grid_plot import edges
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    grid=folder/'grid'
    scores=grid/'scores'
    scores.mkdir(parents=True,exist_ok=True)
    out=folder/'comparison'
    out.mkdir(exist_ok=True)
    rp,tp=profiles(f)
    rates=rp[RATE].tolist()
    times=tp[TIME].tolist()
    best=f.loc[f.q.idxmin()].to_dict()
    if best[RATE]==0:
        best[TIME]=None
    info=dict(method=METHOD,rates=rates,times_myr=times,rounds=history,
              stop='round_limit' if pending else ('ceiling' if rp.q.iloc[-1]<=1 else 'spacing_target'),
              pending_rates=pending,rate_ceiling=plan['ceiling'],target_spacing=plan['step'],
              upper_support_truncated=bool(rp.q.iloc[-1]<=1),
              background_q=float(rp.q.iloc[0]),background_compatible_q1=bool(rp.q.iloc[0]<=1),
              time_identifiable_at_zero=False)
    raw=None
    applicability=[]
    for path in batches:
        batch=json.loads(read(path/'scores/joint_grid.json'))
        applicability.extend(json.loads(read(path/'applicability.json')))
        if raw is None:
            raw=batch
        else:
            for key in ('observation_identity','model_version','pixel_groups','background_only'):
                if raw[key]!=batch[key]:
                    raise ValueError('Inconsistent adaptive batches: '+key)
            for key in ('diagnostics','candidates'):
                raw[key].extend(batch[key])
    bg=raw['background_only']
    for node in nodes:
        if node[RATE]==0:
            raw['candidates'].append(dict(rate_msun_myr=0.,duration_myr=node[TIME],scenario=node['scenario'],
                background_scale=bg['scale'],negative_log_likelihood=bg['negative_log_likelihood'],
                expected_signal_stars=0.,signal_amplitude=0.))
    table=pd.DataFrame(raw['candidates']).sort_values([RATE,TIME,'scenario'])
    if set(zip(table[RATE],table[TIME],table.scenario))!={(n[RATE],n[TIME],n['scenario']) for n in nodes} or len(table)!=len(nodes):
        raise ValueError('Raw and integrated node keys differ')
    table['q']=2*(table.negative_log_likelihood-table.negative_log_likelihood.min())
    raw.update(candidates=table.to_dict('records'),adaptive=info)
    save(scores/'joint_grid.json',raw)
    table.to_csv(scores/'joint_grid.csv',index=False)
    for name,p in zip(('rate','time'),profiles(table)):
        p.to_csv(scores/(name+'_profile.csv'),index=False)
    save(grid/'applicability.json',applicability)
    save(grid/'plan.json',dict(plan,rates=rates,adaptive=info,batches=list(map(str,batches))))
    audit=json.loads(read(folder.parent/'particle_checks.json'))
    info['sampling_passed']=all(not r['failed'] for r in audit if r['final'] and r['offset']==folder.name)
    comparison=dict(tilt=plan.get('tilt',0),method='nuisance_integrated_likelihood_no_target_posterior_v1',
                    score_sha256=sha256_file(scores/'joint_grid.json'),population_prior_sha256=sha256_file(prior),
                    beta_weight=dict(distribution='uniform',lower=0.,upper=5.),rate_time_priors_used=False,
                    adaptive=info,source_sha256=plan['sources'])
    save(out/'plan.json',comparison)
    (out/'integrated_nodes.jsonl').write_text(''.join(json.dumps(n)+'\n' for n in nodes))
    for name,p in [('likelihood_grid',f),('rate_profile',rp),('time_profile',tp)]:
        p.to_csv(out/(name+'.csv'),index=False)
    fig,axes=plt.subplots(1,3,figsize=(15,4),layout='constrained')
    z=f.pivot(index=RATE,columns=TIME,values='q').to_numpy()
    y=edges(rates);y[0]=0
    mesh=axes[0].pcolormesh(edges(times)/1000,y,z,shading='flat',cmap='viridis_r')
    fig.colorbar(mesh,ax=axes[0],label='q')
    axes[0].set(xlabel='Lookback time (Gyr)',ylabel='Escape rate (solar masses/Myr)',title='Adaptive grid')
    axes[0].set_yscale('symlog',linthresh=1)
    axes[1].plot(rates,rp.q,'.-')
    axes[1].set_xscale('symlog',linthresh=1)
    axes[1].set_yscale('symlog',linthresh=1)
    axes[1].axhline(1,ls='--',color='grey')
    axes[1].set(xlabel='Escape rate (solar masses/Myr)',ylabel='q',title='Profile over time')
    axes[2].plot(np.array(times)/1000,tp.q,'.-')
    axes[2].set(xlabel='Lookback time (Gyr)',ylabel='q',title='Profile over rate')
    scenario=json.loads(read(prior)).get('delta_scenario')
    if scenario and scenario.get('cluster')=='Pal5':
        from mlr_delta import plot_label
        fig.suptitle(plot_label(scenario))
    fig.savefig(out/'likelihood_grid.png',dpi=160)
    plt.close(fig)
    save(out/'comparison.json',dict(plan=comparison,best_sampled_node=best,grid_points=len(f),
        delta_scenario=scenario,
        target_parameter_posterior_computed=False,confidence_intervals_calibrated=False,
        physical_rate_measurement_validated=False,interpretation='Conditional sampled minimum. q<=1 is diagnostic only.'))


def search(out, priors, config, selection, *, times, seeds, workers, response_workers,
           cluster_age_myr, reuse_grid=None, step=.1, ceiling=200., rounds=6,
           integrator='cartesian_batch', batch_size=128, particle_rounds=0, tilt=0., recovery_trials=0):
    """Use the union of rate nodes, sharing trajectories only for identical dynamics."""
    import run_joint_study, likelihood_comparison, bayesian_grid
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    if not (np.isfinite([step,ceiling]).all() and .01<=step<=1 and 1<=ceiling<=999.99
            and round(ceiling,2)==ceiling and 0<=rounds<=12):
        raise ValueError('Expected step 0.01–1, ceiling 1–999.99 (two decimals), rounds 0–12')
    if not priors or not times or not seeds:
        raise ValueError('Missing adaptive inputs')
    use_adaptive(out,'adaptive')
    if not 0<=particle_rounds<=6 or not 0<=tilt<1 or recovery_trials<0:
        raise ValueError('Invalid refinement, background or recovery settings')
    if particle_rounds and len(seeds)<2:
        raise ValueError('Particle adaptation requires independent seeds')
    sources=[Path(__file__).with_name('adaptive_checks.py'),__file__,run_joint_study.__file__,likelihood_comparison.__file__,bayesian_grid.__file__]
    plan=dict(particle_rounds=particle_rounds,tilt=tilt,recovery_trials=recovery_trials,method=METHOD,step=step,ceiling=ceiling,rounds=rounds,times_myr=times,seeds=seeds,
              offsets=list(priors),cluster_age_myr=cluster_age_myr,integrator=integrator,batch_size=batch_size,
              inputs={str(Path(p).resolve()):sha256_file(p) for p in [config,Path(selection)/'selection.json',
                      Path(selection)/'maps.npz',*priors.values()]},
              sources={str(p):sha256_file(p) for p in sources})
    configs={}
    for offset, prior_path in priors.items():
        prior=json.loads(read(prior_path))
        if prior.get('delta_scenario',{}).get('radius_mode'):
            from mlr_delta import dynamics_for
            configs[offset]=dynamics_for(config,prior_path)
        else:
            configs[offset]=Path(config)
    identities={name:sha256_file(path) for name,path in configs.items()}
    if any(path!=Path(config) for path in configs.values()):
        plan['dynamics_by_scenario']=identities
    marker=out/'adaptive_plan.json'
    if marker.exists() and json.loads(read(marker))!=plan:
        raise ValueError('Adaptive plan changed. Use a new output directory.')
    if not marker.exists() and any((out/k/'grid').exists() or (out/k/'comparison').exists() for k in priors):
        raise ValueError('Existing model results require a fresh adaptive output')
    save(marker,plan)
    pending=initial_rates(ceiling)
    rates=[0.]
    history=[]
    sampling=[]
    nodes={k:[] for k in priors}
    batches={k:[] for k in priors}
    frames={}
    for i in range(rounds+1):
        history.append(pending)
        rates=sorted([*rates,*pending])
        requests=set()
        shared={}
        for j,(offset,prior_path) in enumerate(priors.items()):
            prior=json.loads(read(prior_path))
            weights=prior['scenario_weights']
            work=out/'adaptive'/f'b{i}_{j}'
            comp=work/'comparison'
            for level in range(particle_rounds+1):
                interval=.25/2**level
                path=work/('grid' if not level else f'grid_x{2**level}')
                save(out/'adaptive_status.json',dict(batch=i,offset=offset,new_rates=pending,
                     rates_so_far=rates,active_grid=str(path),stage='running',interval_myr=interval))
                group=(level,identities[offset])
                initial=reuse_grid if not level and configs[offset]==Path(config) else None
                run_joint_study.run(configs[offset],prior['response_configs'],selection,path,rates=pending,
                    times=times,seeds=seeds,interval_myr=interval,workers=workers,response_workers=response_workers,
                    cluster_age_myr=cluster_age_myr,pixel_factor=4,integrator=integrator,
                    batch_size=batch_size,reuse_grid=shared.get(group,initial))
                shared.setdefault(group,path)
                diagnostics=json.loads(read(path/'scores/joint_grid.json'))['diagnostics']
                failed=sum(not d['noise'].get('major_pixel_target_passed',False) for d in diagnostics)
                sampling.append(dict(batch=i,offset=offset,level=level,failed=failed,total=len(diagnostics),
                                     particles=2*round(max(times)/interval),final=not failed or level==particle_rounds))
                save(out/'particle_checks.json',sampling)
                if not failed:break
            # Keep the frozen batch scorer and its hash checks for every restart.
            likelihood_comparison.compare(path,comp,prior_path,selection=selection,tilt=tilt)
            batches[offset].append(path)
            if i==0:
                nodes[offset]=add_null(json.loads(read(path/'scores/joint_grid.json')),weights,times,selection,tilt)
            nodes[offset].extend(json.loads(line) for line in read(comp/'integrated_nodes.jsonl').splitlines())
            frames[offset]=surface(nodes[offset],weights,rates,times)
            rp,_=profiles(frames[offset])
            requests.update(refine(rp,ceiling,step))
        pending=sorted(requests-set(rates))
        if not pending:
            break
    for name,prior in priors.items():
        publish(out/name,batches[name],nodes[name],frames[name],prior,plan,history,pending)
        if recovery_trials:
            from adaptive_checks import recover
            save(out/'adaptive_status.json',dict(stage='conditional_recovery',offset=name))
            recover(out/name,selection,json.loads(read(prior))['scenario_weights'],tilt,recovery_trials)
    save(out/'adaptive_status.json',dict(stage='complete',rates=rates,rounds=history,pending_rates=pending,
         sampling_passed=all(not r['failed'] for r in sampling if r['final']),
         conditional_recovery_trials_per_case=recovery_trials,physical_rate_measurement_validated=False))
