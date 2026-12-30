"""Run a source-frozen repair grid and likelihood comparison, without R/T posterior."""
import argparse,json,os,sys
from pathlib import Path
from datetime import datetime,timezone
from provenance import sha256_file


def run(job,out,workers=12,validate_only=False,rate_grid='auto',step=.1,ceiling=200.,rounds=6,delta_mode='auto',radius_mode='auto'):
    job,out=Path(job),Path(out);j=json.loads(job.read_text());code=Path(j['code']);out.mkdir(parents=True,exist_ok=True)
    for path,sha in j['frozen_sha256'].items():
        if sha256_file(path)!=sha:raise ValueError('Frozen priority input changed: '+path)
    os.environ['GC_TIDAL_STUDY']=j['study'];sys.path.insert(0,str(code))
    import mlr_delta
    choices=mlr_delta.select(out,j['cluster'],delta_mode,radius_mode)
    if choices:mlr_delta.load_frontend(choices)
    from empirical_population import prepare
    from run_joint_study import run as grid
    from production_study import RATES,TIMES,SEEDS
    from likelihood_comparison import compare
    state=out/'run_status.json';reuse=Path(j['reuse_grid']) if j.get('reuse_grid') else None;reports=[]
    priors=mlr_delta.build(out,j['cluster'],j['isochrone'],j['reference'],j['html'],choices) if choices else {}
    from population_model import Population
    import numpy as np
    support=None
    for name,offset in ({} if choices else mlr_delta.LEGACY).items():
        bundle=out/name/'population_bundle';prior_path=bundle/'population_prior.json'
        prior=json.loads(prior_path.read_text()) if prior_path.exists() else prepare(j['cluster'],j['isochrone'],j['reference'],j['html'],bundle,offset=offset,order=5)
        for cfg in prior['response_configs']:
            pop=Population.load(json.loads(Path(cfg).read_text())['population']);t=pop.table
            if not (t.number_per_msun>0).all() or not np.isclose(np.sum(t.number_per_msun*t.current_mass_msun),1.,rtol=1e-12):raise ValueError('Invalid population support or mass normalization')
            values=t.drop(columns='number_per_msun')
            if support is None:support=values
            elif not support.equals(values):raise ValueError('Photometric support differs across population scenarios')
        priors[name]=(prior_path,prior)
    configs={name:mlr_delta.dynamics_for(j['config'],path) if choices else Path(j['config'])
             for name,(path,_) in priors.items()}
    validation=out/'preflight.json'
    if not validation.exists():
        from validate_science import command,check_response
        from response_group import run_group
        simulation=None
        if reuse is not None:
            old=json.loads((reuse/'plan.json').read_text());simulation=reuse/f"rate_{old['rates'][0]:g}_seed_{old['seeds'][0]}"/'simulation'
            if not (simulation/'run.json').exists():simulation=None
        if simulation is None:
            c=json.loads(Path(j['config']).read_text());c.update(duration_myr=2.,n_particles=16,release_sampling='stratified',python_integrator='cartesian_batch',batch_size=4,integration_rtol=1e-11,integration_atol=1e-13)
            cfg=out/'preflight_config.json';cfg.write_text(json.dumps(c,indent=2));simulation=out/'preflight_simulation'
            command('stream_model.py',['--config',cfg,'--out',simulation],out/'preflight_integration.log')
        response=out/'preflight_response';run_group(Path(j['selection']),simulation,[priors['offset_0'][1]['response_configs'][2]],[response],study=Path(j['study']));check_response(response)
        validation.write_text(json.dumps(dict(stage='passed_representative_response',job_sha256=sha256_file(job),simulation=str(simulation),population_nodes_checked=sum(len(prior['response_configs']) for _,prior in priors.values()),scenarios=list(priors),full_physical_validation=False),indent=2))
    elif json.loads(validation.read_text())['job_sha256']!=sha256_file(job):raise ValueError('Preflight job changed')
    if validate_only:return
    from adaptive_rates import search,use_adaptive
    adaptive=use_adaptive(out,rate_grid)
    if adaptive:
        paths={path.parent.parent.name:path for path,_ in priors.values()}
        state.write_text(json.dumps(dict(stage='running_adaptive_grid',cluster=j['cluster'],workers=workers)))
        search(out,paths,j['config'],j['selection'],times=TIMES,seeds=SEEDS,workers=workers,
               response_workers=workers,cluster_age_myr=j['cluster_age_myr'],reuse_grid=reuse,
               step=step,ceiling=ceiling,rounds=rounds,particle_rounds=2,tilt=.2,recovery_trials=20)
        reports=[str(out/name/'comparison/comparison.json') for name in paths]
    for name in (() if adaptive else priors):
        folder=out/name
        prior_path,prior=priors[name]
        offset=prior['escape_slope_offset']
        state.write_text(json.dumps(dict(stage='running_model_grid',cluster=j['cluster'],offset=offset,workers=workers,updated_utc=datetime.now(timezone.utc).isoformat(),target_parameter_posterior_computed=False),indent=2))
        grid(configs[name],prior['response_configs'],j['selection'],folder/'grid',rates=RATES,times=TIMES,seeds=SEEDS,
            interval_myr=.25,workers=workers,response_workers=workers,cluster_age_myr=j['cluster_age_myr'],pixel_factor=4,
            integrator='cartesian_batch',batch_size=128,reuse_grid=reuse if configs[name]==Path(j['config']) else None)
        state.write_text(json.dumps(dict(stage='integrating_nuisance_parameters',cluster=j['cluster'],offset=offset,updated_utc=datetime.now(timezone.utc).isoformat()),indent=2))
        compare(folder/'grid',folder/'comparison',prior_path);reports.append(str(folder/'comparison/comparison.json'))
        if name=='offset_0':reuse=folder/'grid'
    state.write_text(json.dumps(dict(stage='completed_model_comparisons_validation_pending',cluster=j['cluster'],reports=reports,
        **mlr_delta.report_roles(choices),
        target_parameter_posterior_computed=False,physical_rate_measurement_validated=False,updated_utc=datetime.now(timezone.utc).isoformat()),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--job',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=12);p.add_argument('--validate-only',action='store_true')
    p.add_argument('--rate-grid',choices=['auto','fixed','adaptive'],default='auto')
    p.add_argument('--rate-step',type=float,default=.1)
    p.add_argument('--rate-ceiling',type=float,default=200.)
    p.add_argument('--refinements',type=int,default=6)
    p.add_argument('--cmc-settings',type=Path)
    p.add_argument('--delta-mode',choices=['auto','cluster','legacy'],default='auto')
    p.add_argument('--radius-mode',choices=['auto','paired','fixed'],default='auto')
    a=p.parse_args()
    if not 1<=a.workers<=12:p.error('Use 1–12 workers on the local PC')
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
    if a.cmc_settings:
        if a.delta_mode!='auto' or a.radius_mode!='auto':p.error('Joint CMC settings use their own transfer policy')
        if a.rate_grid=='fixed':p.error('CMC workflow requires adaptive search')
        from cmc_library import run as run_cmc
        run_cmc(a.job,a.out,a.cmc_settings,a.workers,a.validate_only,a.rate_step,a.rate_ceiling,a.refinements)
        raise SystemExit
    run(a.job,a.out,a.workers,a.validate_only,a.rate_grid,a.rate_step,a.rate_ceiling,a.refinements,a.delta_mode,a.radius_mode)
