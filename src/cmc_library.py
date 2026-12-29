"""Build reusable CMC records from pinned archives and run supported target pairs."""
import hashlib
import json
import os
from pathlib import Path
import tarfile
import numpy as np
from cmc_calibration import match, read_model, prepare_pair
from provenance import sha256_file
from adaptive_rates import save, search


def library(manifest, cache, age, window, bounds, target, tolerances):
    manifest,cache=Path(manifest),Path(cache)
    cache.mkdir(parents=True,exist_ok=True)
    if not 0<window<age or not 0<bounds[0]<bounds[1]:
        raise ValueError('Invalid calibration interval')
    values=np.array([*target,*tolerances],float)
    if values.shape!=(4,) or not np.isfinite(values).all() or np.min(values)<=0:
        raise ValueError('Positive Z, tidal proxy (kpc) and log tolerances required')
    models,rejected=[],[]
    for entry in json.loads(manifest.read_text(encoding='utf-8-sig'))['archives']:
        path=manifest.parent/entry['path']
        environment=np.array([entry['Z'],entry['rg_kpc']],float)
        if not np.isfinite(environment).all() or min(environment)<=0:
            raise ValueError('Invalid CMC environment')
        if np.any(abs(np.log(environment/target))>tolerances):
            rejected.append(dict(path=str(path),reason='Outside environmental tolerances'))
            continue
        if entry.get('source_verified') is not True or sha256_file(path)!=entry['sha256']:
            raise ValueError('Verify source and archive digest before use: '+str(path))
        key=dict(sha256=entry['sha256'],age=age,window=window,bounds=list(bounds),
                 parser=sha256_file(Path(__file__).with_name('cmc_calibration.py')))
        file=cache/(hashlib.sha256(json.dumps(key,sort_keys=True).encode()).hexdigest()+'.json')
        try:
            if not file.exists():
                data=read_model(path,age,window,bounds)
                if data['source_sha256']!=entry['sha256']:
                    raise ValueError('Archive changed while reading')
                save(file,dict(key=key,model=data))
            record=json.loads(file.read_text())
            if record['key']!=key or record['model']['source_sha256']!=entry['sha256']:
                raise ValueError('Invalid cached record')
            models.append(dict(record['model'],Z=entry['Z'],rg_kpc=entry['rg_kpc']))
        except (OSError,ValueError,KeyError,EOFError,tarfile.TarError) as exc:
            rejected.append(dict(path=str(path),reason=str(exc)))
    return models,rejected


def run(job,out,settings,workers,prepare_only=False,step=.1,ceiling=200.,rounds=6):
    from empirical_population import measured_constraint
    from production_study import TIMES,SEEDS
    job,out,settings=map(lambda p:Path(p).resolve(),(job,out,settings))
    j=json.loads(job.read_text())
    for path,digest in j['frozen_sha256'].items():
        if sha256_file(path)!=digest:
            raise ValueError('Input changed: '+path)
    os.environ['GC_TIDAL_STUDY']=j['study']
    options=json.loads(settings.read_text(encoding='utf-8-sig'))
    manifest=settings.parent/options['manifest']
    target=options['targets'][j['cluster']]
    cfg=json.loads(Path(j['config']).read_text(encoding='utf-8-sig'))
    mf=measured_constraint(j['html'],j['cluster'])
    if not 1<=workers<=12 or not j['frozen_sha256']:
        raise ValueError('Use a frozen job and 1 to 12 workers')
    if (out/'adaptive_plan.json').exists() or (out/'offset_0').exists():
        raise ValueError('Use separate output for CMC pairs')
    models,rejected=library(manifest,settings.parent/'cmc_cache',j['cluster_age_myr'],
        options['window_myr'],mf['measured_mass_range_msun'],[target['Z'],target['rg_kpc']],
        options['environment_log_tolerances'])
    out.mkdir(parents=True,exist_ok=True)
    signature=dict(job=sha256_file(job),manifest=sha256_file(manifest),settings=sha256_file(settings),
                   source=sha256_file(__file__),models=models,rejected=rejected)
    lock=out/'catalog.json'
    if lock.exists() and json.loads(lock.read_text())!=signature:
        raise ValueError('Changed calibration. Use fresh output.')
    save(lock,signature)
    pairs=match(models,dict(cfg,alpha_gc=mf['slope_mean']),options['scales'],options['max_distance'])
    save(out/'matches.json',pairs)
    outputs=[]
    diagnostics=[]
    for i,pair in enumerate(pairs):
        base=out/f'pair_{i}'
        bundle=base/'inputs'
        if not (bundle/'cmc_model.json').exists():
            prepare_pair(pair,cfg,j['cluster'],j['isochrone'],j['reference'],j['html'],bundle)
        if json.loads((bundle/'cmc_model.json').read_text())!=pair:
            raise ValueError('CMC pair changed')
        if prepare_only:
            continue
        search(base,{'model':bundle/'population_prior.json'},bundle/'adopted_dynamics.json',
               j['selection'],times=TIMES,seeds=SEEDS,workers=workers,response_workers=workers,
               cluster_age_myr=j['cluster_age_myr'],step=step,ceiling=ceiling,rounds=rounds,
               particle_rounds=2,tilt=.2,recovery_trials=20)
        diagnostics.append(json.loads((base/'adaptive_status.json').read_text()))
        outputs.append(str(base/'model/comparison/comparison.json'))
    save(out/'run_status.json',dict(stage='prepared' if prepare_only else 'conditional_recovery_complete',
        reports=outputs,diagnostics=diagnostics,physical_rate_measurement_validated=False))

