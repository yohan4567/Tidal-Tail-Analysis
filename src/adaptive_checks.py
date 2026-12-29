"""Spatial background alternatives and conditional recovery on the sampled grid."""
import json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from bayesian_grid import marginal_background, _load_node
from joint_grid import aggregate_pixels


def backgrounds(selection, groups, b, tilt):
    if not tilt:
        return np.array([b])
    if not 0 < tilt < 1:
        raise ValueError('Gradient must lie between 0 and 1')
    with np.load(Path(selection)/'maps.npz', allow_pickle=False) as maps:
        mask = maps['fitmask']
        raw = maps['background'][mask]
    if mask.dtype != bool or mask.ndim != 2 or min(mask.shape)<2:
        raise ValueError('Expected 2D selection mask')
    def grouped(v):
        return aggregate_pixels(v, groups) if groups is not None else v
    if not np.allclose(grouped(raw),b,atol=1e-10,rtol=1e-9):
        raise ValueError('Background grid mismatch')
    shapes = [b]
    for index,size in zip(np.nonzero(mask),mask.shape):
        x = 2*index/(size-1)-1
        for sign in (-1,1):
            v = grouped(raw*(1+sign*tilt*x))
            shapes.append(v*(b.sum()/v.sum()))
    return np.asarray(shapes)


def integrate(n, s, shapes, upper=5.):
    fits = [marginal_background(n,s,b,upper) for b in shapes]
    if len(fits)==1:
        return fits[0]
    ll = np.array([v['log_marginal_likelihood'] for v in fits])
    w = np.exp(ll-logsumexp(ll))
    return dict(log_marginal_likelihood=float(logsumexp(ll)-np.log(len(w))),
                shape_weights=w.tolist(),background_mean=float(w@[f['background_mean'] for f in fits]),
                shape_log_likelihoods=ll.tolist())


def recover(folder,selection,weights,tilt,trials,seed=161803):
    """Fixed-design injection check. No interval calibration or inference on T."""
    from adaptive_rates import save
    dest=folder/'comparison/recovery'
    dest.mkdir(parents=True,exist_ok=True)
    score=json.loads((folder/'grid/scores/joint_grid.json').read_text())
    groups=score['pixel_groups']
    grid={}
    for d in score['diagnostics']:
        n,s,b=_load_node(d,groups)
        key=(d['rate_msun_myr'],d['duration_myr'])
        grid.setdefault(key,{})[d['scenario']]=s
    shapes=backgrounds(selection,groups,b,tilt)
    rates,times=[sorted(set(v)) for v in zip(*grid)]
    mid=rates[len(rates)//2]
    cases=[(0.,None),(rates[0],times[0]),(mid,times[0]),(mid,times[-1]),(rates[-1],times[-1])]
    reports=[]
    for i,(rate,time) in enumerate(dict.fromkeys(cases)):
        file=dest/f'case_{i}.json'
        if file.exists():
            reports.append(json.loads(file.read_text()))
            continue
        rng=np.random.default_rng([seed,i])
        draws=[]
        for j in range(trials):
            shape=j%len(shapes)
            scenario=str(rng.choice(list(weights),p=list(weights.values())))
            states=grid[rate,time][scenario] if rate else np.zeros((1,len(b)))
            signal=states[rng.integers(len(states))]
            counts=rng.poisson(signal+shapes[shape])
            ll={(0.,None):integrate(counts,np.zeros((1,len(b))),shapes)['log_marginal_likelihood']}
            for key,model in grid.items():
                ll[key]=float(logsumexp([np.log(weights[k])+integrate(counts,v,shapes)['log_marginal_likelihood']
                                         for k,v in model.items()]))
            best=max(ll,key=ll.get)
            q=2*(ll[best]-max(v for k,v in ll.items() if k[0]==rate))
            draws.append(dict(rate=best[0],time=best[1],shape=shape,scenario=scenario,q_true_rate=q))
        err=np.array([d['rate']-rate for d in draws])
        case=dict(true_rate=rate,true_time=time,draws=draws,bias=float(err.mean()),
                  rmse=float(np.sqrt(np.mean(err**2))),
                  fraction_true_rate_q_le_one=float(np.mean([v['q_true_rate']<=1 for v in draws])))
        save(file,case)
        reports.append(case)
    save(dest/'summary.json',dict(trials_per_case=trials,seed=seed,cases=reports,
         scope='Conditional Poisson injections on frozen selected nodes, beta=1. No coverage claim.',
         physical_rate_measurement_validated=False))

