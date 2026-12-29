"""Paired CMC calibration for a fixed, declared present epoch and lookback interval."""
import argparse
import gzip
import hashlib
import json
import re
import tarfile
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from provenance import sha256_file


def slope(masses, lo, hi, minimum):
    """Unbinned truncated power law in current main-sequence mass."""
    m = np.asarray(masses)
    m = m[(m >= lo) & (m <= hi)]
    if not 0 < lo < hi or len(m) < max(2, minimum):
        raise ValueError(f'Insufficient MS sample ({len(m)}) or invalid mass limits')
    width = np.log(hi / lo)
    avg = np.log(m / lo).mean()

    def loss(alpha):
        k = alpha + 1
        z = width if k == 0 else np.expm1(k * width) / k
        return np.log(z) - k * avg

    fit = minimize_scalar(loss, bounds=(-20, 20), method='bounded')
    if not fit.success or abs(fit.x) > 19.99:
        raise ValueError('Slope not resolved')
    return float(fit.x), len(m)


def columns(header, names):
    fields = {k: int(i)-1 for i,k in re.findall(r'#(\d+):([\w]+)', header.decode())}
    return [fields[k] for k in names.split()]


def main_sequence(stream, single_factor=1., window=None):
    header = stream.readline()
    flag, mass, kind, a, b, ka, kb = columns(
        header, 'binflag m startype m0 m1 bin_startype0 bin_startype1')
    if window:
        time, = columns(header, 't')
    else:
        if b':m[MSUN]' not in header:
            raise ValueError('Expected solar-mass snapshot')
    if b':m0[MSUN]' not in header or b':m1[MSUN]' not in header:
        raise ValueError('Unknown binary units')
    result = []
    for line in stream:
        if line.startswith(b'#') or not line.strip():
            continue
        row = line.split()
        if window and not window[0] < float(row[time]) <= window[1]:
            continue
        if row[flag] == b'1':
            components = [(a,ka,1.), (b,kb,1.)]
            if window and not np.isclose(float(row[mass])*single_factor,
                                         float(row[a])+float(row[b]), rtol=1e-4):
                raise ValueError('Check escape mass units')
        elif row[flag] == b'0' or (window is None and row[flag] == b'-100'):
            components = [(mass,kind,single_factor)]
        else:
            raise ValueError('Invalid binary flag')
        for i,j,scale in components:
            if int(row[j]) in (0,1):
                value = float(row[i])*scale
                if not np.isfinite(value) or value <= 0:
                    raise ValueError('Invalid stellar mass')
                result.append(value)
    return result


def radius_fit(t, mass, radius, end, duration):
    if not (t[0] <= end-duration < end <= t[-1]) or np.any(np.diff(t)<0):
        raise ValueError('Insufficient or unordered history')
    grid = np.linspace(end-duration, end, 101)
    if np.min(mass)<=0 or np.min(radius)<=0 or not np.isfinite([t,mass,radius]).all():
        raise ValueError('Invalid mass/radius history')
    m, r = (np.interp(grid,t,v) for v in (mass,radius))
    x,y = np.log(m/m[-1]), np.log(r/r[-1])
    if np.count_nonzero((t>=grid[0]) & (t<=end)) < 3 or np.ptp(x)<1e-6:
        raise ValueError('Unresolved mass history')
    eta = (x@y)/(x@x)
    return dict(radius_eta=float(eta), log_radius_rms=float(np.sqrt(np.mean((y-eta*x)**2))),
                log_mass_span=float(np.ptp(x)), mass_msun=float(m[-1]), half_mass_radius_pc=float(r[-1]))


def read_model(path, age, duration, bounds, minimum=50, tolerance=50):
    # Read only known members in memory. Never execute the unit conversion script.
    with tarfile.open(path,'r:*') as tar:
        files = {}
        epochs = []
        for entry in tar:
            if entry.isfile():
                name = Path(entry.name).name
                if name in files:
                    # Some catalog archives list the same snapshot twice.
                    def digest(member):
                        h = hashlib.sha256()
                        with tar.extractfile(member) as source:
                            for chunk in iter(lambda: source.read(1024*1024), b''):
                                h.update(chunk)
                        return h.digest()
                    if digest(files[name]) != digest(entry):
                        raise ValueError(f'Conflicting copies of {name}')
                    continue
                files[name] = entry
                if re.fullmatch(r'initial.snap\d+.dat.gz',name):
                    with gzip.GzipFile(fileobj=tar.extractfile(entry)) as f:
                        epochs.append((float(f.readline().split(b't=')[1].split()[0]),name))
        def get(name):
            return tar.extractfile(files[name])
        units = dict(re.findall(r'^(\w+)=([0-9.eE+-]+)\s*$',get('initial.conv.sh').read().decode(),re.M))
        time, length, total, star = [float(units[k]) for k in
            ('timeunitsmyr','lengthunitparsec','massunitmsun','mstarunitmsun')]
        if not np.isfinite([time,length,total,star]).all() or min(time,length,total,star)<=0:
            raise ValueError('Bad CMC units')
        epochs = [(abs(t*time-age),t*time,name) for t,name in epochs]
        if not epochs or min(epochs)[0]>tolerance:
            raise ValueError('No matching snapshot')
        _,end,name = min(epochs)
        esc = main_sequence(get('initial.esc.dat'),star,((end-duration)/time,end/time))
        dyn = get('initial.dyn.dat')
        dyn.readline()
        idx = columns(dyn.readline(),'t M r_h')
        t,m,r = np.loadtxt(dyn,usecols=idx,unpack=True)
        with gzip.GzipFile(fileobj=get(name)) as f:
            f.readline()
            gc = main_sequence(f)
    info = radius_fit(t*time,m*total,r*length,end,duration)
    g,ng = slope(gc,*bounds,minimum)
    e,ne = slope(esc,*bounds,minimum)
    return dict(info, alpha_gc=g, alpha_esc=e, escape_slope_offset=e-g,
                n_gc=ng,n_esc=ne, mass_range_msun=bounds, age_myr=end,window_myr=duration,
                snapshot=name,source_sha256=sha256_file(path),source=str(path),
                scope='All recorded CMC MS ejections, binary components counted individually. Conditional only.')



def match(models, target, scales, max_distance):
    """One joint delta/eta pair per independent archive. Scales are explicit, not priors."""
    scales = np.asarray(scales, float)
    if scales.shape != (3,) or not np.isfinite([*scales,max_distance]).all() or min(*scales,max_distance)<=0:
        raise ValueError('Specify positive log-mass, log-radius, slope tolerances and support limit')
    if len({m['source_sha256'] for m in models}) != len(models):
        raise ValueError('Repeated CMC archive')
    accepted = []
    for m in models:
        dx = np.array([np.log(m['mass_msun']/target['mass_msun']),
                       np.log(m['half_mass_radius_pc']/target['half_mass_radius_pc']),
                       m['alpha_gc']-target['alpha_gc']])
        d = float(np.linalg.norm(dx/scales))
        if d <= max_distance:
            accepted.append(dict(m,distance=d))
    if not accepted:
        raise ValueError('No supported CMC match. Keep the original population scenarios.')
    d2 = np.square([m['distance'] for m in accepted])
    weights = np.exp(-.5*(d2-d2.min()))
    for m,w in zip(accepted,weights/weights.sum()):
        m['similarity_weight'] = float(w)
    return accepted


def prepare_pair(model, config, cluster, iso, reference, html, out):
    from empirical_population import prepare, measured_constraint
    original = config.get('mass_evolution',{})
    if config['name'] != cluster or original.get('mode') != 'linear_escape':
        raise ValueError('Need matching coupled dynamics')
    if list(model['mass_range_msun']) != measured_constraint(html,cluster)['measured_mass_range_msun']:
        raise ValueError('Different measured mass interval')
    pair = {k:model[k] for k in ('source_sha256','age_myr','window_myr','escape_slope_offset','radius_eta')}
    prior = prepare(cluster,iso,reference,html,out,offset=pair['escape_slope_offset'])
    for path in map(Path,prior['response_configs']):
        spec=json.loads(path.read_text(encoding='utf8'))
        spec['cmc_pair']=pair
        path.write_text(json.dumps(spec,indent=2),encoding='utf8')
    evolution=dict(original,radius_eta=pair['radius_eta'],
                   source_description='CMC conditional power-law radius. Original mass conversion retained.')
    prior.update(cmc_pair=pair,interpretation='Conditional CMC offset at all quadrature nodes. No model averaging.')
    write(out/'population_prior.json',prior)
    write(out/'adopted_dynamics.json',dict(config,cmc_pair=pair,mass_evolution=evolution))
    write(out/'cmc_model.json',model)


def write(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf8')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path,nargs='+')
    p.add_argument('--age-myr',type=float,required=True)
    p.add_argument('--window-myr',type=float,required=True)
    p.add_argument('--range-msun',nargs=2,type=float)
    p.add_argument('--min-stars',type=int,default=50)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--config',type=Path)
    p.add_argument('--html',type=Path)
    p.add_argument('--isochrone',type=Path)
    p.add_argument('--reference',type=Path)
    p.add_argument('--scales',nargs=3,type=float)
    p.add_argument('--max-distance',type=float)
    a=p.parse_args()
    bounds=a.range_msun
    if a.config:
        from empirical_population import measured_constraint
        if not all((a.html,a.isochrone,a.reference,a.scales,a.max_distance)) or bounds:
            p.error('Matching needs html, isochrone, reference, scales and max-distance. Range comes from HTML.')
        cfg=json.loads(a.config.read_text(encoding='utf-8-sig'))
        mf=measured_constraint(a.html,cfg['name'])
        bounds=mf['measured_mass_range_msun']
    if not bounds or not (0<a.window_myr<a.age_myr) or a.min_stars<2:
        p.error('Need a valid age, window, mass interval and sample size')
    models=[]
    rejected=[]
    for path in a.archive:
        try:
            models.append(read_model(path,a.age_myr,a.window_myr,bounds,a.min_stars))
        except (ValueError, KeyError, OSError, EOFError, tarfile.TarError) as error:
            rejected.append(dict(source=str(path),reason=str(error)))
    if not models:
        raise ValueError(f'No usable CMC archives: {rejected}')
    a.out.mkdir(parents=True,exist_ok=False)
    write(a.out/'models.json',models)
    write(a.out/'rejected.json',rejected)
    if a.config:
        pairs=match(models,dict(cfg,alpha_gc=mf['slope_mean']),a.scales,a.max_distance)
        write(a.out/'matches.json',dict(scales=a.scales,max_distance=a.max_distance,pairs=pairs))
        for i,m in enumerate(pairs):
            prepare_pair(m,cfg,cfg['name'],a.isochrone,a.reference,a.html,a.out/f'pair_{i}')


if __name__=='__main__':
    main()
