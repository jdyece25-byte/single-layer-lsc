"""128 grid designs and 91 intact fits shared by every optical target, without peak screening."""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import qmc
ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data"
SEED, SOBOL, DIRECT = 20261217, 128, 91
COUNT = SOBOL + DIRECT
LEVELS = [np.arange(4,39,2)/10, np.arange(1,16)*.04,
          .125*2**np.arange(6), .02*2**np.arange(5)]
MIX = np.array([(a,b,10-a-b) for a in range(1,9) for b in range(1,10-a)]+[(1,1,1)])
GAPS = np.arange(4,25,2)/10


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, header, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)
    tmp.replace(path)


def grid():
    u = qmc.Sobol(d=14, scramble=True, seed=SEED, bits=30).random_base2(7)
    def pick(values, i):
        return values[(u[:, i]*len(values)).astype(int)]
    raw = np.stack([pick(v,i) for i,v in enumerate(LEVELS*3)],1).reshape(SOBOL,3,4)
    order = raw[:,:,0].argsort(kind='stable')
    theta = np.take_along_axis(raw, order[:,:,None], 1).reshape(SOBOL,12)
    mix = np.take_along_axis(pick(MIX,12),order,1)
    gap = pick(GAPS,13)
    x = np.c_[np.log(theta), np.log(mix[:,:2]/mix[:,2:]), gap]
    if not np.isfinite(x).all() or np.unique(x[:,:14],axis=0).shape!=(SOBOL,14):
        raise ValueError('Expected 128 distinct optical designs')
    return x, theta, mix/mix.sum(axis=1,keepdims=True)


def generate():
    x, theta, mix = grid()
    rows = read(INPUT/'fc3_91.csv')
    ids = [int(r['curve']) for r in rows]
    if ids != [i for i in range(1,93) if i != 89]:
        raise ValueError("Incorrect fit identifiers")
    keys = [f'{k}_{j}' for j in (1,2,3) for k in ('origin_eV','spacing_eV','S','sigma_eV')]
    fitted = np.array([[float(r[k]) for k in keys] for r in rows])
    ratios = np.array([[float(r[k]) for k in ('log_q1_q3','log_q2_q3')] for r in rows])
    if np.any(fitted<=0) or np.any(np.diff(fitted[:,::4],axis=1)<0):
        raise ValueError("Invalid fitted spectra")
    weights = np.exp(np.c_[ratios,np.zeros(DIRECT)])
    weights /= weights.sum(axis=1,keepdims=True)
    gaps = np.random.default_rng(SEED).permutation(np.resize(GAPS,DIRECT))
    values = np.vstack((x,np.c_[np.log(fitted),ratios,gaps]))
    if values.shape!=(COUNT,15) or not np.isfinite(values).all() or len(np.unique(values[:,:14],axis=0))!=COUNT:
        raise ValueError("Expected 219 distinct initial spectra")
    return values, np.vstack((theta,fitted)), np.vstack((mix,weights)), ids


def export(folder):
    x, theta, mix, ids = generate()
    fields=[f'{name}_{j}' for j in (1,2,3) for name in ('E00_eV','Delta_eV','S','sigma_eV')]
    write(folder/'starts219.csv',['rank','source','curve',*fields,'q1','q2','q3','Eg_eV'],
          ([i,'Sobol' if i<SOBOL else 'FC3','' if i<SOBOL else ids[i-SOBOL],
            *theta[i],*mix[i],x[i,-1]] for i in range(COUNT)))
    return x
