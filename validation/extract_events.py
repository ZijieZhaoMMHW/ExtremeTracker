"""Select two compact cross-boundary tracks from one-based sparse NetCDF archives."""
from pathlib import Path
from argparse import ArgumentParser
from netCDF4 import Dataset
import numpy as np
from scipy.io import savemat

def export(path, llc):
    name = 'llc' if llc else 'lonlat'
    keys = ['i','j'] + (['tile'] if llc else []) + ['depth','time']
    with Dataset(path) as nc:
        nc.set_auto_mask(False)
        starts = nc['track_start'][:]
        counts = nc['track_count'][:]
        days = nc['duration'][:]
        for start in range(0,len(counts),5000):
            stop = min(start+5000,len(counts))
            base = int(starts[start])
            end = int(starts[stop-1]+counts[stop-1])
            boundary = nc['tile' if llc else 'i'][base:end]
            for j in range(start,stop):
                if not (5<=days[j]<=12 and 12<=counts[j]<=800):
                    continue
                i0 = int(starts[j])
                i1 = i0+int(counts[j])
                b = boundary[i0-base:i1-base]
                if (llc and b.max()==b.min()) or (not llc and (b.min()!=1 or b.max()!=720)):
                    continue
                a = np.stack([nc[k][i0:i1] for k in keys],axis=1).astype(np.int64)
                if not (1<=np.ptp(a[:,-2])<=4 and np.ptp(a[:,-1])+1==days[j]):
                    continue
                dims = [90,90,13] if llc else [720,360]
                dims += [int(np.ptp(a[:,-2]))+1,int(days[j])]
                origin = a.min(axis=0)
                a[:,-2:] -= origin[-2:]-1
                idx = 1+np.ravel_multi_index((a-1).T,tuple(dims),order='F')
                assert len(np.unique(idx))==counts[j]
                source_id = int(nc['track_id'][j])
                out = Path(__file__).resolve().parents[1]/'test'/'fixtures'/('event_'+name+'.mat')
                savemat(out,dict(dims=dims,indices=np.sort(idx),first_depth=origin[-2],
                       first_day=origin[-1],track_id=source_id,archive=Path(path).name),
                       do_compression=True)
                print(name,source_id,dims,origin[-2:],len(idx))
                return
    raise ValueError('No suitable event found')

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('lonlat')
    p.add_argument('llc')
    args=p.parse_args()
    export(args.lonlat,False)
    export(args.llc,True)
