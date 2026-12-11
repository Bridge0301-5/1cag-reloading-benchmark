"""Recompute archived force scores on deposited coordinates. No fit or rollout."""
from pathlib import Path
import csv,json
import numpy as np
from energy_kernels import features,smooth_descriptors,potential,assemble_force
HERE=Path(__file__).resolve().parent
def loadnp(p):
    with np.load(p,allow_pickle=False) as a: return {k:a[k] for k in a.files}
def p0(x,top,params,rest):
    f=np.zeros_like(x,dtype=float)
    for kind in ('stretch','bend','torsion','interchain'):
        ids=top[kind+'_ids']
        v,dv=features(x,ids,kind)
        d=v-(rest if kind=='stretch' else top[kind+'_ref'])
        du=params[kind]*(np.sin(d) if kind=='torsion' else d)
        np.add.at(f,ids.ravel(),(-du[:,None,None]*dv).reshape(-1,3))
    return f
def main():
    top=loadnp(HERE/'data/topology.npz'); params=json.loads((HERE/'data/physical_parameters.json').read_text())['parameters']
    data=loadnp(HERE/'data/force_frames.npz'); free=top['free_nodes_0based']
    scores=list(csv.DictReader((HERE/'data/archived_static_scores.csv').open(encoding='utf-8-sig')))
    assert len(data['xyz'])==750 and data['labels'].shape==(750,79,3)
    fixed=loadnp(HERE/'fixed/geometry.npz')
    seeds=[potential('tiny56',np.load(f)) for f in [HERE/'fixed/Tiny56.npy',*sorted((HERE/'fixed').glob('Tiny56_seed*.npy'))]]
    fx=[]; errors=[];records=0
    for fold in range(1,6):
        root=HERE/'folds'/f'fold{fold}'; geom=loadnp(root/'geometry.npz')
        held=np.flatnonzero(data['pair']==fold)
        models={}
        for meta in sorted(root.glob('N*.json')):
            item=json.loads(meta.read_text())
            np.testing.assert_array_equal(item['held_frames'],held)
            assert not set(item['train_frames']).intersection(held)
            key=(item['model'],item['n_train'],item['design'])
            weights=np.load(meta.with_suffix('.npy')) if meta.with_suffix('.npy').exists() else np.load(meta.with_suffix('.rejected.npz'))['theta']
            models[key]=potential('tiny56' if key[0]=='Tiny56' else 'polynomial19',weights)
        parts={k:[] for k in ['P0',*models]}
        for i in held:
            x=data['xyz'][i]; target=data['labels'][i]
            f=p0(x,top,params,geom['rest'])[free]
            raw,j=smooth_descriptors(x,geom['views'],.05)
            geo=dict(jac=j,views=geom['views'],scale=geom['scale'])
            z=(raw-geom['center'])/geom['scale']
            parts['P0'].append(np.mean((f-target)**2))
            for key,model in models.items():
                _,dg=model.value_gradient(z)
                parts[key].append(np.mean((f+assemble_force(dg,geo)[free]-target)**2))
            if fold==3:
                np.testing.assert_array_equal(fixed['views'],geom['views'])
                f_fixed=p0(x,top,params,fixed['rest'])[free]
                geo_fixed=dict(jac=j,views=fixed['views'],scale=fixed['scale'])
                z_fixed=(raw-fixed['center'])/fixed['scale']
                row=[np.mean((f_fixed-target)**2)]
                for model in seeds:
                    _,dg=model.value_gradient(z_fixed); corr=assemble_force(dg,geo_fixed)[free]
                    row.append(np.mean((f_fixed+corr-target)**2))
                fx.append(row)
        for s in (a for a in scores if int(a['fold'])==fold):
            key='P0' if s['model']=='P0' else (s['model'],int(s['n_train']),s['design'])
            calc=np.mean(parts[key]); ref=float(s['diagnostic_static_MSE'])
            np.testing.assert_allclose(calc,ref,rtol=5e-11,atol=1e-6)
            records+=1;errors.append(abs(calc-ref))
    m=np.mean(fx,axis=0)
    gain=100*(1-m[1:].mean()/m[0])
    assert round(gain,2)==11.71
    print(f'{records} archived held-out force-score rows verified (including rejected-fit diagnostic); max |difference| = {max(errors):.6g} (kJ/mol/nm)^2.')
    print('Fixed Tiny56, three-seed mean, Pair 3 development force-MSE improvement vs fixed P0: %.6f%%.' % gain)
if __name__=='__main__': main()
