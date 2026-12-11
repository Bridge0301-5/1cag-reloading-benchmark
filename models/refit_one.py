"""Optional reproduction of ONE stored grouped static fit; writes no files."""
import argparse, json
import numpy as np
from verify_static import HERE,loadnp,p0
from energy_kernels import smooth_descriptors,force_basis,initial_parameters,Adam
from tiny_backend import TinyBatch

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fold',type=int,choices=range(1,6),required=True)
    p.add_argument('--frames',type=int,choices=[16,48],required=True)
    p.add_argument('--design',choices=['one','four'],required=True)
    p.add_argument('--family',choices=['p19','tiny'],required=True)
    a=p.parse_args()
    root=HERE/'folds'/f'fold{a.fold}'; f=root/f'N{a.frames}_{a.design}_{a.family}.json'
    m=json.loads(f.read_text()); g=loadnp(root/'geometry.npz'); d=loadnp(HERE/'data/force_frames.npz')
    t=loadnp(HERE/'data/topology.npz')
    params=json.loads((HERE/'data/physical_parameters.json').read_text())['parameters']
    free=t['free_nodes_0based'];ids=m['train_frames'];target=np.zeros((len(ids),88,3));z=[];jac=[]
    assert a.fold not in d['pair'][ids]
    for j,i in enumerate(ids):
        x=d['xyz'][i]
        target[j,free]=d['labels'][i]-p0(x,t,params,g['rest'])[free]
        raw,der=smooth_descriptors(x,g['views'],.05);jac.append(der);z.append((raw-g['center'])/g['scale'])
    fs=np.sqrt(np.mean(target[:,free]**2))
    np.testing.assert_allclose(fs,m['force_scale'],rtol=2e-12)
    z=np.stack(z);jac=np.stack(jac)
    if a.family=='tiny':
        batch=TinyBatch(z,jac,g['views'],g['scale'],free,target,fs)
        opt=Adam(initial_parameters('tiny56',m['seed']),.01)
        for _ in range(m['updates']):
            _,gradient,_=batch.evaluate(opt.theta,m['lambda_'])
            opt.step(gradient)
        theta=opt.theta
    else:
        A=np.stack([force_basis(dict(z=zz,jac=jj,scale=g['scale'],views=g['views']))[free] for zz,jj in zip(z,jac)])
        y=target[:,free].ravel(); divisor=np.sqrt(y.size)*fs
        A=A.reshape(-1,19)/divisor; y=y/divisor
        theta=np.linalg.solve(A.T@A+m['lambda_']/(19*2.5**2)*np.eye(19),A.T@y)
    expected=np.load(f.with_suffix('.npy')) if f.with_suffix('.npy').exists() else np.load(f.with_suffix('.rejected.npz'))['theta']
    print(f'Maximum absolute weight difference from archived fit: {np.max(np.abs(theta-expected)):.10g}')
    print('Archived status:',m['status'])
if __name__=='__main__': main()
