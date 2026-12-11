import numpy as np
from scipy.linalg import expm
import rod_geometry as base

def forward(initial_pos,initial_edges,centers,time,ref,fit):
    A,B,c,J,D0 = base.operators(initial_pos)
    E = base.edge_matrix(c,ref,fit['eta'])
    G = np.array(fit['section_rate_per_ps'])
    trap=fit['trap_rate']
    H = fit['alpha']*A + fit['beta']*B + E.T@G@E + trap*np.outer(J,J)
    linear = -E.T@G@(initial_edges-ref)+trap*(centers[0]-D0)*J
    assert np.linalg.eigvalsh(H)[0]>-1e-8
    slope=(centers[-1]-centers[0])/(time[-1]-time[0])
    # The archived propagator drives a constant-speed spring from its specified
    # endpoints. Saved centres can contain rounding; do not feed in any AA response.
    aff=np.zeros((17,17))
    aff[:15,:15],aff[:15,15],aff[:15,16]=-H,linear,trap*slope*J
    aff[16,15]=1.
    prop=expm(base.H*aff)
    state=np.zeros(17)
    state[15]=1.
    u=np.zeros((len(time),15))
    for i in range(1,len(time)):
        state=prop@state
        u[i]=state[:15]
    pos=np.tile(initial_pos[None,:,:],(len(time),1,1))
    pos[:,1:]+=u[:,:12].reshape(-1,4,3)
    edges=initial_edges+u[:,12:]
    assert np.min(edges.sum(axis=1,keepdims=True)-2*edges)>0.
    # Directional energy/force check along a synthetic internal displacement.
    v=np.linspace(-.017,.023,15)
    d=np.cos(np.arange(15)); d/=np.linalg.norm(d)
    energy=lambda val:.5*(initial_edges-ref+E@val)@G@(initial_edges-ref+E@val)
    fd=(energy(v+1e-6*d)-energy(v-1e-6*d))/(2e-6)
    analytic=d@E.T@G@(initial_edges-ref+E@v)
    assert abs(analytic-fd) < 1e-8*max(1,abs(analytic))
    return base.geometry(pos, edges)[:,[0,3,4,5]]