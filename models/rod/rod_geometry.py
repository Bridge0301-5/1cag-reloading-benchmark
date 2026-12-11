from pathlib import Path
import itertools, numpy as np
OUT=Path(__file__).resolve().parent
H=.5
def load_inputs():
    streams={}
    with np.load(OUT/"five_node_inputs.npz") as data:
        time=data["time_ps"]
        np.testing.assert_array_equal(time,np.arange(151)*H)
        for phase,p,branch in itertools.product(("original","reload"),range(1,6),("hold","load")):
            stem=f"{phase}_{p}_{branch}_"
            stream={name:data[stem+name] for name in ("pos","edges","center")}
            streams[phase,p,branch]=stream
    return streams,time

def geometry(pos,edges):
    D=np.linalg.norm(pos[:,-1]-pos[:,0],axis=1)
    S5=np.linalg.norm(np.diff(pos,axis=1),axis=2).sum(1)
    return np.column_stack((D,S5,S5-D,edges))

def operators(points):
    span=np.diff(points,axis=0)
    length=np.linalg.norm(span,axis=1)
    tangent=span/length[:,None]
    incidence=np.zeros((4,3,15))
    for j in range(4):
        incidence[j,:,3*j:3*j+3]=np.eye(3)
        if j:
            incidence[j,:,3*(j-1):3*j]=-np.eye(3)
    longitudinal=np.einsum("ij,ijk->ik",tangent,incidence)
    transverse=np.einsum("ijk,ikl->ijl",np.eye(3)-np.einsum("ij,ik->ijk",tangent,tangent),incidence)/length[:,None,None]
    stretch=longitudinal.T@(longitudinal/length[:,None])
    bend=transverse[0].T@transverse[0]/(.5*length[0])
    for j in range(1,4):
        dt=transverse[j]-transverse[j-1]
        bend+=dt.T@dt/(.5*(length[j]+length[j-1]))
    strain=(longitudinal[1]+longitudinal[2])/(length[1]+length[2])
    chord=points[-1]-points[0]
    D0=np.linalg.norm(chord)
    J=np.zeros(15)
    J[9:12]=chord/D0
    return stretch,bend,strain,J,D0

def edge_matrix(strain,ref,b):
    # Each row is the gradient of its own mismatch w.r.t. all 15 coordinates.
    out=-np.outer(ref*b,strain)
    out[:,12:]+=np.eye(3)
    return out