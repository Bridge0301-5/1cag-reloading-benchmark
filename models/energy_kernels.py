"""Analytic coordinate and energy/force kernels extracted from the numerical implementation. Units nm and kJ/mol."""
import numpy as np

def sub(a,b): return a[0]-b[0], a[1]-b[1]

def dot(a,b):
    return np.sum(a[0]*b[0],axis=1), np.einsum('mci,mc->mi',a[1],b[0])+np.einsum('mc,mci->mi',a[0],b[1])

def scale(s,a):
    return s[0][:,None]*a[0], s[1][:,None,:]*a[0][:,:,None]+s[0][:,None,None]*a[1]

def cross(a,b):
    d=np.cross(a[1].transpose(0,2,1),b[0][:,None,:])+np.cross(a[0][:,None,:],b[1].transpose(0,2,1))
    return np.cross(a[0],b[0]),d.transpose(0,2,1)

def norm(a):
    v=np.linalg.norm(a[0],axis=1)
    if np.any(v<1e-12): raise ValueError('Degenerate local geometry')
    return v, np.einsum('mc,mci->mi',a[0],a[1])/v[:,None]

def unit(a):
    n,dn=norm(a)
    return scale((1/n,-dn/n[:,None]**2),a)

def atan2(y,x):
    den=x[0]**2+y[0]**2
    if np.any(den<1e-24): raise ValueError('Undefined angle')
    return np.arctan2(y[0],x[0]),(x[0][:,None]*y[1]-y[0][:,None]*x[1])/den[:,None]

def features(x,ids,kind):
    """Return invariant scalar per term and its local analytic Jacobian."""
    p=x[ids]; m,n,_=p.shape
    dp=np.broadcast_to(np.eye(n*3).reshape(n,3,n*3),(m,n,3,n*3))
    a=[(p[:,i],dp[:,i]) for i in range(n)]
    if kind in ('stretch','interchain'): z=norm(sub(a[1],a[0]))
    elif kind=='bend':
        u,v=sub(a[0],a[1]),sub(a[2],a[1])
        z=atan2(norm(cross(u,v)),dot(u,v))
    elif kind=='torsion':
        b0,h,b2=sub(a[0],a[1]),unit(sub(a[2],a[1])),sub(a[3],a[2])
        v=sub(b0,scale(dot(b0,h),h)); w=sub(b2,scale(dot(b2,h),h))
        z=atan2(dot(cross(h,v),w),dot(v,w))
    else: raise ValueError(kind)
    return z[0],z[1].reshape(m,n,3)

def scalar_add_constant(a,c):return a[0]+c,a[1]

def scalar_multiply(a,b):return a[0]*b[0],a[1]*b[0][:,None]+b[1]*a[0][:,None]

def scalar_sqrt(a):
    v=np.sqrt(a[0]);return v,a[1]/(2*v[:,None])

def scalar_divide(a,b):return a[0]/b[0],a[1]/b[0][:,None]-a[0][:,None]*b[1]/b[0][:,None]**2

def smooth_descriptors(x,views,eta=.05):
    """[distance,cos_left,cos_right,C_eta,S_eta] with full coordinate Jacobian.

    u=(r0-r1)/|r0-r1|, h=(r2-r1)/|r2-r1|, t=(r3-r2)/|r3-r2|.
    v=u-(u.h)h, w=t-(t.h)h; D=sqrt((v.v+eta²)(w.w+eta²)).
    C_eta=(v.w)/D; S_eta=((h x v).w)/D. No atan2 or normalized plane normal.
    """
    x=np.asarray(x,float);views=np.asarray(views,int)
    if x.shape!=(88,3) or not np.isfinite(x).all():raise ValueError('Expected finite CA88 geometry')
    if not np.isfinite(eta) or eta<=0:raise ValueError('Strictly positive fixed eta required')
    ids=views.reshape(-1,4);p=x[ids];n=len(ids)
    dp=np.broadcast_to(np.eye(12).reshape(4,3,12),(n,4,3,12))
    a=[(p[:,i],dp[:,i]) for i in range(4)]
    b0=sub(a[0],a[1]);b1=sub(a[2],a[1]);b2=sub(a[3],a[2])
    distance=norm(b1);u=unit(b0);h=unit(b1);t=unit(b2)
    left=dot(u,h);right0=dot(h,t);right=(-right0[0],-right0[1])
    v=sub(u,scale(left,h));w=sub(t,scale(right0,h))
    A=scalar_add_constant(dot(v,v),eta**2);B=scalar_add_constant(dot(w,w),eta**2)
    D=scalar_sqrt(scalar_multiply(A,B))
    C=scalar_divide(dot(v,w),D);S=scalar_divide(dot(cross(h,v),w),D)
    result=[distance,left,right,C,S]
    raw=np.stack([r[0] for r in result],axis=1).reshape(*views.shape[:2],5)
    jac=np.stack([r[1] for r in result],axis=1).reshape(*views.shape[:2],5,4,3)
    return raw,jac

class TinyEnergy:
    """5 -> 8 tanh -> scalar, 56 parameters. Zero readout reproduces U0.

    Subtract f(0) to choose an energy gauge; this adds no force constraint.
    Fixture weights used by verify_interface.py are NOT trained parameters.
    """
    def __init__(self, W=None, b=None, readout=None):
        # Nonzero hidden features with a zero readout: exact U0 initially,
        # without a symmetry-locked all-zero neural initialization.
        self.W = np.random.default_rng(8059).normal(0, .1, (5, 8)) if W is None else np.asarray(W, float)
        self.b = np.zeros(8) if b is None else np.asarray(b, float)
        self.readout = np.zeros(8) if readout is None else np.asarray(readout, float)
        if self.W.shape != (5, 8) or self.b.shape != (8,) or self.readout.shape != (8,):
            raise ValueError('Wrong network parameter shape')

    def value_gradient(self, z):
        h = np.tanh(z@self.W+self.b)
        e = (h-np.tanh(self.b))@self.readout
        g = ((1-h*h)*self.readout)@self.W.T
        return e, g

class Polynomial19:
    """Five linear and fourteen quadratic terms with the final squared feature omitted."""
    pairs=[(i,j) for i in range(5) for j in range(i,5) if (i,j)!=(4,4)]
    parameter_names=[f'linear_{i}' for i in range(5)]+[f'quadratic_{i}_{j}' for i,j in pairs]

    def __init__(self,theta=None):
        self.theta=np.zeros(19) if theta is None else np.asarray(theta,float)
        if self.theta.shape!=(19,) or not np.isfinite(self.theta).all():
            raise ValueError('Expected 19 finite coefficients')

    @classmethod
    def basis(cls,z):
        value=np.concatenate([z,np.stack([z[...,i]*z[...,j] for i,j in cls.pairs],axis=-1)],axis=-1)
        jac=np.zeros((*z.shape[:-1],5,19));jac[...,:5]=np.eye(5)
        for k,(i,j) in enumerate(cls.pairs,start=5):
            jac[...,i,k]+=z[...,j];jac[...,j,k]+=z[...,i]
        return value,jac

    def value_gradient(self,z):
        val,jac=self.basis(z)
        return val@self.theta,jac@self.theta

def assemble_force(feature_gradient,geo):
    local=-.5*np.einsum('pvf,pvfkc->pvkc',feature_gradient/geo['scale'],geo['jac'])
    f=np.zeros((88,3));np.add.at(f,geo['views'].ravel(),local.reshape(-1,3))
    return f

def unpack_network(theta):
    theta=np.asarray(theta,float)
    if theta.shape!=(56,) or not np.isfinite(theta).all():
        raise ValueError('Expected 56 finite weights')
    return theta[:40].reshape(5,8),theta[40:48],theta[48:56]

def potential(family,theta):
    if family=='polynomial19':return Polynomial19(theta)
    if family=='tiny56':return TinyEnergy(*unpack_network(theta))
    raise ValueError(family)

def force_basis(geo,full20=False):
    z=geo['z']
    if not full20:
        _,g=Polynomial19.basis(z)
    else:
        pairs=[(i,j) for i in range(5) for j in range(i,5)]
        g=np.zeros((*z.shape[:-1],5,20));g[...,:5]=np.eye(5)
        for k,(i,j) in enumerate(pairs,start=5):
            g[...,i,k]+=z[...,j];g[...,j,k]+=z[...,i]
    return np.stack([assemble_force(g[...,k],geo) for k in range(g.shape[-1])],axis=-1)

def initial_parameters(family,seed=240014):
    if family=='polynomial19':return np.zeros(19)
    if family=='tiny56':
        return np.r_[np.random.default_rng(seed).normal(0,.1,40),np.zeros(16)]
    raise ValueError(family)

class Adam:
    """Minimal actual optimization update, not used to produce a scientific fit here."""
    def __init__(self,theta,learning_rate=1e-3):
        self.theta=np.array(theta,float);self.m=np.zeros_like(theta);self.v=np.zeros_like(theta)
        self.t=0;self.lr=learning_rate

    def step(self,gradient):
        if not np.isfinite(gradient).all():raise ValueError('Nonfinite weight gradient')
        self.t+=1;self.m=.9*self.m+.1*gradient;self.v=.999*self.v+.001*gradient**2
        self.theta-=self.lr*(self.m/(1-.9**self.t))/(np.sqrt(self.v/(1-.999**self.t))+1e-8)
        return self.theta.copy()
