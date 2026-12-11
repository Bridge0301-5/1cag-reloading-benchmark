"""Batched exact R24 Tiny56 force matching on supplied frozen geometry."""
import numpy as np
class TinyBatch:
    def __init__(self,z,jac,views,scale,free,target,force_scale):
        self.z=np.asarray(z).reshape(len(z),-1,5);self.N=len(z);self.views=np.asarray(views).reshape(-1,4);self.free=np.asarray(free)
        self.J=(np.asarray(jac)/np.asarray(scale)[None,None,None,:,None,None]).reshape(self.N,-1,5,4,3)
        self.target=np.asarray(target)[:,free];assert np.isfinite(self.target).all()
        self.fs=float(force_scale);self.dest=(np.arange(self.N)[:,None,None]*88+self.views[None]).ravel();self.count=self.target.size
        self.prior=np.r_[np.full(48,2.),np.full(8,2.5)]
    def evaluate(self,theta,lam=0.,gradient=True):
        W=theta[:40].reshape(5,8);bias=theta[40:48];v=theta[48:]
        h=np.tanh(self.z@W+bias);t=1-h*h;g=(t*v)@W.T
        local=-.5*np.einsum('npf,npfkc->npkc',g,self.J)
        force=np.stack([np.bincount(self.dest,weights=local[...,k].ravel(),minlength=self.N*88) for k in range(3)],axis=1).reshape(self.N,88,3)
        err=force[:,self.free]-self.target;mse=float(np.mean(err**2)/self.fs**2);penalty=float(lam*np.mean((theta/self.prior)**2))
        grad=None
        if gradient:
            adjF=np.zeros_like(force);adjF[:,self.free]=2*err/(self.count*self.fs**2)
            adj=-.5*np.einsum('npkc,npfkc->npf',adjF[:,self.views],self.J)
            zz=self.z.reshape(-1,5);cc=adj.reshape(-1,5);hh=h.reshape(-1,8);tt=t.reshape(-1,8);s=cc@W
            a=-2*hh*tt*v*s
            gW=cc.T@(tt*v)+zz.T@a;gb=a.sum(axis=0);gv=(tt*s).sum(axis=0)
            grad=np.r_[gW.ravel(),gb,gv]+2*lam*theta/(56*self.prior**2)
        return mse+penalty,grad,dict(force_mse=mse,penalty=penalty,force=force,correction_force_RMS=float(np.sqrt(np.mean(force[:,self.free]**2))),max_correction_component=float(abs(force[:,self.free]).max()),max_abs_parameter=float(abs(theta).max()))
