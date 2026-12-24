import numpy as np
from .core import *
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)

SDG=np.diag([1,-1j])

def tensor4(a):return np.kron(np.kron(np.kron(a,a),a),a)

BASIS=np.array([np.eye(16),tensor4(H),tensor4(H@SDG)])

GRID=np.linspace(-np.pi,np.pi,4096,endpoint=False)

FIT={}

for degree in (1,2):
    angles=np.linspace(-np.pi,np.pi,2*degree+1,endpoint=False)
    k=np.arange(-degree,degree+1)
    FIT[degree]=(angles,(np.exp(-1j*k[:,None]*angles[None,:]).T@np.exp(1j*k[:,None]*GRID[None,:])/len(angles)).real)
def compact_prob(theta,omega):
    theta,omega=np.broadcast_arrays(theta,omega)
    c,s=np.cos(omega/2),np.sin(omega/2)
    a,b=np.cos(theta/2),np.sin(theta/2)
    psi=np.zeros(theta.shape+(16,),complex)
    psi[...,9]=c*c*a+s*s*b
    psi[...,10]=c*s*(a-b)
    psi[...,5]=c*s*(a-b)
    psi[...,6]=s*s*a+c*c*b
    rotated=np.einsum('bij,...j->...bi',BASIS,psi)
    p=np.abs(rotated)**2
    return p/p.sum(axis=-1,keepdims=True)

def verify():
    rng=np.random.default_rng(71129);maximum=0.;fit_maximum=0.
    pairs=list(rng.uniform(-4*np.pi,4*np.pi,(40,2)))+[(0,0),(np.pi,0),(np.pi,np.pi),(0,np.pi/2)]
    for theta,omega in pairs:
        p=compact_prob(theta,omega)
        for i,b in enumerate(BASES):
            maximum=max(maximum,float(np.max(np.abs(p[i]-probabilities(render(theta,omega,b))))))
    for degree in (1,2):
        angles,fit=FIT[degree]
        for values in rng.normal(size=(20,len(angles))):
            chosen=float(GRID[np.argmin(values@fit)])
            expected=periodic_min(angles,values,degree)
            fit_maximum=max(fit_maximum,abs(chosen-expected))
    if maximum>1e-12 or fit_maximum>1e-12:raise ValueError('Native simulator/optimizer cross-check failed')
    return dict(native_probability_max_error=maximum,production_minimizer_max_angle_error=fit_maximum,
                parameter_pairs=len(pairs),basis_checks=3*len(pairs))

def statistics(a):
    a=np.asarray(a,float);q=np.quantile(a,[.025,.5,.975])
    return dict(mean=float(a.mean()),sd=float(a.std(ddof=1)),p025=float(q[0]),
                median=float(q[1]),p975=float(q[2]))
