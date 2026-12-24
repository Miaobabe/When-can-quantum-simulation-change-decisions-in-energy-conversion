import numpy as np
from scipy.optimize import minimize
def response_fit(matrix, observed):
    """Fit A @ p to observations with only p>=0, sum(p)=1; no sector constraint."""
    observed=np.asarray(observed,dtype=float)
    matrix=np.asarray(matrix,dtype=float)
    def fun(p):
        residual=matrix@p-observed
        return float(residual@residual),2*matrix.T@residual
    fit=minimize(fun,observed,method='SLSQP',jac=True,bounds=[(0,1)]*16,
                 constraints=[dict(type='eq',fun=lambda p:p.sum()-1,jac=lambda p:np.ones(16))],
                 options={'ftol':1e-12,'maxiter':200})
    if not fit.success or abs(fit.x.sum()-1)>1e-7 or fit.x.min() < -1e-8:
        raise RuntimeError('Constrained response inversion failed.')
    return fit.x
