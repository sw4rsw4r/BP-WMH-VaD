"""Additional Anderson-Rubin check of WMH=0, separate from Qhet.

Project the full Gaussian no-pleiotropy confidence region onto WMH, with
nuisance BP effects unrestricted. Uses J degrees of freedom for J SNPs,
NOT J-K. Assumes known SE and covariances and independent instruments.
See https://pubmed.ncbi.nlm.nih.gov/43121052/ and
https://github.com/ash-res/mvmr-weakiv (ordinary AR projection only).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import eigvalsh
from scipy.optimize import minimize, root
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent


def geometry(x,y,C,cut):
    # Outer ellipsoid of {Q <= cut}. Choose weights such that, for every
    # candidate theta, w_i (1+theta'C_i theta) <= 1+theta'B theta.
    B = 1.25*np.median(C,axis=0)
    T = np.linalg.inv(np.linalg.cholesky(B))
    w = 1/np.maximum(1.,np.linalg.eigvalsh(T@C@T.T)[:,-1])
    A = x.T@(x*w[:,None])-cut*B
    T = np.linalg.inv(np.linalg.cholesky(A))
    radius_form = np.linalg.eigvalsh(T@C@T.T)[:,-1]
    rhs = x.T@(y*w)
    center = np.linalg.solve(A,rhs)
    gap = cut-y@(w*y)+center@rhs
    assert gap >= 0
    r = np.sqrt(radius_form*gap)
    return center, r


def norm_c(d,C):
    return np.sqrt(np.einsum("i,nij,j->n",d,C,d))


def parts(t,x,y,C):
    u = C@t
    v = 1 + u@t
    e = y - x@t
    z = e/v
    J = x+2*z[:,None]*u
    H = np.einsum("i,ijk->jk",z*z,C)
    grad = -2*(x.T@z+u.T@(z*z))
    return z@e,grad,J,H


def support_check(t,x,y,C,limit):
    # At candidate t, demonstrate Q(t+d)-Q(t)>=grad_Q(t)'d on the
    # relevant sublevel set. See README for the remainder identity.
    center,r = geometry(x,y,C,limit)
    upper = 1+(norm_c(center,C)+r)**2
    _,_,J,H = parts(t,x,y,C)
    z = (y-x@t)/(1+(C@t)@t)
    maxnorm = norm_c(center-t,C)+r
    V = np.einsum("i,ijk->jk",(z*maxnorm)**2,C)
    D = np.sqrt(eigvalsh(V,H)[-1])
    lower = np.sqrt(eigvalsh(J.T@(J/upper[:,None]),H)[0])
    assert lower-D > 1, (lower,D)
    return lower-D


def argmin(x,y,C):
    obj = lambda t: parts(t,x,y,C)[:2]
    start = np.linalg.lstsq(x,y,rcond=None)[0]
    f = minimize(obj,start,method="BFGS",jac=True)
    t = root(lambda b:obj(b)[1],f.x,tol=1e-11).x
    q,g = obj(t)
    assert np.max(abs(g)) < 1e-7
    support_check(t,x,y,C,q)
    return t,q


def analyze(x,y,C):
    # With the WMH coefficient set to zero, exposure-error correlations
    # involving WMH disappear. Minimize over the remaining BP coefficients.
    nuisance, q0 = argmin(x[:,:-1],y,C[:,:-1,:-1])
    J = len(y)
    limit = chi2.ppf(.95,J)
    center,q = argmin(x,y,C)
    assert q < limit, "Empty projected confidence set"
    ends = []
    for direction in (1,-1):
        def feasible(b):
            return limit-parts(b,x,y,C)[0]
        start = minimize(lambda b:direction*b[-1],center,method="SLSQP",
                         constraints=[dict(type="ineq",fun=feasible)],
                         options={"ftol":1e-10,"maxiter":500}).x

        def boundary(t):
            stat,g,*_ = parts(t,x,y,C)
            return np.r_[g[:-1], stat-limit]

        t = root(boundary,start,tol=1e-11).x
        assert np.max(abs(boundary(t)))<1e-7
        assert direction*parts(t,x,y,C)[1][-1] < 0
        support_check(t,x,y,C,limit)
        ends.append(t[-1])
    assert ends[0]<center[-1]<ends[1]
    assert (ends[0] <= 0 <= ends[1]) == (q0<=limit)
    return dict(n=J,q0=q0,df=J,p_projected=chi2.sf(q0,J),critical=limit,
                q_min=q,log_lo=ends[0],log_hi=ends[1],OR_lo=np.exp(ends[0]),
                OR_hi=np.exp(ends[1]))


def run():
    m = pd.read_table(HERE.parent/"results/matrices.tsv").query("grid=='full'")
    rows=[]
    for model,d in m.groupby("model",sort=False):
        exposures = model.split("+")+["WMH"]
        for release in ["R12","R13"]:
            sy=d["s"+release].to_numpy()
            x=d[exposures].to_numpy()/sy[:,None]
            sx=d[["s"+t for t in exposures]].to_numpy()/sy[:,None]
            y=d[release].to_numpy()/sy
            for rho in [0.,.045]:
                corr=np.full((len(exposures),len(exposures)),rho)
                if len(exposures)==3:
                    corr[0,1]=corr[1,0]=.5
                np.fill_diagonal(corr,1.)
                C=sx[:,:,None]*corr*sx[:,None,:]
                check=analyze(x,y,C)
                rows.append(dict(model=model,release=release,rho_bp_wmh=rho,
                                 rho_bp_bp=.5 if len(exposures)==3 else np.nan,
                                 **check))
    tab=pd.DataFrame(rows)
    tab.to_csv(HERE/"ar_projection.tsv",sep="\t",index=False)
    print(tab.round(5).to_string(index=False))


if __name__=="__main__":
    run()
