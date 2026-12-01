"""Statistical primitives for the reconstructed reproducibility workflow."""
from __future__ import annotations
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

VOLUMES = ['SPV','RKV','LKV','LVV','PNV','RAGV','LAGV']
INDICES = ['SPI','RKI','LKI','LVI','PNI','RAGI','LAGI']
FEATURES = VOLUMES + INDICES
KEY_FEATURES = ['SPV','SPI','RAGV','RAGI','LAGV','LAGI']
ENDPOINTS = ['OS','PFS']

def derive_features(d):
    d = d.copy()
    for col in ['height_cm','weight_kg'] + VOLUMES:
        d[col] = pd.to_numeric(d[col], errors='raise')
        if (d[col].dropna() <= 0).any() or not np.isfinite(d[col].dropna()).all():
            raise ValueError(f'{col}: measurements must be finite and positive')
    d['BSA'] = np.sqrt(d.height_cm*d.weight_kg/3600)
    d['BMI'] = d.weight_kg/(d.height_cm/100)**2
    for v, idx in zip(VOLUMES, INDICES):
        d[idx] = d[v]/d.BSA
    return d

def bh(p):
    p = np.asarray(p,dtype=float); out = np.full(len(p),np.nan); ok=np.isfinite(p)
    if ok.any(): out[ok] = multipletests(p[ok], method='fdr_bh')[1]
    return out

def high_group(x, cutoff):
    return pd.Series(np.where(x.isna(),np.nan,np.where(x>cutoff,1.,0.)),index=x.index)

def logrank(t,e,g):
    """Two-sided two-group log-rank test; ties handled through risk set counts."""
    t,e,g = map(np.asarray,(t,e,g))
    if set(np.unique(g)) != {0,1} or e.sum()==0: return np.nan,np.nan
    u=v=0.
    for time in np.unique(t[e==1]):
        risk=t>=time; death=(t==time)&(e==1); n=int(risk.sum()); d=int(death.sum()); n1=int((risk&(g==1)).sum())
        if n<1: continue
        u += (death&(g==1)).sum()-d*n1/n
        if n>1: v+= d*(n-d)*n1*(n-n1)/(n*n*(n-1))
    if v<=0: return np.nan,np.nan
    x=u*u/v
    return float(x),float(stats.chi2.sf(x,1))

def km(t,e):
    """Product-limit estimator; Greenwood variance, log-transformed 95% CI bounded [0,1]."""
    t=np.asarray(t,float); e=np.asarray(e,int)
    s=1.; gw=0.; rows=[(0.,len(t),0,0,1.,0.,1.,1.)]
    for ti in np.unique(t):
        n=int((t>=ti).sum()); d=int(((t==ti)&(e==1)).sum()); c=int(((t==ti)&(e==0)).sum())
        if d:
            s*=1-d/n
            if n>d: gw+=d/(n*(n-d))
        se=s*np.sqrt(gw) if s>0 else 0.
        lo=max(0.,s*np.exp(-1.95996398454*np.sqrt(gw))) if s>0 else 0.
        hi=min(1.,s*np.exp(1.95996398454*np.sqrt(gw))) if s>0 else 0.
        rows.append((ti,n,d,c,s,se,lo,hi))
    return pd.DataFrame(rows,columns=['time','at_risk','events','censored','survival','se','lower','upper'])

def km_at(curve, time, t):
    # Do not extrapolate beyond the last observation.
    if len(t)==0 or max(t)<time: return {k:np.nan for k in ['survival','se','lower','upper']}
    row=curve.loc[curve.time<=time].iloc[-1]
    return {k:float(row[k]) for k in ['survival','se','lower','upper']}

def fit_cox(t,e,X,strata=None):
    """No intercept. Return failures explicitly rather than inventing estimates."""
    X=np.asarray(X,float); t=np.asarray(t,float); e=np.asarray(e,int)
    if X.ndim==1: X=X[:,None]
    if len(t)<3 or e.sum()==0 or X.shape[1]==0 or np.linalg.matrix_rank(X)<X.shape[1]:
        raise ValueError('No events, insufficient observations or rank-deficient design')
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        fit=PHReg(t,X,status=e,strata=strata,ties='efron').fit(disp=0)
    if any('converg' in str(w.message).lower() or 'overflow' in str(w.message).lower() for w in caught):
        raise ValueError('Cox convergence/numerical warning: '+ '; '.join(str(w.message) for w in caught))
    if not np.isfinite(fit.params).all() or not np.isfinite(fit.bse).all() or (fit.bse<=0).any():
        raise ValueError('Non-finite coefficients or invalid standard errors')
    return fit

def hr_summary(fit,j=-1):
    b=float(fit.params[j]); se=float(fit.bse[j]); z=b/se
    if max(abs(b+1.96*se),abs(b-1.96*se))>700: raise ValueError('Unstable HR interval')
    return dict(beta=b,se=se,HR=np.exp(b),CI_lower=np.exp(b-1.95996398454*se),CI_upper=np.exp(b+1.95996398454*se),p=2*stats.norm.sf(abs(z)))

class Design:
    """Encode continuous/categorical covariates using training data only; reject unseen levels."""
    def __init__(self, train, numeric, categorical):
        self.numeric=list(numeric); self.categorical=list(categorical)
        self.means={c:float(train[c].mean()) for c in numeric}
        self.scales={c:float(train[c].std(ddof=1)) for c in numeric}
        self.levels={c:sorted(train[c].astype(str).unique()) for c in categorical}
        self.columns=[c for c in numeric if np.isfinite(self.scales[c]) and self.scales[c]>0]
        self.columns += [f'{c}={v}' for c in categorical for v in self.levels[c][1:]]
    def transform(self,d):
        a={c:(d[c].to_numpy(float)-self.means[c])/self.scales[c] for c in self.numeric if c in self.columns}
        for c in self.categorical:
            vals=d[c].astype(str)
            if not set(vals.unique()).issubset(self.levels[c]): raise ValueError(f'{c}: unseen evaluation category')
            for v in self.levels[c][1:]: a[f'{c}={v}']=(vals==v).to_numpy(float)
        return np.column_stack([a[c] for c in self.columns]) if self.columns else np.empty((len(d),0))
