#!/usr/bin/env python3
"""Run PSM, Cox, Kaplan-Meier and subgroup analyses."""
import argparse
import json
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
import yaml

from core import Design, ENDPOINTS, FEATURES, KEY_FEATURES, VOLUMES
from core import bh, derive_features, fit_cox, high_group, hr_summary, km, km_at, logrank


def save(df,path):
    pd.DataFrame(df).to_csv(path,index=False,na_rep='NA')


def load(cfg):
    # Validate the cohort schema, derive body-size indices, and check the study split.
    d=pd.read_csv(cfg['input'],dtype={'patient_id':str,'center':str,'cohort':str},na_values=['NA','N/A',''])
    req=['patient_id','cohort','center','sex','age','height_cm','weight_kg','histology','stage','diabetes','hypertension','smoking','drinking','LDH','albumin','NLR','PLR','ECOG','treatment','OS_months','OS_event','PFS_months','PFS_event']+VOLUMES
    # Include explicitly configured covariates and subgroup columns in schema validation.
    required=set(req) | set(cfg["covariates_numeric"]) | set(cfg["covariates_categorical"]) | set(cfg["subgroups"])
    absent=required-{"BMI","BSA"}-set(d)
    if absent: raise ValueError(f'Missing required columns: {sorted(absent)}')
    if d.patient_id.isna().any() or d.patient_id.duplicated().any(): raise ValueError('patient_id must be nonempty and unique across the dataset')
    if set(d.cohort.unique())!={'NSCLC','Healthy'}: raise ValueError('cohort must be NSCLC or Healthy')
    if d.center.isna().any() or d.center.str.strip().ne(d.center).any() or d.center.eq('').any():
        raise ValueError('Missing center or unexpected surrounding whitespace')
    for c in set(cfg['covariates_numeric']+['age','LDH','albumin','NLR','PLR','OS_months','OS_event','PFS_months','PFS_event'])-{'BMI','BSA'}:
        d[c]=pd.to_numeric(d[c],errors='raise')
        if not np.isfinite(d[c].dropna()).all(): raise ValueError(f'{c}: nonfinite')
    d=derive_features(d)
    a=d[d.cohort=='NSCLC'].copy()
    for end in ENDPOINTS:
        if a[[end+'_months',end+'_event']].isna().any().any(): raise ValueError(f'Missing {end} time or event; resolve before analysis')
        if not a[end+'_event'].isin([0,1]).all() or (a[end+'_months']<0).any(): raise ValueError(f'Invalid {end} time/event')
    if ((a.PFS_months>a.OS_months)&(a.OS_event==1)).any():
        raise ValueError("Review PFS dates later than the observed OS death date")
    if cfg.get('expected_counts') and dict(d.cohort.value_counts())!=cfg['expected_counts']:
        raise ValueError('Unexpected cohort counts. Verify exclusions and configuration.')
    if cfg['derivation_center'] not in set(a.center) or a.center.nunique()<2: raise ValueError('Invalid derivation/validation centers')
    expected_centers = cfg.get('expected_nsclc_centers')
    if expected_centers is not None and set(a.center) != set(expected_centers):
        raise ValueError('Unexpected NSCLC center labels')
    expected_derivation = cfg.get('expected_derivation_count')
    if expected_derivation is not None and int(a.center.eq(cfg['derivation_center']).sum()) != expected_derivation:
        raise ValueError('Unexpected derivation cohort size')
    return d,a


def scope(a,cfg,s):
    if s=='pooled': return a
    if s=='validation': return a[a.center!=cfg['derivation_center']]
    if s=='derivation': return a[a.center==cfg['derivation_center']]
    raise ValueError(f'Unknown analysis scope {s}')


def prepare(a,cfg,out):
    b=scope(a,cfg,'derivation'); dest=out/'xtile_private'; dest.mkdir(exist_ok=True)
    for f in FEATURES:
        # The patient identifier and outcome are private. Never commit exports.
        save(b[['patient_id','OS_months','OS_event',f]].dropna(),dest/(f+'.csv'))
    # Apply the same constraints during export and import.
    lower, upper = cfg['xtile']['min_quantile'], cfg['xtile']['max_quantile']
    fraction = cfg['xtile']['min_group_fraction']
    if not (0 <= lower < upper <= 1 and 0 < fraction <= .5):
        raise ValueError('Invalid X-tile quantile or group fraction constraints')
    save([dict(feature=f,n=b[f].notna().sum(),lower_quantile=lower,upper_quantile=upper,
               lower_value=b[f].quantile(lower),upper_value=b[f].quantile(upper))
          for f in FEATURES],out/'xtile_search_ranges.csv')

def read_cutoffs(a,cfg,out):
    c=pd.read_csv(cfg['cutoffs'], float_precision='round_trip')
    required = {"feature", "cutoff", "source_cohort", "outcome", "method"}
    if not required <= set(c) or c.method.isna().any():
        raise ValueError("Use the cutoff template with the actual X-tile cutoffs and method")
    if c.feature.duplicated().any() or set(c.feature)!=set(FEATURES): raise ValueError('cutoffs.csv must contain exactly one row per organ feature')
    if not (c.source_cohort==cfg['derivation_center']).all() or not (c.outcome=='OS').all(): raise ValueError('Cutoffs must be derived in WHUH for OS only')
    c['cutoff']=pd.to_numeric(c.cutoff,errors='raise')
    if not np.isfinite(c.cutoff).all(): raise ValueError('Fill actual cutoffs before running')
    b=scope(a,cfg,'derivation'); rows=[]
    for r in c.itertuples(index=False):
        x=b[r.feature].dropna(); p25=x.quantile(cfg['xtile']['min_quantile']); p75=x.quantile(cfg['xtile']['max_quantile']); g=x>r.cutoff
        if not p25<=r.cutoff<=p75 or min(g.sum(),(~g).sum())<cfg['xtile']['min_group_fraction']*len(x):
            raise ValueError(f'{r.feature}: cutoff violates configured derivation constraints; check precision, ties and actual X-tile settings')
        rows.append(dict(feature=r.feature,cutoff=r.cutoff,n=len(x),n_low=int((~g).sum()),n_high=int(g.sum()),p25=p25,p75=p75,method=r.method))
    save(rows,out/'cutoff_audit.csv')
    return c.set_index('feature').cutoff.to_dict()


def psm(d,cfg,out):
    # Fit the propensity model and match one control per case within the caliper.
    p=cfg['psm']; cov=['age','height_cm','weight_kg','sex']
    z=d.dropna(subset=cov).copy().reset_index(drop=True); y=(z.cohort=='NSCLC').to_numpy(int)
    design=Design(z,['age','height_cm','weight_kg'],['sex']); X=design.transform(z)
    model=LogisticRegression(C=np.inf,solver='lbfgs',max_iter=2000,tol=1e-10).fit(X,y)
    logit=model.decision_function(X); pr=model.predict_proba(X)[:,1]
    dist=logit if p['distance'].startswith('logit') else pr
    width=float(p['caliper'])*(dist.std(ddof=1) if p['distance'].endswith('_sd') else 1.)
    if not np.isfinite(width) or width<=0: raise ValueError('Caliper must be positive')
    tr=np.flatnonzero(y==1); co=np.flatnonzero(y==0)
    if p['order']=='largest': tr=tr[np.argsort(-pr[tr],kind='stable')]
    elif p['order']=='smallest': tr=tr[np.argsort(pr[tr],kind='stable')]
    pool=list(co); pairs=[]
    for i in tr:
        if not pool: break
        distances=np.abs(dist[np.array(pool)]-dist[i]); j=int(np.argmin(distances))
        if distances[j]<=width: pairs.append((i,pool.pop(j)))
    if not pairs: raise ValueError('No PSM matches')
    if p.get('expected_pairs') is not None and len(pairs)!=p['expected_pairs']:
        raise ValueError(f'PSM produced {len(pairs)} pairs, expected {p["expected_pairs"]}. Confirm original matching implementation, ordering, distance and caliper; no forced matching.')
    trm,com=np.array(pairs).T; m1=z.iloc[trm].reset_index(drop=True); m0=z.iloc[com].reset_index(drop=True)
    rows=[]
    # Use identical string encodings for categorical balance and propensity scores.
    sex = z.sex.astype(str)
    for name in ['age','height_cm','weight_kg']+[f'sex={v}' for v in sorted(sex.unique())]:
        if name.startswith('sex='): x=(sex==name.split('=',1)[1]).to_numpy(float)
        else: x=z[name].to_numpy(float)
        a,b=x[y==1],x[y==0]; den=np.sqrt((np.var(a,ddof=1)+np.var(b,ddof=1))/2)
        rows.append(dict(variable=name,before=abs(a.mean()-b.mean())/den if den>0 else np.nan,after=abs(x[trm].mean()-x[com].mean())/den if den>0 else np.nan))
    smd=pd.DataFrame(rows); save(smd,out/'psm_balance.csv')
    save([dict(matched_pairs=len(pairs),eligible_NSCLC=int(y.sum()),eligible_Healthy=int((1-y).sum()),caliper=p['caliper'],distance=p['distance'],absolute_distance_limit=width,order=p['order'])],out/'psm_summary.csv')
    # IDs are intentionally not saved in public-facing summary tables. Private membership is necessary for audit.
    save(pd.DataFrame({'pair':np.arange(1,len(pairs)+1),'NSCLC_id':m1.patient_id,'Healthy_id':m0.patient_id}),out/'PRIVATE_matched_pairs.csv')
    summary=[]
    for feature in FEATURES:
        if p['comparison_test']=='paired':
            both=pd.DataFrame({'nsclc':m1[feature],'healthy':m0[feature]}).dropna(); x,y=both.nsclc,both.healthy
            method='Wilcoxon signed-rank'; pv=stats.wilcoxon(x,y).pvalue if len(x)>0 and not np.allclose(x,y) else np.nan
        else:
            x=m1[feature].dropna(); y=m0[feature].dropna()
            normal=len(x)>=3 and len(y)>=3 and stats.shapiro(x).pvalue>.05 and stats.shapiro(y).pvalue>.05
            method='Student t (equal variance)' if normal else 'Mann–Whitney U'
            pv=stats.ttest_ind(x,y,equal_var=True).pvalue if normal else stats.mannwhitneyu(x,y,alternative='two-sided').pvalue
        row=dict(feature=feature,method=method,n_NSCLC=len(x),n_Healthy=len(y),p=pv)
        for prefix,val in [('NSCLC',x),('Healthy',y)]: row.update({prefix+'_median':val.median(),prefix+'_q1':val.quantile(.25),prefix+'_q3':val.quantile(.75)})
        summary.append(row)
    tab=pd.DataFrame(summary); tab['q_BH_exploratory']=bh(tab.p); save(tab,out/'matched_organ_comparison.csv')
    # Export only plot-ready values. The case IDs remain in the separate private audit file.
    matched = pd.concat([m1[FEATURES].assign(cohort="NSCLC"),
                         m0[FEATURES].assign(cohort="Healthy")], ignore_index=True)
    save(matched,out/"PRIVATE_matched_measurements.csv")


def cox_row(z,feature,end,cfg,adjusted=False,kind='continuous',cut=None,pooled_sd=None):
    time_col, event_col = end+'_months', end+'_event'
    required = [feature, time_col, event_col]
    if adjusted:
        required += ['center'] + cfg['covariates_numeric'] + cfg['covariates_categorical']
    x = z.dropna(subset=list(dict.fromkeys(required)))
    # Stratify the multivariable Cox models by study center.
    strata = x.center if adjusted else None
    row = dict(n=len(x), events=int(x[event_col].sum()), feature=feature, endpoint=end,
               model='adjusted' if adjusted else 'unadjusted',
               scale='per SD' if kind=='continuous' else 'high vs low',
               sd=np.nan, strata='center' if adjusted else 'none',
               n_centers=x.center.nunique(), status='ok')
    try:
        if kind=='continuous':
            sd=pooled_sd if cfg['sd_scope']=='pooled' else x[feature].std(ddof=1); row['sd']=sd
            if not np.isfinite(sd) or sd<=0: raise ValueError('Invalid SD')
            organ=(x[feature]-x[feature].mean())/sd
        else:
            organ=high_group(x[feature],cut); row.update(n_low=int((organ==0).sum()),n_high=int((organ==1).sum()),cutoff=cut)
            if organ.nunique()<2: raise ValueError('One group absent')
        X=Design(x,cfg['covariates_numeric'],cfg['covariates_categorical']).transform(x) if adjusted else np.empty((len(x),0))
        fit = fit_cox(x[time_col], x[event_col], np.column_stack([X, organ]), strata=strata)
        row.update(hr_summary(fit))
    except (ValueError,RuntimeError,np.linalg.LinAlgError,ZeroDivisionError) as ex: row.update(status=str(ex),HR=np.nan,CI_lower=np.nan,CI_upper=np.nan,p=np.nan)
    return row


def cox_analyses(a,cfg,cuts,out):
    # Estimate continuous and categorical associations for both endpoints.
    rows=[]; cats=[]
    for end in ENDPOINTS:
        for f in FEATURES:
            sd=a[f].std(ddof=1)
            for adj in [False,True]:
                rows.append(cox_row(a,f,end,cfg,adj,pooled_sd=sd))
                cats.append(cox_row(scope(a,cfg,cfg['categorical_cox_scope']),f,end,cfg,adj,'categorical',cuts[f]))
    for name,rs in [('continuous_cox',rows),('categorical_cox',cats)]:
        tab=pd.DataFrame(rs); tab['q_BH_exploratory']=tab.groupby(['endpoint','model']).p.transform(bh); save(tab,out/(name+'.csv'))


def km_analyses(a,cfg,cuts,out):
    # Estimate Kaplan-Meier curves and risk tables at fixed time points.
    models, curves, risk_rows, fixed = [], [], [], []
    for cohort_scope in ("derivation","validation"):
        cohort=scope(a,cfg,cohort_scope)
        for endpoint in ENDPOINTS:
            time_col, event_col = endpoint+"_months", endpoint+"_event"
            for feature in FEATURES:
                subset=cohort[[feature,time_col,event_col]].dropna()
                time=subset[time_col].to_numpy()
                event=subset[event_col].to_numpy(int)
                group=high_group(subset[feature],cuts[feature]).to_numpy(int)
                chisq,p_value=logrank(time,event,group)
                row=cox_row(cohort,feature,endpoint,cfg,False,"categorical",cuts[feature])
                models.append(dict(**row,scope=cohort_scope,logrank_p=p_value,logrank_chisq=chisq))
                for level,label in [(0,"Low"),(1,"High")]:
                    take=group==level
                    keys=dict(feature=feature,endpoint=endpoint,scope=cohort_scope,group=label)
                    curves.append(km(time[take],event[take]).assign(**keys))
                    for month in (0,12,24,36):
                        at_risk=int((time[take]>=month).sum())
                        risk_rows.append(dict(**keys,month=month,at_risk=at_risk,n=int(take.sum())))
    tab=pd.DataFrame(models)
    tab["logrank_q_BH_exploratory"]=tab.groupby(["scope","endpoint"]).logrank_p.transform(bh)
    save(tab,out/"km_logrank_and_hr.csv")
    save(pd.concat(curves,ignore_index=True),out/"km_curve_coordinates.csv")
    save(risk_rows,out/"km_risk_table.csv")
    # Report time-specific survival rates separately from KM curves. Scope is explicitly configurable.
    b=scope(a,cfg,cfg['survival_rate_scope'])
    for f in KEY_FEATURES:
        z=b[[f,'OS_months','OS_event']].dropna(); g=high_group(z[f],cuts[f]); group_est={}
        for level in [0,1]:
            x=z[g==level]; curve=km(x.OS_months,x.OS_event)
            for ti in [12,24,36]:
                est=km_at(curve,ti,x.OS_months); group_est[level,ti]=est
                fixed.append(dict(scope=cfg['survival_rate_scope'],feature=f,group='High' if level else 'Low',month=ti,n=len(x),n_at_risk=int((x.OS_months>=ti).sum()),**est))
        for ti in [12,24,36]:
            x,y=group_est[0,ti],group_est[1,ti]; se=np.sqrt(x['se']**2+y['se']**2); p=2*stats.norm.sf(abs(x['survival']-y['survival'])/se) if np.isfinite(se) and se>0 else np.nan
            fixed.append(dict(scope=cfg['survival_rate_scope'],feature=f,group='Comparison',month=ti,p_z=p))
    save(fixed,out/'fixed_time_OS.csv')


def subgroups(a,cfg,cuts,out):
    b=scope(a,cfg,cfg['subgroup_scope']); rows=[]
    for end in ENDPOINTS:
        for f in KEY_FEATURES:
            rows.append(dict(scope=cfg['subgroup_scope'],subgroup='Overall',level='All',**cox_row(b,f,end,cfg,False,'categorical',cuts[f])))
            for cov,rule in cfg['subgroups'].items():
                z=b.dropna(subset=[cov]).copy() # missing must never be classified as low
                if rule['kind']=='threshold':
                    value=rule['value']; label=np.where(z[cov]<=value,f'<= {value}',f'> {value}'); z=z.assign(_sub=label)
                else: z=z.assign(_sub=z[cov].astype(str))
                for name,x in z.groupby('_sub'):
                    rows.append(dict(scope=cfg['subgroup_scope'],subgroup=cov,level=name,**cox_row(x,f,end,cfg,False,'categorical',cuts[f])))
    tab=pd.DataFrame(rows); save(tab,out/'subgroup_cox.csv')



def check(cfg,stage):
    if cfg["xtile"]["high_rule"]!="greater_than":
        raise ValueError("The recorded grouping rule is high > cutoff.")
    if stage=="prepare":
        return
    p=cfg["psm"]
    if p["caliper"] is None or p["distance"] not in ("logit_sd","logit_absolute","probability_sd","probability_absolute"):
        raise ValueError("Specify the archived PSM caliper and distance scale.")
    if p["order"] not in ("largest","smallest","input") or p["comparison_test"] not in ("auto_unpaired","paired"):
        raise ValueError("Specify the matching order and matched comparison method.")
    if cfg["sd_scope"] not in ("pooled","analysis_sample"):
        raise ValueError("Specify the organ standardization population.")
    for key in ("subgroup_scope","categorical_cox_scope","survival_rate_scope"):
        if cfg[key] not in ("pooled","validation","derivation"):
            raise ValueError(f"Specify {key}.")


def checksum(path):
    with Path(path).open("rb") as input_file:
        return file_digest(input_file,"sha256").hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config",required=True,type=Path)
    parser.add_argument("--stage",choices=("prepare","all"),default="all")
    args=parser.parse_args()
    cfg=yaml.safe_load(args.config.read_text(encoding="utf-8-sig"))
    check(cfg,args.stage)
    cohort,cases=load(cfg)
    out=Path(cfg["output"])
    out.mkdir(parents=True,exist_ok=True)
    if args.stage=="prepare":
        prepare(cases,cfg,out)
        return
    # Remove any prior completion marker before replacing analysis files.
    (out/"COMPLETE").unlink(missing_ok=True)
    cuts=read_cutoffs(cases,cfg,out)
    packages=("numpy","pandas","scipy","scikit-learn","statsmodels","PyYAML")
    metadata={"input_sha256":checksum(cfg["input"]),"cutoff_sha256":checksum(cfg["cutoffs"]),
              "packages":{p:version(p) for p in packages},"config":cfg}
    (out/"PRIVATE_run_metadata.json").write_text(json.dumps(metadata,indent=2),encoding="utf-8")
    psm(cohort,cfg,out)
    cox_analyses(cases,cfg,cuts,out)
    km_analyses(cases,cfg,cuts,out)
    subgroups(cases,cfg,cuts,out)
    (out/"COMPLETE").write_text("complete\n",encoding="ascii")


if __name__=="__main__":
    main()
