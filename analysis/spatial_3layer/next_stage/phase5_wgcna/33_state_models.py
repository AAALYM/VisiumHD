"""Patient-held-out prediction and within-patient block-cluster effects, no pooled inference."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score
from scipy.spatial import cKDTree
import statsmodels.api as sm
KEY=["sample_id","cell_id"]
STATES=["LA_TAM","Proinflammatory","Proliferation","Hypoxia","IFN","PVM","Monocyte","Homeostatic_microglia"]
def run(a):
    # ---- Join one held-out fold of expression scores to the frozen features ----
    f=pd.read_parquet(a.features); s=pd.read_parquet(a.scores)
    outcomes=[k for k in s if "__" in k or k.startswith("MP_")]
    if a.response: outcomes=[a.response]
    if not outcomes: raise ValueError("no score outcomes")
    f=f.drop(columns=outcomes,errors="ignore").merge(s[KEY+outcomes],on=KEY,validate="one_to_one")
    if a.domain: f=f[f.domain.eq(a.domain)].copy()
    if a.state: f=f[f.state_fine.eq(a.state)].copy()
    if any(k.startswith("MP_") for k in outcomes) and not a.holdout:
        raise ValueError("MP model requires a single outer training fold with --holdout; do not concatenate fold-specific scores")
    f["log_umi"]=np.log1p(f.umi);f["log_area"]=np.log1p(f.cell_area)
    # Adjust for the selected on-disk distance to the nearest Hypoxia anchor.
    f["log_hypoxia_distance"]=np.log1p(f.nearest_hypoxia_um)
    tech=["log_umi","log_area","noncontact_n","n_strict"]
    regional=["log_hypoxia_distance","noncontact_total"]+["noncontact_"+x for x in STATES[:-1]] # leave one reference + Other
    composition=["share_"+x for x in STATES] # Other omitted
    records=[]; effects=[]; diagnostics=[]
    # ---- Compare M0-M4 on identical cells with patient-balanced training ----
    for outcome in outcomes:
      for cohort in ["total","composition"]:
       for state_adjust in [True,False]:
        cats0=["state_fine"] if state_adjust else []
        cats1=cats0+["domain"]
        stages=[("M0",tech,cats0),("M1",tech+regional,cats1),("M2",tech+regional+["total_contact"],cats1)]
        if cohort=="composition":
            stages.append(("M3",stages[-1][1]+composition,cats1))
        d=f[f.n_mye.gt(0) if cohort=="composition" else f.n_strict.gt(0)].copy()
        # Domain x share terms with fixed reference learned on train; explicit numeric interactions
        # are evaluated separately below using domains defined from the frozen dictionary.
        if cohort=="composition":
            ints=[]
            for dom in sorted(d.domain.unique())[1:]:
                for col in composition:
                    k=f"interaction::{dom}::{col}";d[k]=d[col]*d.domain.eq(dom);ints.append(k)
            stages.append(("M4",stages[-1][1]+ints,cats1))
        allnum=stages[-1][1]; allcat=stages[-1][2]
        d=d.dropna(subset=allnum+allcat+[outcome,"x_um","y_um"])
        d=d[np.isfinite(d[allnum+[outcome]]).all(1)]
        for sec in ([a.holdout] if a.holdout else sorted(d.section_id.unique())):
            tr=d[d.section_id.ne(sec)];te=d[d.section_id.eq(sec)]
            if len(tr)<100 or len(te)<30: continue
            # Main evaluation on train-supported joint domain/state levels, fixed across stages.
            keys=cats1
            seen=set(tr[keys].itertuples(index=False,name=None))
            te=te.loc[[k in seen for k in te[keys].itertuples(index=False,name=None)]]
            if len(te)<30 or te[outcome].var()==0: continue
            prev=None
            for name,num,cat in stages:
                transform=ColumnTransformer([("num",StandardScaler(),num),("cat",OneHotEncoder(handle_unknown="ignore"),cat)])
                model=make_pipeline(transform,Ridge(alpha=1.,solver="lsqr"))
                model.fit(tr[num+cat],tr[outcome],ridge__sample_weight=tr.section_id.map(1/tr.section_id.value_counts()).to_numpy()*len(tr)/tr.section_id.nunique())
                pred=model.predict(te[num+cat]);r=r2_score(te[outcome],pred)
                records.append((outcome,cohort,state_adjust,sec,name,len(tr),len(te),r,np.nan if prev is None else r-prev))
                prev=r
            # Within-patient adjusted effects; omit invariant and rank-deficient terms, report blocks.
            z=d[d.section_id.eq(sec)].copy()
            chosen=stages[-2] if cohort=="composition" else stages[-1]
            num=[k for k in chosen[1] if z[k].std()>0];cat=chosen[2]
            X=pd.concat([(z[num]-z[num].mean())/z[num].std(),pd.get_dummies(z[cat],drop_first=True,dtype=float)],axis=1)
            X=sm.add_constant(X,has_constant="add").astype(float)
            if len(z)<=X.shape[1] or np.linalg.matrix_rank(X)!=X.shape[1]:
                diagnostics.append((outcome,cohort,state_adjust,sec,0,len(z),0,np.nan,np.nan,"rank_deficient"));continue
            fit=sm.OLS(z[outcome].astype(float),X).fit()
            near=cKDTree(z[["x_um","y_um"]]).query(z[["x_um","y_um"]],k=2)[1][:,1]
            rho=np.corrcoef(fit.resid,np.asarray(fit.resid)[near])[0,1]
            for width in [50,100]:
                block=pd.factorize(pd.MultiIndex.from_arrays([np.floor(z.x_um/width),np.floor(z.y_um/width)]))[0]
                nb=len(np.unique(block));cond=np.linalg.cond(X)
                diagnostics.append((outcome,cohort,state_adjust,sec,width,len(z),nb,cond,rho,"exploratory" if nb>=10 else "too_few_blocks"))
                if nb<10: continue
                res=fit.get_robustcov_results(cov_type="cluster",groups=block,use_t=True)
                for k in ["total_contact"]+composition:
                    if k in X:
                        i=X.columns.get_loc(k);lo,hi=res.conf_int()[i]
                        effects.append((outcome,cohort,state_adjust,sec,width,k,res.params[i],res.bse[i],lo,hi))
    # ---- Save held-out prediction, within-patient effects, and diagnostics ----
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(records,columns=["outcome","cohort","state_adjust","heldout","model","n_train","n_test","r2","delta_r2"]).to_csv(a.out/"heldout_prediction.csv",index=False)
    pd.DataFrame(effects,columns=["outcome","cohort","state_adjust","section_id","width","exposure","beta","se","lo","hi"]).to_csv(a.out/"patient_effects.csv",index=False)
    pd.DataFrame(diagnostics,columns=["outcome","cohort","state_adjust","section_id","width","n","blocks","condition","residual_rho","status"]).to_csv(a.out/"model_qc.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["features","scores","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--response");p.add_argument("--holdout");p.add_argument("--domain");p.add_argument("--state")
    run(p.parse_args())

# Phase 5 runner: this file preserves the Phase 4 Task 24b model implementation and CLI.
# It evaluates frozen WGCNA scores in one outer holdout fold; fold-specific scores must not be concatenated.
