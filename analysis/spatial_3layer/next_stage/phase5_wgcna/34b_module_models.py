"""Within-patient module association adjusted for both neighbor geometries."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy.spatial import cKDTree
p=argparse.ArgumentParser()
for k in ["spatial","features","out"]:p.add_argument("--"+k,type=Path,required=True)
p.add_argument("--domain");p.add_argument("--state");a=p.parse_args()
key=["sample_id","cell_id"]
d=pd.read_parquet(a.spatial);f=pd.read_parquet(a.features)
controls=["total_contact","noncontact_total","cell_area","umi","n_strict","noncontact_n"]
d=d.rename(columns={"noncontact_n":"noncontact_sender_n"})
d=d.merge(f[key+controls],on=key,validate="one_to_one")
if a.domain:d=d[d.domain.eq(a.domain)]
if a.state:d=d[d.state_fine.eq(a.state)]
d["log_umi"]=np.log1p(d.umi);d["log_area"]=np.log1p(d.cell_area)
controls=["total_contact","noncontact_total","log_area","log_umi","n_strict","noncontact_n"]
rec=[k for k in d if k.startswith("MP_WGCNA_")];send=[k.removeprefix("contact_") for k in d if k.startswith("contact_MP_WGCNA_")]
rows=[];qc=[]
for sec,g in d.groupby("section_id",observed=True):
 for y in rec:
  for s in send:
    exposure=["contact_"+s,"noncontact_"+s]
    cols=controls+exposure
    z=g.dropna(subset=cols+[y,"domain","state_fine","x_um","y_um"])
    z=z[np.isfinite(z[cols+[y]]).all(1)]
    if len(z)<100:continue
    active=[c for c in cols if z[c].std()>0]
    if not set(exposure).issubset(active):continue
    X=pd.concat([(z[active]-z[active].mean())/z[active].std(),pd.get_dummies(z[["domain","state_fine"]],drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add").astype(float)
    if np.linalg.matrix_rank(X)!=X.shape[1]:
        qc.append((sec,y,s,len(z),0,np.nan,np.nan,"rank_deficient"));continue
    fit=sm.OLS(z[y],X).fit()
    near=cKDTree(z[["x_um","y_um"]]).query(z[["x_um","y_um"]],k=2)[1][:,1]
    rho=np.corrcoef(fit.resid,np.asarray(fit.resid)[near])[0,1]
    for width in [50,100]:
        b=pd.factorize(pd.MultiIndex.from_arrays([np.floor(z.x_um/width),np.floor(z.y_um/width)]))[0]
        n=len(np.unique(b));qc.append((sec,y,s,len(z),width,np.linalg.cond(X),rho,"ok" if n>=10 else "too_few_blocks"))
        if n<10:continue
        r=fit.get_robustcov_results(cov_type="cluster",groups=b,use_t=True)
        for term in exposure:
            i=X.columns.get_loc(term);lo,hi=r.conf_int()[i]
            rows.append((sec,y,s,width,term,len(z),n,r.params[i],r.bse[i],lo,hi))
a.out.mkdir(parents=True,exist_ok=False)
pd.DataFrame(rows,columns=["section_id","receiver_module","sender_module","width","term","n_cells","n_blocks","beta","se","lo","hi"]).to_csv(a.out/"module_patient_effects.csv",index=False)
pd.DataFrame(qc,columns=["section_id","receiver_module","sender_module","n","width","condition","residual_rho","status"]).to_csv(a.out/"model_qc.csv",index=False)
