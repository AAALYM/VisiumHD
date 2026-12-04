"""Correct dilution and keep each mixture estimand internally consistent."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment, minimize_scalar
from scipy.stats import chi2

MAL="Malignant_facing"
MYE="Myeloid_facing"


def predict(host, donor, alpha):
    """Return the full composition, including host dilution."""
    return (1-alpha)*host+alpha*donor


def fit(rate, host, donor, marker, depth):
    """Fit conditional marker likelihood and profile-likelihood interval."""
    y=rate[marker]
    m,t=host[marker],donor[marker]
    if y.sum()==0 or m.sum()==0 or t.sum()==0 or np.allclose(m/m.sum(),t/t.sum()):
        return np.nan,np.nan,np.nan
    def loss(alpha):
        p=predict(m,t,alpha)
        return -max(depth,1)*np.dot(y,np.log(np.maximum(p/p.sum(),np.finfo(float).tiny)))
    fitted=minimize_scalar(loss,method="bounded",bounds=(0,1))
    alpha=min((0.,fitted.x,1.),key=loss)
    lo,hi=0.,1.
    if depth>0:
        from scipy.optimize import brentq
        cutoff=loss(alpha)+chi2.ppf(.95,1)/2
        if loss(0)>cutoff: lo=brentq(lambda a:loss(a)-cutoff,0,alpha)
        if loss(1)>cutoff: hi=brentq(lambda a:loss(a)-cutoff,alpha,1)
    return alpha,lo,hi


def synthetic():
    """Deterministic exact mixtures, including a known change in the second host."""
    m=np.array([.4,.1,.1,.4]); t=np.array([.1,.4,.3,.2])
    marker=np.array([True,True,False,False])
    records=[]
    for a in np.linspace(0,1,5):
        for depth in (100,1000):
            y=predict(m,t,a)
            estimate,lo,hi=fit(y,m,t,marker,depth)
            assert np.isclose(estimate,a,atol=1e-5)
            for effect in (np.zeros(4),np.array([0,0,.05,-.05])):
                changed=predict(m+effect,t,a)
                residual=(changed-m)-(predict(m,t,estimate)-m)
                assert np.allclose(residual,(1-a)*effect,atol=1e-5)
                records.append((a,depth,estimate,lo,hi,float(np.max(np.abs(residual-(1-a)*effect)))))
    return pd.DataFrame(records,columns=["truth","depth","estimate","lo","hi","max_residual_error"])


def rate(x, sub, scheme):
    """Apply exactly the same composition weights to observations and alpha fitting."""
    rows=sub.row.to_numpy()
    counts=x[rows]
    if scheme=="UMI":
        v=np.asarray(counts.sum(axis=0)).ravel().astype(float)
        return v/v.sum(),v.sum()
    exposure=sub.raw_matrix_umi.to_numpy()
    n=sub.groupby("anchor_cell_id").row.transform("size").to_numpy()
    w=1/(exposure*n*sub.anchor_cell_id.nunique())
    return np.asarray((sparse.csr_matrix(w[None,:])@counts).todense()).ravel(),0


def balance(paired, out, method):
    """Separate geometric calipers from exact raw-depth matching."""
    metrics=["interface_area_um2","n_bins","distance_to_nucleus","interface_length","raw_matrix_umi"]
    values=paired[metrics].to_numpy(float)
    scale=np.nanstd(values,axis=0)
    scale[scale==0]=1
    flag=paired.interface_type.eq(MYE).to_numpy()
    idx=[]
    for ids in paired.groupby(["sample_id","anchor_cell_id","band"],observed=True).indices.values():
        a,b=ids[flag[ids]],ids[~flag[ids]]
        if not len(a) or not len(b): continue
        diff=values[a,None,:]-values[None,b,:]
        dist=np.nan_to_num(((diff/scale)**2).sum(axis=2),nan=np.inf)
        # Geometry allows one physical native grid step (2 um, one 4 um² bin).
        ok=(np.abs(diff[:,:,:4])<=np.array([4,1,2,2])).all(axis=2)
        if method=="depth":
            ok=diff[:,:,4]==0
            dist=np.nan_to_num(((diff[:,:,:4]/scale[:4])**2).sum(axis=2),nan=np.inf)
        good=ok&np.isfinite(dist)
        penalty=dist[good].max(initial=0)*(min(len(a),len(b))+1)+1
        i,j=linear_sum_assignment(np.where(good,dist,penalty))
        valid=good[i,j]
        idx.extend((a[i[valid]],b[j[valid]]))
    retained=paired.iloc[np.concatenate(idx)] if idx else paired.iloc[:0]
    rows=[]
    for status,frame in [("before",paired),("after",retained)]:
        for key,d in frame.groupby(["section_id","layer1_domain","anchor_state","band"],observed=True):
            a=d[d.interface_type.eq(MYE)][metrics]
            b=d[d.interface_type.eq(MAL)][metrics]
            sd=np.sqrt((a.var()+b.var())/2)
            effect=(a.mean()-b.mean())/sd.where(sd.gt(0))
            rows.extend((*key,status,k,value,len(a),len(b),d.anchor_cell_id.nunique()) for k,value in effect.items())
    pd.DataFrame(rows,columns=["section_id","domain","state","band","status","metric","SMD","mye_rows","mal_rows",
        "anchors"]).to_csv(out/"mixture_matching_balance.csv",index=False)
    return retained


def run(a):
    a.out.mkdir(parents=True,exist_ok=True)
    synthetic().to_csv(a.out/"mixture_simulation_qc.csv",index=False)
    parts=[]; matrices=[]; offset=0
    for sample in ("1_merged","2_merged"):
        p=a.native/f"native_{sample}"
        g=pd.read_csv(p/"interface_gene_index.csv")
        if parts and not g.equals(genes):
            raise ValueError("Gene indexes do not align")
        genes=g
        m=pd.read_parquet(p/"interface_metadata.parquet")
        x=sparse.load_npz(p/"interface_gene_counts.npz").tocsr()
        if not np.array_equal(m.matrix_row,np.arange(x.shape[0])):
            raise ValueError("Matrix row mismatch")
        m["row"]=m.matrix_row+offset
        offset+=len(m)
        parts.append(m); matrices.append(x)
    meta=pd.concat(parts,ignore_index=True)
    x=sparse.vstack(matrices,format="csr")
    panel=pd.read_csv(a.markers)
    sets=[set(panel.loc[panel.final_lineage.eq(k),"gene"]) for k in ("Malignant","Myeloid")]
    bits=genes.gene.isin(sets[0]^sets[1]).to_numpy()
    # Deterministic held-out marker split, separate from all tested genes.
    rank=pd.factorize(genes.gene.where(bits))[0]
    marker=bits&(rank%2==0)
    held=bits&~marker
    if a.alternate_markers:
        marker,held=held,marker
    core=meta.loc[meta.interface_type.eq("Internal")&meta.raw_matrix_umi.gt(0)]
    refs={}; qc=[]
    keys=["section_id","layer1_domain","anchor_state","anchor_lineage"]
    for k,d in core.groupby(keys,observed=True):
        r=np.asarray(x[d.row].sum(axis=0)).ravel()
        if r.sum():
            refs[k]=r/r.sum()
            qc.append((*k,d.anchor_cell_id.nunique(),d.n_bins.sum(),int(r.sum()),int((r>0).sum())))
    pd.DataFrame(qc,columns=keys+["n_cells","n_bins","umi","detected_genes"]).to_csv(
        a.out/"mixture_reference_coverage.csv",index=False)
    paired=pd.read_parquet(a.pairs)[["row"]].merge(meta,on="row",validate="one_to_one")
    if a.match!="original":
        paired=balance(paired,a.out,a.match)
    if a.common_bands:
        # Each retained anchor must supply both faces at every native distance band.
        k=["sample_id","anchor_cell_id"]
        n=paired.groupby(k+["band"],observed=True).interface_type.nunique()
        valid=n[n.eq(2)].groupby(level=[0,1]).size()
        paired=paired.merge(valid[valid.eq(3)].rename("common_bands").reset_index(),on=k)
    rows=[]; effects=[]; delta=[]
    for key,d in paired.groupby(keys[:3]+["band"],observed=True):
        sec,dom,state,band=key
        host=refs.get((sec,dom,state,"Malignant"))
        donor_profiles=[r for k,r in refs.items() if k[:2]==(sec,dom) and k[-1]=="Myeloid"]
        if host is None or not donor_profiles:
            rows.append((*key,"unavailable","both",np.nan,np.nan,np.nan,0,np.nan,d.anchor_cell_id.nunique()))
            continue
        # Shared domain reference supplies a hypothetical background, not an actual neighbor ID.
        donor=np.mean(donor_profiles,axis=0)
        for scheme in ("UMI","equal_anchor"):
            estimates={}; obs={}
            for face,sub in d.groupby("interface_type",observed=True):
                v,n=rate(x,sub,scheme)
                alpha,lo,hi=fit(v,host,donor,marker,n)
                estimates[face]=alpha
                obs[face]=v
                rmse=np.sqrt(np.mean((v[held]-predict(host,donor,alpha)[held])**2))
                rows.append((*key,scheme,face,alpha,lo,hi,int(marker.sum()),rmse,sub.anchor_cell_id.nunique()))
            if any(not np.isfinite(estimates.get(f,np.nan)) for f in (MAL,MYE)):
                continue
            a0,a1=estimates[MAL],estimates[MYE]
            observed=(obs[MYE]-obs[MAL])*1e6
            old=observed-(a1-a0)*donor*1e6
            corrected=observed-(a1-a0)*(donor-host)*1e6
            if not np.isclose(corrected.sum(),0,atol=1e-6):
                raise ValueError("Corrected composition difference does not close")
            keep=~bits & ((obs[MYE]+obs[MAL])>0)
            if not a.qc_only:
                effects.append(pd.DataFrame(dict(section_id=sec,domain=dom,state=state,band=band,
                    weighting=scheme,gene_id=genes.gene_id[keep],gene=genes.gene[keep],
                    observed_CPM=observed[keep],old_formula_CPM=old[keep],residual_CPM=corrected[keep])))
            delta.append((*key,scheme,a1-a0,float(old.sum()),float(corrected.sum()),
                np.corrcoef(old[keep],corrected[keep])[0,1]))
    q=pd.DataFrame(rows,columns=["section_id","domain","state","band","weighting","face","alpha","alpha_lo",
                                  "alpha_hi","n_calibration_genes","holdout_rmse","n_anchors"])
    q.to_csv(a.out/"mixture_calibration_qc.csv",index=False)
    q.pivot_table(index=["section_id","domain","state","band","face"],columns="weighting",values="alpha").to_csv(
        a.out/"mixture_weight_sensitivity.csv")
    pd.DataFrame(delta,columns=["section_id","domain","state","band","weighting","delta_alpha","old_mass",
        "corrected_mass","old_corrected_cor"]).to_csv(a.out/"mixture_formula_comparison.csv",index=False)
    # An exact depth match in all bands can leave no usable anchors.
    if not effects:
        return
    d=pd.concat(effects,ignore_index=True)
    d.to_csv(a.out/"patient_effects_v2.csv.gz",index=False)
    d.groupby(["domain","state","band","weighting","gene_id","gene"]).residual_CPM.agg(
        ["size","mean","std"]).reset_index().to_csv(a.out/"interface_adjusted_v2.csv.gz",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("native","pairs","markers","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--common-bands",action="store_true")
    p.add_argument("--match",choices=["original","area","depth"],default="original")
    p.add_argument("--alternate-markers",action="store_true",help="Fit on the held-out marker half.")
    p.add_argument("--qc-only",action="store_true",help="Report calibration without duplicating gene-level output.")
    run(p.parse_args())
