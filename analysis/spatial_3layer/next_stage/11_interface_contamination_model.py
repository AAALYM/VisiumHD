"""Same-anchor matched interface effects with an explicitly limited marker mixture model."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment, minimize_scalar
from scipy.stats import false_discovery_control

FOCUS = {("D4_ProliferativeCore","Proliferation"),("D6_FibroticECM","Proliferation"),
         ("D6_FibroticECM","Injury_Reactive"),("D1_HypoxicCore","Hypoxia_Stress"),
         ("D3_ReactiveIFN","IFN_Response")}
MAL="Malignant_facing"
MYE="Myeloid_facing"
FEATURES=["n_bins","interface_length","distance_to_nucleus","raw_matrix_umi"]
STRATA=["section_id","layer1_domain","anchor_state"]


def profiles(full, meta):
    """Sum high-confidence internal counts independently from the tested boundary rows."""
    m = meta[meta.interface_type.eq("Internal") & meta.raw_matrix_umi.gt(0)]
    output={}
    for key, group in m.groupby(STRATA+["anchor_lineage"], observed=True):
        counts=np.asarray(full[group.row].sum(axis=0)).ravel()
        if counts.sum()>0:
            output[key]= counts/counts.sum()
    my={}
    q=m[m.anchor_lineage.eq("Myeloid")]
    for key,group in q.groupby(STRATA[:2],observed=True):
        counts=np.asarray(full[group.row].sum(axis=0)).ravel()
        if counts.sum()>0:
            my[key]=counts/counts.sum()
    return output,my


def matched(target, reference, scale):
    """Exact minimum-cost one-to-one geometry/RNA matching within one anchor and band."""
    x=target[FEATURES].to_numpy(float)
    y=reference[FEATURES].to_numpy(float)
    a=np.isfinite(x).all(axis=1)
    b=np.isfinite(y).all(axis=1)
    x,y=x[a],y[b]
    if not len(x) or not len(y):
        return target.iloc[:0],reference.iloc[:0]
    distance=((np.log1p(x)[:,None,:]-np.log1p(y)[None,:,:])/scale)**2
    i,j=linear_sum_assignment(distance.sum(axis=2))
    return target.iloc[np.flatnonzero(a)[i]],reference.iloc[np.flatnonzero(b)[j]]


def estimate_mix(y, host, donor, marker):
    """Bounded multinomial likelihood conditional on calibration-marker UMI totals."""
    x=y[marker]
    if not x.sum() or not host[marker].sum() or not donor[marker].sum():
        return np.nan
    if np.allclose(host[marker]/host[marker].sum(),donor[marker]/donor[marker].sum()):
        return np.nan
    def loss(alpha):
        p=(1-alpha)*host[marker]+alpha*donor[marker]
        p=p/p.sum()
        return -x@np.log(np.maximum(p,np.finfo(float).tiny))
    fit=minimize_scalar(loss,method="bounded",bounds=(0.,1.))
    return min((0.,float(fit.x),1.),key=loss) if fit.success else np.nan


def patient_paired(mat, rows, units):
    """Average same-anchor contrasts, with each anchor receiving equal weight."""
    x=rows.copy()
    x["scale"]=1e6/x[units].where(x[units].gt(0))
    if x.scale.isna().any():
        raise ValueError("Matched zero-depth interface")
    x["sign"]=np.where(x.interface_type.eq(MYE),1.,-1.)
    a=x.groupby(["anchor_cell_id","interface_type"],observed=True).size().rename("repeat")
    w=x.merge(a,on=["anchor_cell_id","interface_type"],validate="many_to_one")
    anchors=w.anchor_cell_id.nunique()
    # Slice before multiplication so SciPy only promotes this stratum's integer data.
    def weighted(sub, values):
        local=mat[sub.row.to_numpy()]
        return np.asarray((sparse.csr_matrix(values.to_numpy()[None,:])@local).todense()).ravel()
    cell=weighted(w,w.scale*w.sign/w["repeat"]/anchors)
    rates={}
    for face, sub in w.groupby("interface_type",observed=True):
        rates[face]=weighted(sub,sub.scale/sub["repeat"]/anchors)
    return cell,rates


def summarize(rows, genes, tested, name):
    """Exact sign-flip over independent patient effects, with within-contrast BH."""
    frame=[]
    for contrast,d in rows.items():
        if len(d)<3:
            continue
        patients, values=zip(*d)
        x=np.stack(values)[:,tested]
        avg=x.mean(axis=0)
        signs=np.array(list(product((-1.,1.),repeat=len(x))))
        null=np.abs(signs@x/len(x))
        p=(null>=np.abs(avg)-np.finfo(float).eps*np.maximum(1,np.abs(avg))).mean(axis=0)
        b=false_discovery_control(p,method="bh")
        stdev=x.std(axis=0,ddof=1)
        stat=np.divide(avg,stdev/np.sqrt(len(x)),out=np.zeros_like(avg),where=stdev>0)
        frame.append(pd.DataFrame(dict(contrast=contrast,gene=genes[tested],effect=avg,n_patients=len(x),
                                       stat=stat,pvalue=p,FDR=b,metric=name,
                                       agreeing_patients=(np.sign(x)==np.sign(avg)).sum(axis=0))))
    return pd.concat(frame,ignore_index=True) if frame else pd.DataFrame(
        columns=["contrast","gene","effect","n_patients","stat","pvalue","FDR","metric","agreeing_patients"])


def run(root,out,baseline,marker_path):
    metas=[]; matrices=[]; gene=None; offset=0
    for sample in ("1_merged","2_merged"):
        p=root/f"native_{sample}"
        g=pd.read_csv(p/"interface_gene_index.csv")
        if gene is not None and not gene.equals(g):
            raise ValueError("Native feature axes differ between samples")
        gene=g
        m=pd.read_parquet(p/"interface_metadata.parquet")
        x=sparse.load_npz(p/"interface_gene_counts.npz").tocsr()
        if x.shape!=(len(m),len(g)) or not np.array_equal(m.matrix_row,np.arange(len(m))):
            raise ValueError("Interface row index mismatch")
        m["row"]=m.matrix_row+offset
        offset+=len(m)
        metas.append(m); matrices.append(x)
    meta=pd.concat(metas,ignore_index=True)
    x=sparse.vstack(matrices,format="csr")
    # Merge native feature IDs sharing a gene symbol, as in the frozen whole-cell model.
    keep=gene.feature_type.eq("Gene Expression").to_numpy() & gene.gene.notna().to_numpy()
    codes,symbols=pd.factorize(gene.gene[keep],sort=False)
    x=x[:,keep]@sparse.csr_matrix((np.ones(len(codes),np.int64),(np.arange(len(codes)),codes)),
                                shape=(len(codes),len(symbols)))
    x=x.tocsr()
    meta["raw_matrix_umi"]=np.asarray(x.sum(axis=1)).ravel()
    meta["detected_genes"]=np.diff(x.indptr)
    panel=pd.read_csv(marker_path)
    my=panel.loc[panel.final_lineage.eq("Myeloid"),"gene"]
    mal=panel.loc[panel.final_lineage.eq("Malignant"),"gene"]
    calibration=symbols.isin(set(my)^set(mal))
    detected=np.asarray(x.getnnz(axis=0)).ravel()>0
    tested=detected&~calibration
    pd.DataFrame(dict(gene=symbols,calibration=calibration,detected=detected,tested=tested)).to_csv(
        out/"interface_gene_detection_summary.csv",index=False)
    ref,donors=profiles(x,meta)
    main=meta[meta.interface_type.isin([MAL,MYE]) & meta.raw_matrix_umi.gt(0) & meta.n_bins.gt(0)].copy()
    complete=main[FEATURES].notna().all(axis=1)
    scale=np.log1p(main.loc[complete,FEATURES]).std().replace(0,1).to_numpy()

    # Audit the full atlas strata and derive empirical bin, UMI and gene coverage.
    cov=main.groupby(STRATA+["band","interface_type"],observed=True).agg(
        n_anchors=("anchor_cell_id","nunique"),n_rows=("row","size"),n_bins=("n_bins","sum"),
        umi=("raw_matrix_umi","sum"),median_detected_genes=("detected_genes","median")).reset_index()
    cov.to_csv(out/"interface_patient_coverage.csv",index=False)
    # Independently audit the material available for controls and erosion.
    controls=meta.assign(control_type=np.where(meta.remote_control,
        "Myeloid_distant_"+meta.interface_type, meta.anchor_lineage+"_"+meta.interface_type))
    controls.groupby(STRATA+["control_type","band"],observed=True).agg(
        anchors=("anchor_cell_id","nunique"),n_bins=("n_bins","sum"),
        raw_umi=("raw_matrix_umi","sum")).reset_index().to_csv(out/"interface_controls_coverage.csv",index=False)
    # Cache numeric arrays before iterating over cells; the assignment algorithm is unchanged.
    selected=main.loc[pd.MultiIndex.from_frame(main[["layer1_domain","anchor_state"]]).isin(FOCUS)].reset_index(drop=True)
    arr=np.log1p(selected[FEATURES].to_numpy(float))/scale
    measured=np.isfinite(arr).all(axis=1)
    myeloid_face=selected.interface_type.eq(MYE).to_numpy()
    match_parts=[]
    for idx in selected.groupby(["sample_id","anchor_cell_id","band"],sort=False,observed=True).indices.values():
        idx=idx[measured[idx]]
        target=idx[myeloid_face[idx]]
        control=idx[~myeloid_face[idx]]
        if len(target) and len(control):
            distance=((arr[target,None,:]-arr[None,control,:])**2).sum(axis=2)
            ii,jj=linear_sum_assignment(distance)
            match_parts.extend((target[ii],control[jj]))
    paired=selected.iloc[np.concatenate(match_parts)].copy()
    print("Matched interface rows",len(paired),flush=True)
    if paired.row.duplicated().any():
        raise ValueError("An interface row was reused in matched comparisons")
    qc=paired.groupby(STRATA+["band","interface_type"],observed=True).agg(
        paired_anchors=("anchor_cell_id","nunique"),n_rows=("row","size"),n_bins=("n_bins","sum"),
        umi=("raw_matrix_umi","sum"),median_area=("interface_area_um2","median"),
        median_length=("interface_length","median"),median_nucleus_distance=("distance_to_nucleus","median"),
        median_detected_genes=("detected_genes","median")).reset_index()
    qc.to_csv(out/"interface_matching_qc.csv",index=False)
    paired[["sample_id",*STRATA,"anchor_cell_id","band","interface_type","row"]].to_parquet(
        out/"interface_pairs.local.parquet",index=False)
    models=[]; raw={}; unpaired={}; adjusted={}; areas={}; patient=[]; sens=[]
    # Before geometric matching, retain all represented rows from anchors with both faces.
    for (sec,dom,state,band), d in selected.groupby(STRATA+["band"],observed=True):
        ids=d.groupby("anchor_cell_id").interface_type.nunique()
        d=d[d.anchor_cell_id.isin(ids[ids.eq(2)].index)]
        if len(d):
            effect,_=patient_paired(x,d,"raw_matrix_umi")
            unpaired.setdefault(f"{dom}|{state}|band_{band}",[]).append((sec,effect))
    for (sec,dom,state,band), d in paired.groupby(STRATA+["band"],observed=True):
        k=f"{dom}|{state}|band_{band}"
        effect,rates=patient_paired(x,d,"raw_matrix_umi")
        area_used=d.assign(area_units=d.interface_area_um2*1e6)
        area,_=patient_paired(x,area_used,"area_units")
        raw.setdefault(k,[]).append((sec,effect))
        areas.setdefault(k,[]).append((sec,area))
        host=ref.get((sec,dom,state,"Malignant"))
        # Use same-section, same-domain donor-state profiles for the observed adjacent state mix.
        # A domain pooled donor is kept as a documented fallback where a subtype has no interior.
        pool=donors.get((sec,dom))
        my_d=d[d.interface_type.eq(MYE)].groupby(["neighboring_domain","neighboring_state"],
                    observed=True).raw_matrix_umi.sum()
        weighted=[]
        fraction=0.
        for (nd,ns), count in my_d.items():
            profile=ref.get((sec,nd,ns,"Myeloid"))
            if profile is not None:
                fraction+=count/my_d.sum()
            else:
                profile=pool
            if profile is not None:
                weighted.append(profile*count/my_d.sum())
        donor=np.sum(weighted,axis=0) if weighted and (pool is not None or np.isclose(fraction,1.)) else None
        alphas={}
        for face,g in d.groupby("interface_type",observed=True):
            y=np.asarray(x[g.row].sum(axis=0)).ravel()
            alpha=estimate_mix(y,host,donor,calibration) if host is not None and donor is not None else np.nan
            alphas[face]=alpha
            models.append(dict(section_id=sec,domain=dom,state=state,band=band,face=face,
                alpha=alpha,calibration_umi=int(y[calibration].sum()),n_anchors=g.anchor_cell_id.nunique(),
                umi=int(y.sum()),umi_per_um2=y.sum()/g.interface_area_um2.sum(),
                subtype_reference_umi_fraction=fraction))
        corrected=np.full(x.shape[1],np.nan)
        if np.isfinite(list(alphas.values())).all():
            corrected=effect-(alphas[MYE]-alphas[MAL])*donor*1e6
            adjusted.setdefault(k,[]).append((sec,corrected))
        lead=(rates[MYE]+rates[MAL])>0
        patient.append(pd.DataFrame(dict(contrast=k,section_id=sec,gene=symbols[lead],
            raw_paired_CPM=effect[lead],matched_area_rate=area[lead],adjusted_paired_CPM=corrected[lead])))
        # Sensitivity uses thresholds defined by the empirical medians in the matched stratum.
        for column in ("n_bins","raw_matrix_umi","detected_genes"):
            gate=d[column].median()
            passing=d[d[column].ge(gate)].groupby("anchor_cell_id").interface_type.nunique().eq(2).sum()
            sens.append(dict(contrast=k,section_id=sec,dimension=column,empirical_median=gate,
                paired_anchors_passing=passing))

    m=pd.DataFrame(models)
    m.to_csv(out/"interface_contamination_model.csv",index=False)
    m.groupby(["domain","state","band","face"],observed=True).alpha.agg(["count","median","min","max"]).reset_index().to_csv(
        out/"interface_contamination_distance_profile.csv",index=False)
    patient=pd.concat(patient,ignore_index=True)
    patient.to_csv(out/"interface_patient_effects.csv.gz",index=False)
    pd.DataFrame(sens).to_csv(out/"interface_sensitivity_analysis.csv",index=False)
    pd.concat([summarize(unpaired,symbols.to_numpy(),detected,"unmatched_geometry_CPM_delta"),
               summarize(raw,symbols.to_numpy(),detected,"matched_CPM_delta")]).to_csv(
                   out/"interface_de_uncorrected.csv.gz",index=False)
    summarize(adjusted,symbols.to_numpy(),tested,"matched_mixture_residual_CPM_delta").to_csv(
        out/"interface_de_adjusted.csv.gz",index=False)
    summarize(areas,symbols.to_numpy(),detected,"matched_area_UMI_delta").to_csv(
        out/"interface_de_area.csv.gz",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","out","baseline","markers"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    run(a.root,a.out,a.baseline,a.markers)
