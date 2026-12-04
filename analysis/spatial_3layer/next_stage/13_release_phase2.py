"""Publish only approved aggregate artifacts, with marker and raw-count audit annotations."""
import argparse
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from scipy import sparse


def spatial_example(root,out,baseline):
    """Write a private anchor-coordinate visualization input, never a public data table."""
    res=pd.read_csv(out/"interface_de_adjusted.csv.gz")
    focus=res[res.contrast.eq("D4_ProliferativeCore|Proliferation|band_0")]
    if focus.empty:
        return
    marker=pd.read_csv(out/"interface_gene_detection_summary.csv")
    focus=focus.merge(marker[["gene","calibration"]],on="gene")
    focus=focus.loc[~focus.calibration].copy()
    focus["abs_effect"]=focus.effect.abs()
    gene=focus.sort_values(["FDR","abs_effect"],ascending=[True,False]).gene.iat[0]
    meta=pd.read_parquet(baseline/"cell_metadata.parquet",columns=["sample_id","cell_id","section_id","x_um","y_um"])
    rows=[]
    for sample in ("1_merged","2_merged"):
        p=root/f"native_{sample}"
        g=pd.read_csv(p/"interface_gene_index.csv")
        idx=g.matrix_col[g.gene.eq(gene)].to_numpy()
        r=pd.read_parquet(p/"interface_metadata.parquet")
        r=r.loc[r.interface_type.isin(["Malignant_facing","Myeloid_facing"]) & r.band.eq(0)
           & r.layer1_domain.eq("D4_ProliferativeCore") & r.anchor_state.eq("Proliferation") & r.raw_matrix_umi.gt(0)].copy()
        if not len(idx) or r.empty:
            continue
        x=sparse.load_npz(p/"interface_gene_counts.npz").tocsr()
        r["transcripts"]=np.asarray(x[r.matrix_row][:,idx].sum(axis=1)).ravel()
        d=r.groupby(["sample_id","anchor_cell_id","interface_type"]).agg(
            count=("transcripts","sum"),umi=("raw_matrix_umi","sum")).reset_index()
        d=d.merge(meta,left_on=["sample_id","anchor_cell_id"],right_on=["sample_id","cell_id"],validate="many_to_one")
        d["CPM"]=1e6*d["count"]/d.umi
        d["gene"]=gene
        rows.append(d)
    if rows:
        pd.concat(rows).to_csv(out/"private_spatial_example.local.csv",index=False)


def release(out, public, native, state_core, panels):
    """The public selection is explicit; no count matrix or cell identifiers are copied."""
    public.mkdir(exist_ok=False,parents=True)
    files=[
        "state_distance_enrichment.csv","state_contact_enrichment.csv","state_distance_patient_consistency.csv",
        "state_noncontact_state_composition.csv","de_execution.csv","de_coverage.csv","de_session.txt",
        "layer1_layer2_patient_effects.csv.gz","continuous_contact_diagnostics.csv","contact_metric_sensitivity.csv",
        "contact_metric_pair_coverage.csv","contact_metric_expression_sensitivity.csv",
        "layer1_layer2_enrichment.csv","layer1_layer2_pathway_comparison.csv",
        "interface_gene_detection_summary.csv","interface_matching_qc.csv","interface_patient_coverage.csv",
        "interface_controls_coverage.csv","interface_contamination_model.csv","interface_contamination_distance_profile.csv",
        "interface_de_uncorrected.csv.gz","interface_de_adjusted.csv.gz","interface_de_area.csv.gz",
        "interface_patient_effects.csv.gz","interface_sensitivity_analysis.csv","interface_pathway_enrichment.csv",
        "cross_scale_cell_patient_overlap.csv","cross_scale_gene_concordance.csv","cross_scale_gene_effects.csv.gz",
        "cross_scale_pathways.csv","cross_scale_program_candidates.csv","continuous_contact_curve.csv",
        "pseudo_interface_summary.csv","native_display_feature_audit.csv",
        "interface_candidate_diagnostics.csv.gz","interface_mixture_boundary_sensitivity.csv"
    ]
    for f in files:
        shutil.copyfile(out/f,public/f)
    shutil.copyfile(out/"continuous_contact_effects_audited.csv",public/"continuous_contact_effects.csv")
    shutil.copyfile(out/"spatial_qc/spatial_permutation_qc.csv",public/"spatial_permutation_qc.csv")
    pd.concat([pd.read_csv(native/f"native_{s}"/"native_umi_qc.csv") for s in ("1_merged","2_merged")]).to_csv(
        public/"native_umi_qc.csv",index=False)
    core=pd.read_csv(state_core)
    panel=pd.read_csv(panels)
    affected=set(core.gene)|set(panel.gene)
    by_state={s:set(g.gene) for s,g in core.groupby("state")}
    for l in (1,2):
        file=f"layer{l}_de_results.csv.gz"
        d=pd.read_csv(out/file)
        state=d.contrast.str.split("|").str[2]
        d["known_anchor_scoring_gene"]=[g in by_state.get(s,()) for g,s in zip(d.gene,state)]
        d["known_route_A_input_panel_gene"]=d.gene.isin(affected)
        d.to_csv(public/file,index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("out","baseline","public","native","state-core","panels"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    cov=pd.read_parquet(a.out/"contact_covariates.local.parquet")
    focus=cov[cov.domain.isin(["D4_ProliferativeCore","D6_FibroticECM"])&cov.state_fine.eq("Proliferation")]
    focus.groupby(["section_id","domain","mye_neighbor_fraction"],observed=True).agg(
        mean_score=("mal_mp_z_UCell_Proliferation","mean"),
        n=("mal_mp_z_UCell_Proliferation","count")).reset_index().to_csv(a.out/"continuous_contact_curve.csv",index=False)
    pseudo=pd.concat([pd.read_csv(a.out/f"pseudo_{s}.csv.gz") for s in ("1_merged","2_merged")])
    pseudo=pseudo.groupby(["section_id","domain","gene"],observed=True).agg(
        n_anchors=("n_anchors","first"),pseudo_CPM_delta=("pseudo_CPM_delta","sum")).reset_index()
    q=pd.read_csv(a.out/"interface_patient_effects.csv.gz")
    q=q[q.contrast.str.contains(r"\|Proliferation\|band_0$",regex=True)].copy()
    q["domain"]=q.contrast.str.split("|").str[0]
    mix=pd.read_csv(a.out/"interface_contamination_model.csv")
    status=(mix.assign(interior=mix.alpha.gt(0)&mix.alpha.lt(1))
            .groupby(["section_id","domain","state","band"]).interior.sum().rename("interior_fits").reset_index())
    f=mix.merge(status,on=["section_id","domain","state","band"])
    f.assign(endpoint_fit=f.alpha.isin([0,1])).groupby(["domain","state","band","face"],observed=True).agg(
        n_fitted=("alpha","count"),n_endpoint=("endpoint_fit","sum"),
        median_alpha=("alpha","median"),
        median_alpha_excluding_endpoints=("alpha",lambda s:s[s.gt(0)&s.lt(1)].median())
    ).reset_index().to_csv(a.out/"interface_mixture_boundary_sensitivity.csv",index=False)
    joined=q.merge(pseudo,on=["section_id","domain","gene"])
    results=[]
    for key,g in joined.groupby(["section_id","domain"],observed=True):
        results.append((*key,len(g),g.n_anchors.iat[0],g.pseudo_CPM_delta.corr(g.adjusted_paired_CPM,method="spearman")))
    pd.DataFrame(results,columns=["section_id","domain","gene_overlap","internal_paired_anchors","spearman_with_adjusted"]).to_csv(
        a.out/"pseudo_interface_summary.csv",index=False)
    spatial_example(a.native,a.out,a.baseline)
    release(a.out,a.public,a.native,a.state_core,a.panels)
