"""Native 2-µm grid, disjoint interface bands and exact interface-by-gene counts."""
import argparse
import json
from pathlib import Path
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

SIDE = {1: "Malignant_facing", 2: "Myeloid_facing", 3: "Malignant_facing_myeloid",
        4: "Nuclear_core", 5: "Internal", -1: "Ambiguous"}
CARDINAL = ((1, 0), (-1, 0), (0, 1), (0, -1))


def read_slice(group):
    """Native Space Ranger feature slice stores integer row, column and value arrays."""
    r, c, x = (group[k][:] for k in ("row", "col", "data"))
    if not np.issubdtype(x.dtype, np.integer) or (x < 0).any():
        raise ValueError("Expected nonnegative native integer counts")
    return r.astype(np.int64), c.astype(np.int64), x


def geometry(h, meta, grid_path):
    """Use the existing grid, validate its ownership against the native masks."""
    shape = json.loads(h.attrs["metadata_json"])
    nr, nc = shape["nrows"], shape["ncols"]
    grid = pd.read_parquet(grid_path, columns=["array_row","array_col","cell_id","in_nucleus","total_umi"])
    rr = grid.array_row.to_numpy(np.int64)
    cc = grid.array_col.to_numpy(np.int64)
    if (rr < 0).any() or (rr >= nr).any() or (cc < 0).any() or (cc >= nc).any():
        raise ValueError("Grid coordinate outside native bounds")
    linear = rr*nc+cc
    if len(np.unique(linear)) != len(linear):
        raise ValueError("Duplicated grid positions")
    owner = np.zeros((nr,nc), dtype=np.int32)
    owner[rr,cc] = grid.cell_id.to_numpy(np.int32)
    native_r,native_c,native_cell = read_slice(h["segmentations/cell_segmentation_mask"])
    known = owner[native_r,native_c] != 0
    if not np.array_equal(owner[native_r[known],native_c[known]],native_cell[known]):
        raise ValueError("Native ownership differs from local grid")
    nuc = np.zeros((nr,nc), dtype=bool)
    nuc[rr,cc] = grid.in_nucleus.to_numpy(bool)
    grid_depth = np.zeros((nr,nc), dtype=np.uint32)
    grid_depth[rr,cc] = grid.total_umi.to_numpy(np.uint32)
    nrow,ncol,total = read_slice(h["umis/total"])
    if not np.array_equal(grid_depth[nrow,ncol],total):
        raise ValueError("Native total UMI differs from grid")
    if grid_depth.sum(dtype=np.uint64) != total.sum(dtype=np.uint64):
        raise ValueError("Grid has unmatched positive UMI")
    # Unknown assigned owners and cross-section contact geometry are explicitly excluded.
    ids = meta.cell_id.to_numpy(np.int64)
    stride = int(max(owner.max(),ids.max()))+1
    kind = np.zeros(stride,np.int8)
    kind[ids] = np.where(meta.final_lineage.eq("Malignant"),1,
                         np.where(meta.final_lineage.eq("Myeloid"),2,3))
    sec = np.full(stride,-1,np.int8)
    sec[ids] = pd.factorize(meta.section_id)[0]
    row,col = np.nonzero(((kind[owner]==1)|(kind[owner]==2)) & ~nuc)
    u = owner[row,col]
    flags = np.zeros(len(row),np.uint8)
    near = np.zeros(len(row),np.int32)
    shared = np.zeros(len(row),np.uint8)
    for dr,dc in CARDINAL:
        r,c = row+dr,col+dc
        inside = (r>=0)&(r<nr)&(c>=0)&(c<nc)
        v = np.zeros(len(row),np.int32)
        v[inside] = owner[r[inside],c[inside]]
        diff = (v>0)&(v!=u)
        valid = diff&(sec[v]==sec[u])
        k = kind[v]
        useful = valid&(k<=2)&(k>0)
        flags[useful] |= k[useful].astype(np.uint8)
        flags[diff&(~useful)] |= 4
        flags[useful&(near>0)&(near!=v)] |= 8
        near[useful] = v[useful]
        shared += useful
    malignant = kind[u]==1
    m1 = np.unique(u[malignant&(flags==1)])
    m2 = np.unique(u[malignant&(flags==2)])
    anchors = np.intersect1d(m1,m2,assume_unique=True)
    remote = []
    for _, section in meta.groupby("section_id",observed=True):
        target = section[section.final_lineage.eq("Malignant")]
        donor = section[section.final_lineage.eq("Myeloid")]
        if len(donor):
            d = cKDTree(donor[["x_um","y_um"]]).query(target[["x_um","y_um"]])[0]
            remote.extend(target.cell_id[d>50].to_list())
    remote_owner = np.zeros(stride,dtype=bool)
    remote_owner[np.intersect1d(m1,remote)] = True
    anchored = np.zeros(stride,bool)
    anchored[anchors] = True
    reverse = (~malignant)&(flags==1)&anchored[near]
    forward = malignant&((anchored[u]&((flags==1)|(flags==2)))|(remote_owner[u]&(flags==1)))
    valid = reverse|forward
    facing = np.where(reverse,3,flags).astype(np.int8)
    focal = np.where(reverse,near,u).astype(np.int32)
    # Register boundary seeds then extend two grid steps within the same owner.
    # Mixed/unknown seeds are excluded, and equal-distance incompatible seeds are ambiguous.
    label = np.zeros((nr,nc),np.int32)
    boundary = np.flatnonzero(valid)
    seed_key = (focal[valid].astype(np.int64)*stride+near[valid])*8+facing[valid]
    # Reverse-facing key must retain the physical myeloid owner.
    seed_key[reverse[valid]] = (focal[valid][reverse[valid]].astype(np.int64)*stride+
        u[valid][reverse[valid]])*8+3
    uniq, code = np.unique(seed_key, return_inverse=True)
    label[row[valid],col[valid]] = code+1
    bad = (flags>0)&~valid
    label[row[bad],col[bad]] = -1
    depth = np.full((nr,nc),-1,np.int8)
    depth[row[valid],col[valid]] = 0
    # Cardinal graph distance bands are [0,2), [2,4), [4,6) µm.
    from scipy.ndimage import shift
    for band in (1,2):
        nxt = np.zeros_like(label)
        for dr,dc in CARDINAL:
            prev = shift(np.where(depth==band-1,label,0), (dr,dc), order=0, prefilter=False)
            prev_owner = shift(owner,(dr,dc),order=0,prefilter=False)
            take = (prev!=0)&(owner==prev_owner)&(label==0)&~nuc
            conflict = take&(nxt!=0)&(nxt!=prev)
            take &= nxt==0
            nxt[take] = prev[take]
            nxt[conflict] = -1
        take = nxt!=0
        label[take] = nxt[take]
        depth[take] = band

    # Keep same-owner malignant and myeloid cores/interiors for independent reference profiles.
    myeloid_ref = np.zeros(stride, dtype=bool)
    myeloid_ref[u[reverse]] = True
    use = anchored[owner] | remote_owner[owner] | myeloid_ref[owner] | (label>0)
    r,c = np.nonzero(use)
    id_at = owner[r,c]
    tag = label[r,c]
    band = depth[r,c]
    face = np.where(nuc[r,c],4,np.where(tag<0,-1,5)).astype(np.int8)
    anchor = id_at.copy()
    neighbor = np.zeros(len(r),np.int32)
    pos = tag>0
    val = uniq[tag[pos]-1]
    face[pos] = val%8
    anchor[pos] = val//8//stride
    neighbor[pos] = val//8%stride
    bins = pd.DataFrame(dict(row=r,col=c,owner=id_at,anchor_cell_id=anchor,neighboring_cell_id=neighbor,
        interface_code=face,band=band,total_umi=grid_depth[r,c]))
    # Distance to the nearest nuclear bin of that same physical owner.
    distance = np.full(len(bins), np.nan)
    coords = bins[["row","col"]].to_numpy()
    for index in bins.groupby("owner",sort=False).indices.values():
        index = np.asarray(index)
        is_nucleus = nuc[r[index],c[index]]
        if is_nucleus.any():
            distance[index] = cKDTree(coords[index[is_nucleus]]).query(coords[index])[0]*2
    bins["distance_to_nucleus_um"] = distance
    bins["remote_control"] = remote_owner[anchor]
    # Length from distinct cardinal seed edges, independently of expanded area.
    length = pd.Series(shared[boundary]*2).groupby(code).sum()
    return bins, uniq, length, anchors, (nr,nc), stride


def raw_square_counts(h, bins, ir, shape, n_interfaces):
    """Match 10x square_002um barcodes to explicit coordinates and aggregate raw counts."""
    matrix=h["matrix"]
    gene=pd.DataFrame(dict(gene_id=matrix["features/id"].asstr()[:],
        gene=matrix["features/name"].asstr()[:],feature_type=matrix["features/feature_type"].asstr()[:]))
    if gene.gene_id.duplicated().any():
        raise ValueError("Duplicate native feature identifiers")
    ridx=np.full(shape,-1,np.int32)
    ridx[bins.row,bins.col]=np.arange(len(bins),dtype=np.int32)
    indices=[]; rows=[]; arrays=[]
    seen=np.zeros(len(bins),bool)
    per_bin=np.zeros(len(bins),np.int64)
    bar=matrix["barcodes"]
    ptr=matrix["indptr"]
    for start in range(0,len(bar),131072):
        stop=min(start+131072,len(bar))
        labels=bar[start:stop].astype("S20")
        # Space Ranger native barcodes are s_002um_ROW_COL-GEMGROUP.
        if not np.all(np.char.startswith(labels,b"s_002um_")):
            raise ValueError("Unexpected native barcode prefix")
        byte=labels.view("S1").reshape(-1,20)
        rr=np.ascontiguousarray(byte[:,8:13]).view("S5").ravel().astype(np.int32)
        cc=np.ascontiguousarray(byte[:,14:19]).view("S5").ravel().astype(np.int32)
        if (rr<0).any() or (rr>=shape[0]).any() or (cc<0).any() or (cc>=shape[1]).any():
            raise ValueError("Raw barcode coordinate outside native grid")
        sel=ridx[rr,cc]
        take=sel>=0
        if not take.any():
            continue
        chosen=sel[take]
        if seen[chosen].any() or len(np.unique(chosen))!=len(chosen):
            raise ValueError("Selected coordinate has duplicated raw barcode")
        seen[chosen]=True
        bounds=ptr[start:stop+1].astype(np.int64)
        expanded=np.repeat(sel,np.diff(bounds))
        keep=expanded>=0
        values=matrix["data"][bounds[0]:bounds[-1]][keep]
        if not np.issubdtype(values.dtype,np.integer) or (values<0).any():
            raise ValueError("Invalid raw matrix value")
        selected_bins=expanded[keep]
        np.add.at(per_bin,selected_bins,values)
        rows.append(ir[selected_bins].astype(np.int32))
        indices.append(matrix["indices"][bounds[0]:bounds[-1]][keep].astype(np.int32))
        arrays.append(values.astype(np.int64))
    raw=sparse.coo_matrix((np.concatenate(arrays),(np.concatenate(rows),np.concatenate(indices))),
                          shape=(n_interfaces,len(gene))).tocsr()
    raw.eliminate_zeros()
    if not np.array_equal(np.asarray(raw.sum(axis=1)).ravel(),np.bincount(ir,weights=per_bin,minlength=n_interfaces)):
        raise ValueError("Matrix row sums differ from raw barcoded bin sums")
    return raw,gene,per_bin,seen


def run(a):
    """Aggregate native integer counts to single-owner interface rows and save row indexes."""
    m = pd.read_parquet(a.baseline/"cell_metadata.parquet")
    m = m[m.sample_id.eq(a.sample)].copy()
    a.out.mkdir(parents=True,exist_ok=False)
    with tarfile.open(a.archive,"r") as tar:
        entry = next(x for x in tar if x.name.startswith(a.sample+"/2.Basic_analysis/")
                     and x.name.endswith("/feature_slice.h5"))
        with tar.extractfile(entry) as raw, h5py.File(raw,"r") as h:
            bins, uniq, lengths, anchors, shape, stride = geometry(h,m,a.grid)
            cols = ["anchor_cell_id","owner","neighboring_cell_id","interface_code","band"]
            ir = bins.groupby(cols,sort=True,observed=True).ngroup().to_numpy()
            grouped = bins.groupby(cols,sort=True,observed=True)
            meta = grouped.agg(n_bins=("row","size"),grid_total_umi=("total_umi","sum"),
                distance_to_nucleus=("distance_to_nucleus_um","median"),
                remote_control=("remote_control","first")).reset_index()
            meta["interface_area_um2"] = meta.n_bins*4
            meta["interface_type"] = meta.interface_code.map(SIDE)
            meta["distance_band"] = meta.band.map({0:"0–2",1:"2–4",2:"4–6"}).fillna("control")
            meta["assignment_confidence"] = np.where(meta.interface_code.lt(0),"excluded","exclusive")
            # Cardinal seed length is shared with every band of that interface.
            bound_key = ((meta.anchor_cell_id.astype(np.int64)*stride+
                          meta.neighboring_cell_id)*8+meta.interface_code)
            meta["interface_length"] = bound_key.map(pd.Series(lengths.to_numpy(),index=uniq[lengths.index]))
            for prefix,key in [("anchor","anchor_cell_id"),("neighboring","neighboring_cell_id")]:
                add=m[["cell_id","patient_id","section_id","sample_id","domain","final_lineage","state_fine"]]
                additive = {"cell_id":key,"domain": "layer1_domain" if prefix=="anchor" else "neighboring_domain",
                            "final_lineage":prefix+"_lineage","state_fine":prefix+"_state"}
                if prefix=="neighboring":
                    add=add[["cell_id","domain","final_lineage","state_fine"]]
                meta=meta.merge(add.rename(columns=additive),on=key,how="left",validate="many_to_one",sort=False)
        print(a.sample,"anchors",len(anchors),"bins",len(bins),"interface rows",len(meta),flush=True)
        entry=next(x for x in tar if x.name.endswith("/square_002um_raw_feature_bc_matrix.h5"))
        with tar.extractfile(entry) as file,h5py.File(file,"r") as h:
            matrix,gene,per_bin,seen=raw_square_counts(h,bins,ir,shape,len(meta))
            meta["raw_matrix_umi"]=np.asarray(matrix.sum(axis=1)).ravel()
            expected=bins.total_umi.to_numpy(dtype=np.int64)
            qc=pd.DataFrame([dict(sample_id=a.sample,n_bins=len(bins),matched_raw_barcodes=int(seen.sum()),
                unmatched_positive_grid=int(((~seen)&(expected>0)).sum()),discordant_bins=int((per_bin!=expected).sum()),
                native_total=int(expected.sum()),raw_matrix_total=int(per_bin.sum()),
                raw_larger_bins=int((per_bin>expected).sum()),raw_smaller_bins=int((per_bin<expected).sum()))])
            qc.to_csv(a.out/"native_umi_qc.csv",index=False)
            print(qc.to_string(index=False),flush=True)
            if ((~seen)&(expected>0)).any():
                raise ValueError("Positive legacy UMI lacked a raw barcode")
            # For gene-level work the exact native raw matrix is authoritative.
            # The legacy feature-slice total is retained solely as a separate audit measure.
            meta["total_umi"]=meta.raw_matrix_umi
            meta["detected_genes"]=np.diff(matrix.indptr)
            meta["matrix_row"]=np.arange(len(meta))
            gene["matrix_col"]=np.arange(len(gene))
            sparse.save_npz(a.out/"interface_gene_counts.npz",matrix)
            meta.to_parquet(a.out/"interface_metadata.parquet",index=False)
            meta[["matrix_row",*cols]].to_csv(a.out/"interface_row_index.csv",index=False)
            gene.to_csv(a.out/"interface_gene_index.csv",index=False)
            print(a.sample,"verified native counts",matrix.nnz,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","grid","baseline","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--sample",required=True)
    run(p.parse_args())
