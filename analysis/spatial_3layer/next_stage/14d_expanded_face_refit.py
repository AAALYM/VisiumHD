"""Refit the first interface band under an exclusive one-bin segmentation expansion."""
import argparse
import importlib
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.ndimage import shift

native = importlib.import_module("10_build_interface_gene_matrix")
mixture = importlib.import_module("14_revise_interface_mixture")


def make_faces(ownership, nuclei, focal, lineage, section):
    # Only assign a face when every occupied edge identifies one same-section neighbour.
    r, c = np.nonzero(focal[ownership] & ~nuclei)
    u = ownership[r, c]
    neighbour = np.zeros(len(r), dtype=np.int32)
    ambiguous = np.zeros(len(r), dtype=bool)
    for step in native.CARDINAL:
        v = shift(ownership, step, order=0, prefilter=False)[r, c]
        incident = (v > 0) & (u != v)
        eligible = incident & (section[v] == section[u]) & np.isin(lineage[v], [1, 2])
        ambiguous |= (incident & ~eligible) | (eligible & (neighbour > 0) & (neighbour != v))
        neighbour[eligible] = v[eligible]
    keep = (neighbour > 0) & ~ambiguous
    return pd.DataFrame({"row": r[keep], "col": c[keep], "cell_id": u[keep],
                         "face": lineage[neighbour[keep]]})


def expand(ownership, allowed, sentinel):
    # Fill only a formerly empty grid bin with one unambiguous cardinal owner.
    candidate = np.zeros_like(ownership)
    conflict = np.zeros(ownership.shape, dtype=bool)
    empty = (ownership == 0) & allowed
    for step in native.CARDINAL:
        donor = shift(ownership, step, order=0, prefilter=False)
        hit = empty & (donor > 0)
        conflict |= hit & (candidate > 0) & (candidate != donor)
        candidate[hit & (candidate == 0)] = donor[hit & (candidate == 0)]
    result = ownership.copy()
    assigned = (candidate > 0) & ~conflict
    result[assigned] = candidate[assigned]
    result[conflict] = sentinel
    return result


def run(a):
    atlas = pd.read_parquet(a.baseline / "cell_metadata.parquet")
    panel = pd.read_csv(a.markers)
    marker_sets = [set(panel.loc[panel.final_lineage.eq(k), "gene"]) for k in ("Malignant", "Myeloid")]
    records = []
    coverage = []
    for sample, cell in atlas.groupby("sample_id", observed=True):
        # Frozen nuclear mask and internal references isolate altered face ownership.
        grid = pd.read_parquet(a.source / f"bin_to_cell_grid_{sample}.parquet")
        folder = a.native / f"native_{sample}"
        refs = pd.read_parquet(folder / "interface_metadata.parquet")
        old_counts = sparse.load_npz(folder / "interface_gene_counts.npz")
        frozen_axis = pd.read_csv(folder / "interface_gene_index.csv")
        sites = cell[cell.final_lineage.eq("Malignant") & cell.state_fine.eq("Proliferation") &
                     cell.domain.isin(["D4_ProliferativeCore", "D6_FibroticECM"])]
        sentinel = int(max(grid.cell_id.max(), cell.cell_id.max())) + 1
        lineage = np.zeros(sentinel + 1, dtype=np.int8)
        section = np.full(sentinel + 1, -1, dtype=np.int8)
        focal = np.zeros(sentinel + 1, dtype=bool)
        lineage[cell.cell_id] = np.select(
            [cell.final_lineage.eq("Malignant"), cell.final_lineage.eq("Myeloid")], [1, 2])
        section[cell.cell_id] = pd.factorize(cell.section_id)[0]
        focal[sites.cell_id] = True
        with tarfile.open(a.archive / f"{sample}.tar") as archive:
            metadata = next(e for e in archive if e.name.startswith(sample + "/2.Basic_analysis/") and
                            e.name.endswith("/feature_slice.h5"))
            with archive.extractfile(metadata) as stream, h5py.File(stream, "r") as feature:
                import json

                axes = json.loads(feature.attrs["metadata_json"])
                shape = (axes["nrows"], axes["ncols"])
            r, c = grid.array_row.to_numpy(), grid.array_col.to_numpy()
            owner = np.zeros(shape, dtype=np.int32)
            allowed = np.zeros(shape, dtype=bool)
            nuclei = np.zeros(shape, dtype=bool)
            # Convert the native unowned sentinel before testing empty bins.
            owner[r, c] = grid.cell_id.clip(lower=0)
            allowed[r, c] = True
            nuclei[r, c] = grid.in_nucleus
            changed = expand(owner, allowed, sentinel)
            faces = pd.concat([
                make_faces(mask, nuclei, focal, lineage, section).assign(mask=label)
                for label, mask in [("frozen", owner), ("expanded_2um", changed)]
            ], ignore_index=True)
            support = faces[["cell_id", "mask", "face"]].drop_duplicates().groupby("cell_id").size()
            common = support[support.eq(4)].index
            coverage.append((sample, faces.cell_id.nunique(), len(common)))
            faces = faces[faces.cell_id.isin(common)].merge(
                sites[["cell_id", "section_id", "domain"]], on="cell_id", validate="many_to_one")
            if faces.empty:
                continue
            bins = faces[["row", "col"]].drop_duplicates().reset_index(drop=True)
            raw = next(e for e in archive if e.name.endswith("/square_002um_raw_feature_bc_matrix.h5"))
            with archive.extractfile(raw) as stream, h5py.File(stream, "r") as feature:
                new_counts, genes, _, _ = native.raw_square_counts(
                    feature, bins, np.arange(len(bins)), shape, len(bins))
        positions = pd.Index(frozen_axis.gene_id).get_indexer(genes.gene_id)
        if (positions < 0).any():
            raise ValueError("Missing gene ID in frozen reference")
        faces = faces.merge(bins.assign(bin_row=np.arange(len(bins))), on=["row", "col"], validate="many_to_one")
        bits = genes.gene.isin(marker_sets[0] ^ marker_sets[1]).to_numpy()
        rank = pd.factorize(genes.gene.where(bits))[0]
        marker = bits & (rank % 2 == 0)

        # Hold the reference fixed across both masks and use the exact raw face counts.
        for (sec, domain), part in faces.groupby(["section_id", "domain"]):
            ref = refs[refs.section_id.eq(sec) & refs.layer1_domain.eq(domain) & refs.interface_type.eq("Internal")]
            host = ref[ref.anchor_lineage.eq("Malignant") & ref.anchor_state.eq("Proliferation")]
            donor = ref[ref.anchor_lineage.eq("Myeloid")]
            if host.empty or donor.empty:
                continue
            host_rate = np.asarray(old_counts[host.index].sum(axis=0)).ravel()[positions]
            donor_by_state = [np.asarray(old_counts[d.index].sum(axis=0)).ravel()[positions]
                              for _, d in donor.groupby("anchor_state", observed=True)]
            donor_rates = [v / v.sum() for v in donor_by_state if v.sum() > 0]
            if not host_rate.sum() or not donor_rates:
                continue
            host_rate = host_rate / host_rate.sum()
            donor_rate = np.mean(donor_rates, axis=0)
            for (mask, face), rows in part.groupby(["mask", "face"]):
                counts = np.asarray(new_counts[rows.bin_row].sum(axis=0)).ravel()
                if counts.sum() == 0:
                    continue
                alpha, lo, hi = mixture.fit(counts / counts.sum(), host_rate, donor_rate, marker, counts.sum())
                records.append((sample, sec, domain, mask, native.SIDE[face], rows.cell_id.nunique(),
                                len(rows), int(counts.sum()), alpha, lo, hi))
    pd.DataFrame(coverage, columns=["sample_id", "any_face_anchors", "common_dual_face_anchors"]).to_csv(
        a.out / "expanded_face_support.csv", index=False)
    pd.DataFrame(records, columns=[
        "sample_id", "section_id", "domain", "mask", "face", "anchors", "bins", "umi", "alpha", "alpha_lo", "alpha_hi",
    ]).to_csv(a.out / "expanded_face_mixture_refit.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "source", "archive", "native", "markers", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    run(parser.parse_args())
