"""Step 9g (prep for RCTD): export the scRNA reference and Visium sections as MatrixMarket for spacexr.

Reference: Reynolds 2021, the same 16 merged cell types and the same sampled cells (<= 1000 per type, seed 0)
as the NNLS deconvolution (09_spatial_deconv.py); raw counts.
Genes: per type the top 300 genes by log2FC vs the mean of the other types (CP10k >= 0.5), plus candidates,
restricted to genes present in both Visium datasets. RCTD selects its own DE genes from this set.
Spots: GSE206391 (all sections) and GSE197023 L / NL, true total UMI per spot kept as nUMI.
Output: work/spatial/rctd/{reference.mtx, reference_cells.tsv, genes.tsv, <sample>.mtx, <sample>_spots.tsv}
"""
import importlib.util, re
import h5py, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio


def load(name):
    s = importlib.util.spec_from_file_location(name, __file__.replace("09_spatial_rctd_prep.py", f"{name}.py"))
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


d = load("09_spatial_deconv")
OUT = d.OUTW / "rctd"; OUT.mkdir(parents=True, exist_ok=True)


def sampled_reference():
    import anndata as ad
    a = ad.read_h5ad(d.REY, backed="r"); lab = a.obs["full_clustering"].astype(str).values; a.file.close()
    t = np.array([d.map_type(x) for x in lab], dtype=object)
    rng = np.random.default_rng(0); pick = []
    for ty in sorted({x for x in t if x}):      # same order and seed as 09_spatial_deconv.reference()
        idx = np.where(t == ty)[0]; pick.append(rng.choice(idx, min(d.N_PER_TYPE, len(idx)), replace=False))
    pick = np.sort(np.concatenate(pick))
    with h5py.File(d.REY, "r") as h:
        M = h["raw"]["X"]; indptr = M["indptr"][:]; n = len(indptr) - 1; ncol = M.attrs["shape"][1]
        rv = h["raw"]["var"]; genes = rv[rv.attrs.get("_index", "_index")][:].astype(str)
        rows = []
        for s in range(0, n, d.CHUNK):
            e = min(n, s + d.CHUNK); sel = pick[(pick >= s) & (pick < e)] - s
            if len(sel) == 0: continue
            a_, b_ = indptr[s], indptr[e]
            rows.append(sp.csr_matrix((M["data"][a_:b_], M["indices"][a_:b_], indptr[s:e + 1] - a_), shape=(e - s, ncol))[sel])
    return sp.vstack(rows).tocsr(), t[pick], genes


def main():
    X, types, genes = sampled_reference()
    P, _ = d.reference()
    f = h5py.File(d.vis.H5, "r"); v1 = set(d.vis.dec(f["var/gene_name"][:])); f.close()
    v2 = None
    for name, buf in d.rep.samples("GSE197023"):
        import io
        with h5py.File(io.BytesIO(buf), "r") as h: v2 = {x.decode() for x in h["matrix/features/name"][:]}
        break
    common = v1 & v2
    cp = P.loc[:, [g for g in P.columns if g in common]] * 1e4; sel = set()
    for ty in cp.index:
        lfc = np.log2((cp.loc[ty] + 0.01) / (cp.drop(ty).mean(0) + 0.01))
        sel |= set(lfc[(cp.loc[ty] >= 0.5)].nlargest(300).index)
    cand, _ = d.c.candidates()
    sel |= {g for g in cand if g in common}
    pos = {g: i for i, g in enumerate(genes)}; genes_out = sorted(g for g in sel if g in pos)   # candidates absent from the atlas are dropped
    print("genes exported:", len(genes_out))
    nUMI = np.asarray(X.sum(1)).ravel()
    sio.mmwrite(OUT / "reference.mtx", X[:, [pos[g] for g in genes_out]].T.tocsc().astype(np.int32))  # genes x cells
    pd.DataFrame({"cell": [f"c{i}" for i in range(X.shape[0])], "type": types, "nUMI": nUMI}).to_csv(
        OUT / "reference_cells.tsv", sep="\t", index=False)
    pd.Series(genes_out).to_csv(OUT / "genes.tsv", index=False, header=False)
    for reader in (d.read_206391, d.read_197023):
        Xs, meta = reader(genes_out)
        Xs = Xs.reindex(columns=genes_out).fillna(0)
        if reader is d.read_206391:
            keep = meta.disease.isin(["AD", "PSO", "LP"]).values
        else:
            keep = np.ones(len(meta), bool)
        for unit, idx in meta[keep].groupby("unit").indices.items():
            rows = meta[keep].index[idx]
            m = meta.loc[rows]; safe = re.sub(r"[^A-Za-z0-9_.-]", "_", unit)
            sio.mmwrite(OUT / f"{safe}.mtx", sp.csc_matrix(Xs.loc[rows].values.T.astype(np.int32)))
            m.assign(spot=[f"{ds}_{i}" for ds, i in zip(m.dataset, rows)], row=rows).to_csv(OUT / f"{safe}_spots.tsv", sep="\t", index=False)
        print(reader.__name__, "units:", meta[keep].unit.nunique(), flush=True)
    # sections of AD / psoriasis patients with both L and NL (the set RCTD is run on)
    rows = []
    for f in OUT.glob("*_spots.tsv"):
        m = pd.read_csv(f, sep="\t", dtype={"patient": str}, usecols=["dataset", "patient", "disease", "biopsy"], nrows=1)
        rows.append(dict(file=f.name[:-len("_spots.tsv")], **m.iloc[0].to_dict()))
    u = pd.DataFrame(rows); u = u[u.disease.isin(["AD", "PSO"])]
    p = u.groupby(["dataset", "disease", "patient"]).biopsy.nunique().reset_index().query("biopsy == 2")
    s = u.merge(p[["dataset", "disease", "patient"]]).sort_values(["dataset", "disease", "patient", "biopsy"])
    (OUT / "units_paired.txt").write_text("\n".join(s.file) + "\n")


if __name__ == "__main__":
    main()
