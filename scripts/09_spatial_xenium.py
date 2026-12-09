"""Step 9c: Xenium healthy skin (10x, 2 FFPE sections, Human Multi-Tissue and Cancer panel, ~380 genes).

Reference localisation in non-diseased skin. Only cell_feature_matrix.h5, cells.parquet, gene_panel.json and
analysis/clustering/gene_expression_graphclust/clusters.csv were extracted from the outs.zip files.
Graph-based clusters are labelled by marker signature (cluster-mean log expression z-scored across clusters);
for each candidate in the panel: mean expression and detection by labelled cluster, top cell type.
Output: results/spatial_xenium_healthy.tsv
"""
import importlib.util, json
import h5py, numpy as np, pandas as pd, scipy.sparse as sp

spec = importlib.util.spec_from_file_location("c", __file__.replace("09_spatial_xenium.py", "09_spatial_common.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
X = c.SP / "xenium_healthy_skin"


def load(sec):
    d = X / f"section_{sec}"
    with h5py.File(d / "cell_feature_matrix.h5", "r") as f:
        m = f["matrix"]; shape = m["shape"][:]
        M = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
        names = [x.decode() for x in m["features/name"][:]]; ftype = [x.decode() for x in m["features/feature_type"][:]]
        bc = [x.decode() for x in m["barcodes"][:]]
    keep = [i for i, t in enumerate(ftype) if t == "Gene Expression"]
    M = M[:, keep]; names = [names[i] for i in keep]
    cl = pd.read_csv(next(d.rglob("clusters.csv"))).set_index("Barcode").Cluster.reindex(bc)
    tot = np.asarray(M.sum(1)).ravel(); ok = tot >= 10
    lx = pd.DataFrame(np.log1p(M[ok].toarray() / tot[ok, None] * 100), columns=names)
    lx["cluster"] = cl.values[ok]; lx["section"] = sec
    return lx


def main():
    genes, _ = c.candidates()
    lx = pd.concat([load(1), load(2)], ignore_index=True)
    lx["cl"] = lx.section.astype(str) + "_" + lx.cluster.astype(str)
    gl = [g for g in lx.columns if g not in ("cluster", "section", "cl")]
    cm = lx.groupby("cl")[gl].mean(); cz = (cm - cm.mean()) / (cm.std() + 1e-9)
    sig = pd.DataFrame({s: cz[[m for m in mk if m in cz]].mean(1) for s, mk in c.SIGNATURES.items()
                        if s not in ("Th2_signature", "Th17_signature", "immune_infiltrate") and sum(m in cz for m in mk) >= 2})
    lab = sig.idxmax(1); lx["cell_type"] = lx.cl.map(lab)
    print("signatures usable in panel:", list(sig.columns)); print(lx.cell_type.value_counts().to_dict())
    rows = []
    for g in genes:
        r = {"gene": g, "in_xenium_panel": g in gl}
        if g in gl:
            m = lx.groupby("cell_type")[g].mean(); fr = (lx[g] > 0).groupby(lx.cell_type).mean()
            top = m.idxmax()
            r.update(xenium_top_celltype=top, xenium_top_mean=m.max(), xenium_top_frac=fr[top],
                     xenium_pct_cells=100 * (lx[g] > 0).mean(),
                     xenium_celltype_means="; ".join(f"{k}:{v:.3f}" for k, v in m.sort_values(ascending=False).head(4).items()))
        rows.append(r)
    res = pd.DataFrame(rows); res.to_csv(c.RES / "spatial_xenium_healthy.tsv", sep="\t", index=False)
    print(res[res.in_xenium_panel].round(3).to_string(index=False))
    print("cells:", len(lx), "| candidates in panel:", int(res.in_xenium_panel.sum()))


if __name__ == "__main__":
    main()
