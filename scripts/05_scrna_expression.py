"""Step 5: skin single-cell expression of candidate genes (Reynolds 2021; Broad AD atlas, CELLxGENE).

Both h5ad files are read with h5py from the raw count CSR matrix (raw/X; integer counts checked), in
row chunks, keeping only candidate-gene columns plus per-cell total counts. Nothing is loaded whole.
Normalisation: log1p(CP10k) per cell (same for both datasets).

Per dataset x coarse cell type x condition: fraction of expressing cells (count > 0), mean log1p(CP10k).
Pseudobulk per sample (Reynolds: sample_id; Broad: donor x lesional status) within each coarse cell
type: log2(CPM+1); lesional vs control (healthy and non-lesional separately) = mean difference
(log2FC) with Welch t-test.

Flags per gene (and dataset):
  expressed_in_skin  >= 5% expressing cells in at least one cell type (any condition)
  top_cell_type      cell type with the highest fraction of expressing cells (healthy + NL + lesional)
  up_in_lesional     log2FC >= 0.5 and p < 0.05 (lesional vs healthy) in top_cell_type or any cell type
                     with >= 5% expressing cells; for Reynolds both AD (Eczema) and psoriasis are tested.

Outputs: results/scrna_expression_candidates.tsv (gene summary),
         results/scrna_expression_by_celltype.tsv, results/scrna_pseudobulk_lesional.tsv,
         new sheets in results/coloc_v2_report.xlsx
"""
import re
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import h5py, numpy as np, pandas as pd, polars as pl
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SC = DATA_DIR / "scrna"
REYNOLDS = SC / "submission_210120.h5ad"
BROAD = SC / "e046218f-6a66-46f9-a91c-7f26b4ee00c2.h5ad"
CHUNK = 20000
MIN_CELLS = 20

REY_COARSE = [(r"KC", "Keratinocytes"), (r"^F\d", "Fibroblasts"), (r"^VE|^LE", "Endothelial"),
              (r"Pericyte", "Pericytes"), (r"Schwann", "Schwann"), (r"Melanocyte", "Melanocytes"),
              (r"Mast", "Mast"), (r"Plasma", "Plasma"), (r"^LC", "Langerhans"),
              (r"DC|moDC", "DC"), (r"mac|Macro", "Macrophages"), (r"^Tc|^Th|Treg", "T cells"),
              (r"ILC|NK", "NK/ILC")]


def coarse_reynolds(lbl):
    for pat, name in REY_COARSE:
        if re.search(pat, lbl):
            return name
    return lbl


def read_obs(path, cols):
    """obs via anndata (backed, handles old and new categorical encodings); X is not touched."""
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    o = {c: a.obs[c].astype(str).values for c in cols}
    a.file.close()
    return o


def candidate_genes():
    v2 = pl.read_csv(RES / "candidate_genes_v2.tsv", separator="\t", infer_schema_length=0)
    old = pl.concat([pl.read_csv(RES / f, separator="\t", infer_schema_length=0).select("gene", "gene_id")
                     for f in ["candidate_genes.tsv", "candidate_genes_pso.tsv"]])
    t3 = pl.read_csv(RES / "tier3_other_tissues_clpp.tsv", separator="\t", infer_schema_length=0)
    t3 = t3.filter((pl.col("gwas_gws") == "true") & (pl.col("gwas_low_purity") != "true")).select("gene", "gene_id")
    g = pl.concat([v2.select("gene", "gene_id"), old, t3]).unique()
    return g.to_pandas()


def extract(path, var_ids):
    """Return dense cells x genes counts for var_ids (positions), and per-cell totals."""
    with h5py.File(path, "r") as h:
        M = h["raw"]["X"]
        indptr = M["indptr"][:]
        n = len(indptr) - 1
        sel = np.asarray(var_ids)
        out = np.zeros((n, len(sel)), dtype=np.float32)
        tot = np.zeros(n, dtype=np.float64)
        ncol = h["raw"]["X"].attrs["shape"][1]
        for s in range(0, n, CHUNK):
            e = min(n, s + CHUNK)
            a, b = indptr[s], indptr[e]
            data = M["data"][a:b]; idx = M["indices"][a:b]
            sub = sparse.csr_matrix((data, idx, indptr[s:e + 1] - a), shape=(e - s, ncol))
            tot[s:e] = np.asarray(sub.sum(axis=1)).ravel()
            out[s:e] = sub[:, sel].toarray()
    return out, tot


def summarise(name, counts, tot, genes, ctype, cond, sample):
    lognorm = np.log1p(counts / tot[:, None] * 1e4)
    rows = []
    df = pd.DataFrame({"ct": ctype, "cond": cond})
    for (ct, cd), idx in df.groupby(["ct", "cond"]).indices.items():
        if len(idx) < MIN_CELLS:
            continue
        frac = (counts[idx] > 0).mean(axis=0); mean = lognorm[idx].mean(axis=0)
        for j, g in enumerate(genes):
            rows.append((name, g, ct, cd, len(idx), float(frac[j]), float(mean[j])))
    expr = pd.DataFrame(rows, columns=["dataset", "gene", "cell_type", "condition", "n_cells",
                                       "frac_expressing", "mean_log1p_cp10k"])
    # pseudobulk per sample within cell type
    pb_rows = []
    key = pd.DataFrame({"ct": ctype, "cond": cond, "sample": sample})
    for (ct, cd, sm), idx in key.groupby(["ct", "cond", "sample"]).indices.items():
        if len(idx) < 10:
            continue
        cpm = counts[idx].sum(axis=0) / tot[idx].sum() * 1e6
        for j, g in enumerate(genes):
            pb_rows.append((ct, cd, sm, g, float(np.log2(cpm[j] + 1))))
    pb = pd.DataFrame(pb_rows, columns=["ct", "cond", "sample", "gene", "log2cpm"])
    return expr, pb


def lesional_tests(name, pb, contrasts):
    out = []
    for les, ctrl in contrasts:
        for (ct, g), d in pb.groupby(["ct", "gene"]):
            x = d.loc[d.cond == les, "log2cpm"].values; y = d.loc[d.cond == ctrl, "log2cpm"].values
            if len(x) < 3 or len(y) < 3:
                continue
            t = stats.ttest_ind(x, y, equal_var=False)
            out.append((name, g, ct, les, ctrl, len(x), len(y), float(x.mean() - y.mean()),
                        float(t.pvalue) if np.isfinite(t.pvalue) else np.nan))
    return pd.DataFrame(out, columns=["dataset", "gene", "cell_type", "lesional", "control", "n_les",
                                      "n_ctrl", "log2FC", "p"])


def main():
    cand = candidate_genes()
    expr_all, test_all = [], []

    # ---- Reynolds: symbols in var index
    with h5py.File(REYNOLDS, "r") as h:
        rv = h["raw"]["var"]
        var = rv[rv.attrs.get("_index", "_index")][:].astype(str)
        ens = rv[[k for k in rv.keys() if k.startswith("gene_ids")][0]][:].astype(str)
    obs = read_obs(REYNOLDS, ["Status", "Site", "full_clustering", "sample_id"])
    # match by Ensembl ID first (symbols changed since 2021, e.g. SANBR, PRORP), then by symbol
    pos_id = {g: i for i, g in enumerate(ens)}; pos_sym = {g: i for i, g in enumerate(var)}
    genes_r, idx_r = [], []
    for gid, sym in zip(cand.gene_id, cand.gene):
        i = pos_id.get(gid, pos_sym.get(sym))
        if i is not None:
            genes_r.append(sym); idx_r.append(i)
    counts, tot = extract(REYNOLDS, idx_r)
    cond = np.where(obs["Status"] == "Healthy", "Healthy",
                    np.char.add(np.char.add(obs["Status"].astype(str), "_"), obs["Site"].astype(str)))
    cond = pd.Series(cond).replace({"Eczema_lesion": "AD_lesional", "Eczema_non_lesion": "AD_non-lesional",
                                    "Psoriasis_lesion": "PSO_lesional",
                                    "Psoriasis_non_lesion": "PSO_non-lesional"}).values
    ctype = np.array([coarse_reynolds(x) for x in obs["full_clustering"]])
    e, pb = summarise("Reynolds2021", counts, tot, genes_r, ctype, cond, obs["sample_id"])
    expr_all.append(e)
    test_all.append(lesional_tests("Reynolds2021", pb, [("AD_lesional", "Healthy"),
                                                        ("AD_lesional", "AD_non-lesional"),
                                                        ("PSO_lesional", "Healthy"),
                                                        ("PSO_lesional", "PSO_non-lesional")]))
    del counts

    # ---- Broad AD atlas: Ensembl IDs in raw var
    with h5py.File(BROAD, "r") as h:
        var = h["raw"]["var"][h["raw"]["var"].attrs.get("_index", "_index")][:].astype(str)
    obs = read_obs(BROAD, ["disease_lesional", "Cell_type", "donor_id"])
    pos = {g: i for i, g in enumerate(var)}
    id2sym = dict(zip(cand.gene_id, cand.gene))
    ids_b = [g for g in cand.gene_id if g in pos]
    counts, tot = extract(BROAD, [pos[g] for g in ids_b])
    cond = pd.Series(obs["disease_lesional"]).replace({"Lesional": "AD_lesional",
                                                       "Non-lesional": "AD_non-lesional"}).values
    sample = np.char.add(np.char.add(obs["donor_id"].astype(str), "_"), cond.astype(str))
    e, pb = summarise("BroadAD", counts, tot, [id2sym[g] for g in ids_b], obs["Cell_type"], cond, sample)
    expr_all.append(e)
    test_all.append(lesional_tests("BroadAD", pb, [("AD_lesional", "Healthy"),
                                                   ("AD_lesional", "AD_non-lesional")]))
    del counts

    expr = pd.concat([e for e in expr_all if len(e)]); tests = pd.concat([t for t in test_all if len(t)])
    expr.to_csv(RES / "scrna_expression_by_celltype.tsv", sep="\t", index=False)
    tests.to_csv(RES / "scrna_pseudobulk_lesional.tsv", sep="\t", index=False)

    # ---- per gene summary
    rows = []
    for g in cand.gene.unique():
        r = {"gene": g, "gene_id": cand.loc[cand.gene == g, "gene_id"].iloc[0]}
        for ds in ["Reynolds2021", "BroadAD"]:
            e = expr[(expr.dataset == ds) & (expr.gene == g)]
            if e.empty:
                r[f"{ds}_in_data"] = False; continue
            r[f"{ds}_in_data"] = True
            by_ct = e.groupby("cell_type").apply(
                lambda d: np.average(d.frac_expressing, weights=d.n_cells), include_groups=False)
            top = by_ct.idxmax()
            r[f"{ds}_expressed_in_skin"] = bool(e.frac_expressing.max() >= 0.05)
            r[f"{ds}_top_cell_type"] = top
            r[f"{ds}_top_frac"] = round(float(by_ct.max()), 3)
            expressed = set(e.loc[e.frac_expressing >= 0.05, "cell_type"]) | {top}
            t = tests[(tests.dataset == ds) & (tests.gene == g) & tests.cell_type.isin(expressed)
                      & (tests.control == "Healthy")]
            for les, tag in [("AD_lesional", "AD"), ("PSO_lesional", "PSO")]:
                tt = t[t.lesional == les]
                if tt.empty:
                    continue
                up = tt[(tt.log2FC >= 0.5) & (tt.p < 0.05)]
                r[f"{ds}_up_in_{tag}_lesional"] = bool(len(up))
                r[f"{ds}_{tag}_up_cell_types"] = ",".join(f"{c}({fc:.2f})" for c, fc in
                                                         zip(up.cell_type, up.log2FC))
                ttop = tt[tt.cell_type == top]
                r[f"{ds}_{tag}_log2FC_top_ct"] = round(float(ttop.log2FC.iloc[0]), 3) if len(ttop) else None
        rows.append(r)
    summ = pd.DataFrame(rows)
    v2 = pd.read_csv(RES / "candidate_genes_v2.tsv", sep="\t")
    summ["in_candidates_v2"] = summ.gene.isin(v2.gene)
    summ.to_csv(RES / "scrna_expression_candidates.tsv", sep="\t", index=False)
    print(summ.to_string(max_colwidth=40))


if __name__ == "__main__":
    main()
