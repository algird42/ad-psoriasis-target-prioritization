"""Step 9d: replication Visium sets, pseudobulk lesional vs non-lesional / healthy.

GSE197023 (Mitamura 2023, AD; 7 LS, 6 NL paired by donor, 6 healthy), GSE202011 (Castillo 2023, psoriasis;
paired L / NL per patient, some L replicates), GSE225475 (Ma 2023, psoriasis; 4 lesional PP vs 2 normal NS, unpaired).
Only each sample's filtered_feature_bc_matrix.h5 is read, straight out of the RAW tar (nested tar.gz in memory);
nothing else is extracted. Pseudobulk = sum of counts over in-tissue spots -> log2 CPM.
Paired t-test over donors with both L and NL (replicate L sections averaged); Welch t-test when unpaired.
Output: results/spatial_visium_replication.tsv
"""
import importlib.util, io, re, tarfile
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

spec = importlib.util.spec_from_file_location("c", __file__.replace("09_spatial_visium_repl.py", "09_spatial_common.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)


def pb_from_h5(buf, genes):
    with h5py.File(io.BytesIO(buf), "r") as f:
        m = f["matrix"]; shape = m["shape"][:]
        M = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)
        names = np.array([x.decode() for x in m["features/name"][:]])
    tot = M.sum(); s = np.asarray(M.sum(1)).ravel()
    out = {g: s[np.where(names == g)[0]].sum() if (names == g).any() else np.nan for g in genes}
    return pd.Series(out), tot, M.shape[1]


def samples(gse):
    raw = c.SP / gse / f"{gse}_RAW.tar"
    with tarfile.open(raw) as t:
        for mem in t.getmembers():
            fo = t.extractfile(mem)
            if mem.name.endswith("filtered_feature_bc_matrix.h5"):
                yield mem.name, fo.read()
            elif mem.name.endswith(".tar.gz"):
                with tarfile.open(fileobj=io.BytesIO(fo.read()), mode="r:gz") as inner:
                    for im in inner.getmembers():
                        if im.name.endswith("filtered_feature_bc_matrix.h5"):
                            yield mem.name, inner.extractfile(im).read()


def parse(gse, name):
    n = re.sub(r"^GSM\d+_", "", name.split("/")[-1])
    if gse == "GSE197023":
        m = re.match(r"(AD|HE)_(\d+)_?(LS|NL)?", n); return ("healthy" if m.group(1) == "HE" else m.group(3)), f"{m.group(1)}{m.group(2)}"
    if gse == "GSE202011":
        m = re.match(r"ST_(\d+)_(L|NL)_", n)
        if m: return ("LS" if m.group(2) == "L" else "NL"), m.group(1)
        return ("other" if "_L_RP" in n else "healthy"), n[:12]   # L_RP = other lesion type; HM / HF = healthy
    m = re.match(r"(NS|PP)(\d+)", n); return ("LS" if m.group(1) == "PP" else "healthy"), n[:3]


def main():
    genes, _ = c.candidates()
    rows, meta = {}, []
    for gse in ["GSE197023", "GSE202011", "GSE225475"]:
        for name, buf in samples(gse):
            s, tot, nspots = pb_from_h5(buf, genes)
            st, donor = parse(gse, name)
            key = f"{gse}|{name.split('/')[-1]}"
            rows[key] = np.log2(s / tot * 1e6 + 1); meta.append((key, gse, st, donor, nspots))
            print(key, st, donor, nspots, flush=True)
    lc = pd.DataFrame(rows).T
    md = pd.DataFrame(meta, columns=["key", "gse", "status", "donor", "n_spots"]).set_index("key")
    out = pd.DataFrame(index=genes)
    for gse, dis in [("GSE197023", "AD"), ("GSE202011", "PSO")]:
        d = lc.join(md)[lambda x: x.gse == gse]
        p = d.groupby(["donor", "status"])[genes].mean()
        L = p.xs("LS", level="status"); N = p.xs("NL", level="status"); both = L.index.intersection(N.index)
        out[f"{gse}_{dis}_log2FC_L_vs_NL"] = (L.loc[both] - N.loc[both]).mean()
        out[f"{gse}_{dis}_p_paired"] = [stats.ttest_rel(L.loc[both, g], N.loc[both, g]).pvalue
                                        if L.loc[both, g].notna().all() else np.nan for g in genes]
        out[f"{gse}_n_pairs"] = len(both)
    d = lc.join(md)[lambda x: x.gse == "GSE225475"]
    a, b = d[d.status == "LS"][genes], d[d.status == "healthy"][genes]
    out["GSE225475_PSO_log2FC_L_vs_healthy"] = a.mean() - b.mean()
    out["GSE225475_PSO_p_welch"] = [stats.ttest_ind(a[g], b[g], equal_var=False).pvalue for g in genes]
    out.index.name = "gene"; out.reset_index().to_csv(c.RES / "spatial_visium_replication.tsv", sep="\t", index=False)
    md.to_csv(c.ROOT / "work" / "spatial" / "visium_replication_samples.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print(out.round(3).dropna(how="all").to_string())


if __name__ == "__main__":
    main()
