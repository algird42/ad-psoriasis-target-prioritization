"""Extract only the files used by 09_spatial_xenium.py from the 10x Xenium outs.zip archives:
cell_feature_matrix.h5, cells.parquet, gene_panel.json and the graph-based clusters.csv
(inside analysis.tar.gz). Usage: python scripts/download/extract_xenium.py"""
import io, sys, tarfile, zipfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import DATA_DIR

X = DATA_DIR / "spatial" / "xenium_healthy_skin"
for sec in (1, 2):
    out = X / f"section_{sec}"; out.mkdir(exist_ok=True)
    with zipfile.ZipFile(X / f"Xenium_V1_hSkin_nondiseased_section_{sec}_FFPE_outs.zip") as z:
        for m in z.namelist():
            name = m.split("/")[-1]
            if name in ("cell_feature_matrix.h5", "cells.parquet", "gene_panel.json"):
                (out / name).write_bytes(z.read(m))
            elif name == "analysis.tar.gz":
                with tarfile.open(fileobj=io.BytesIO(z.read(m)), mode="r:gz") as t:
                    for tm in t.getmembers():
                        if tm.name.endswith("clustering/gene_expression_graphclust/clusters.csv"):
                            p = out / "analysis/clustering/gene_expression_graphclust"; p.mkdir(parents=True, exist_ok=True)
                            (p / "clusters.csv").write_bytes(t.extractfile(tm).read())
    print("section", sec, "done")
