"""Shared definitions for the spatial step (09_spatial_*.py): candidate genes and marker signatures."""
from pathlib import Path
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SP = DATA_DIR / "spatial"
EXTRA = ["IL13", "OVOL1", "PPP6R1"]

# Curated skin marker signatures (canonical markers, consistent with Reynolds 2021 cluster markers).
SIGNATURES = {
    "epidermis_basal": ["KRT14", "KRT5", "KRT15", "COL17A1", "DST"],
    "epidermis_suprabasal": ["KRT10", "KRT1", "DSG1", "KRTDAP", "SBSN"],
    "epidermis_cornified": ["LOR", "FLG", "FLG2", "LCE1A", "CDSN"],
    "dermis_fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "vascular_endothelium": ["PECAM1", "VWF", "CDH5", "ACKR1", "SELE"],
    "immune_infiltrate": ["PTPRC", "CD3D", "CD3E", "CD2", "LCP2"],
    "T_cells": ["CD3D", "CD3E", "CD2", "TRAC", "CD247"],
    "myeloid_DC": ["CD14", "LYZ", "AIF1", "CD1C", "LAMP3"],
    "mast_cells": ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2"],
    "melanocytes": ["PMEL", "MLANA", "TYRP1", "DCT"],
    "sweat_gland": ["DCD", "SCGB2A2", "MUCL1", "PIP"],
    "Th2_signature": ["IL13", "IL4", "CCL17", "CCL18", "IL5"],
    "Th17_signature": ["IL17A", "IL17F", "IL36G", "DEFB4A", "S100A7A"],
}
ZONES = ["epidermis_basal", "epidermis_suprabasal", "epidermis_cornified", "dermis_fibroblast",
         "vascular_endothelium", "immune_infiltrate"]


def candidates():
    v2 = pd.read_csv(RES / "candidate_genes_v2.tsv", sep="\t")
    lbf = pd.read_csv(RES / "coloc_lbf.tsv", sep="\t")
    t3 = lbf[(lbf["coloc_0.8"]) & (lbf.gwas_robust) & (lbf.tier == "tier3")]
    g = pd.concat([v2[["gene", "gene_id"]], t3[["gene", "gene_id"]]]).drop_duplicates("gene")
    return sorted(set(g.gene) | set(EXTRA)), dict(zip(g.gene, g.gene_id))
