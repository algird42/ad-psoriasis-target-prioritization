"""Step 7: druggability / target knowledge for all candidate genes (APIs only, cached).

Open Targets Platform GraphQL: tractability (SM / AB / PR=PROTAC / OC=other modalities),
drugAndClinicalCandidates (drug, max clinical stage, indications, mechanism), safetyLiabilities,
target-disease association with AD (MONDO_0004980, was EFO_0000274) and psoriasis (MONDO_0005083, was EFO_0000676): overall and
genetic_association datatype scores.
gnomAD v4 GraphQL: LOEUF (oe_lof_upper) and pLI.
Responses cached in results/api_cache/ (one JSON per gene and source); pause between requests.
Clinical drugs count for a target only if the target is a direct, specific target of the drug's mechanism
(<= 5 genes in that mechanism; e.g. metformin's complex-I mechanism does not count for NDUFAF1) and the drug
is not withdrawn. Action types are kept so the scoring step can check direction against MR.
Output: results/druggability.tsv, results/druggability_drugs.tsv (drug-level)
"""
import json, time, importlib.util
from pathlib import Path
import requests, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"; CACHE = RES / "api_cache"; CACHE.mkdir(exist_ok=True)
OT = "https://api.platform.opentargets.org/api/v4/graphql"
GN = "https://gnomad.broadinstitute.org/api"
DIS = {"AD": "MONDO_0004980", "PSO": "MONDO_0005083"}  # OT moved EFO_0000274/EFO_0000676 to MONDO
UA = {"User-Agent": "target-prioritization-script/0.1", "Content-Type": "application/json"}

spec = importlib.util.spec_from_file_location("mr", ROOT / "scripts" / "06_cis_mr.py")
mr = importlib.util.module_from_spec(spec); spec.loader.exec_module(mr)

Q_TARGET = """query($id:String!){ target(ensemblId:$id){ id approvedSymbol biotype
  tractability{ label modality value }
  safetyLiabilities{ event effects{ direction } }
  drugAndClinicalCandidates{ count rows{ maxClinicalStage
     drug{ id name drugType mechanismsOfAction{ rows{ mechanismOfAction actionType } } }
     diseases{ disease{ id name } } } } } }"""
Q_ASSOC = """query($efo:String!,$ids:[String!]!){ disease(efoId:$efo){ associatedTargets(Bs:$ids, page:{index:0,size:500}){
  rows{ target{ id } score datatypeScores{ id score } } } } }"""
Q_GN = """query($id:String!){ gene(gene_id:$id, reference_genome:GRCh38){ symbol
  gnomad_constraint{ oe_lof_upper pLI } } }"""
Q_DRUG = """query($id:String!){ drug(chemblId:$id){ id name mechanismsOfAction{ rows{ mechanismOfAction actionType
  targets{ id approvedSymbol } } } } }"""
MAX_TARGETS_DIRECT = 5   # a mechanism hitting > 5 genes (e.g. "complex I inhibitor") is not direct modulation of this protein
INHIB = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "INVERSE AGONIST", "DEGRADER",
         "NEGATIVE MODULATOR", "ANTISENSE INHIBITOR", "RNAI INHIBITOR", "DISRUPTING AGENT"}
ACTIV = {"AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "PARTIAL AGONIST", "STABILISER", "OPENER",
         "POSITIVE MODULATOR"}
# Known clinical outcomes in AD / psoriasis that Open Targets does not encode (literature; verify before citing)
CLINICAL_NOTES = {
    ("IL1RL1", "ASTEGOLIMAB"): "AD phase 2 (2022) did not meet its primary endpoint",
    ("IL13", "TRALOKINUMAB"): "approved for AD", ("IL13", "LEBRIKIZUMAB"): "approved for AD",
    ("PDE4A", "APREMILAST"): "approved for psoriasis (pan-PDE4)", ("PDE4A", "CRISABOROLE"): "approved topical for AD (pan-PDE4)",
}
STAGE = {"PHASE_4": 4, "APPROVAL": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2, "PHASE_1_2": 1.5,
         "PHASE_1": 1, "EARLY_PHASE_1": 0.5, "PRECLINICAL": 0}


def post(url, query, var, cache, pause):
    f = CACHE / cache
    if f.exists():
        return json.loads(f.read_text())
    for attempt in range(5):
        try:
            r = requests.post(url, json={"query": query, "variables": var}, headers=UA, timeout=60)
        except requests.exceptions.RequestException:
            time.sleep(30 * (attempt + 1)); continue
        if r.status_code in (429, 502, 503, 504):
            time.sleep(30 * (attempt + 1)); continue
        r.raise_for_status(); d = r.json(); break
    else:
        raise RuntimeError(f"rate limited: {cache}")
    f.write_text(json.dumps(d)); time.sleep(pause)
    return d


def main():
    cand = mr.candidates()
    cand = cand[cand.gene_id.str.startswith("ENSG", na=False)].drop_duplicates("gene_id")
    ids = cand.gene_id.tolist()
    assoc = {}
    for dis, efo in DIS.items():
        d = post(OT, Q_ASSOC, {"efo": efo, "ids": ids}, f"ot_assoc_{dis}.json", 1)
        for r in d["data"]["disease"]["associatedTargets"]["rows"]:
            ga = {x["id"]: x["score"] for x in r["datatypeScores"]}
            assoc[(dis, r["target"]["id"])] = (r["score"], ga.get("genetic_association"))
    rows, drug_rows = [], []
    for gid, sym in zip(cand.gene_id, cand.gene):
        t = (post(OT, Q_TARGET, {"id": gid}, f"ot_target2_{gid}.json", 0.5)["data"] or {}).get("target") or {}
        g = post(GN, Q_GN, {"id": gid}, f"gnomad_{gid}.json", 6)
        gc = ((g.get("data") or {}).get("gene") or {}).get("gnomad_constraint") or {}
        tr = {}
        for x in t.get("tractability") or []:
            if x["value"]:
                tr.setdefault(x["modality"], []).append(x["label"])
        drugs = (t.get("drugAndClinicalCandidates") or {}).get("rows") or []
        dl, ad_pso, best, best_direct, acts, notes = [], [], 0, 0, set(), []
        for x in drugs:
            st = STAGE.get(x["maxClinicalStage"], 0); best = max(best, st)
            moa = ";".join(sorted({m["actionType"] or "" for m in (x["drug"].get("mechanismsOfAction") or {}).get("rows", [])}))
            ind = [dd["disease"]["name"] for dd in x["diseases"] if dd.get("disease")]
            # mechanism-level check: is this protein a direct, specific target of the drug?
            dd_ = (post(OT, Q_DRUG, {"id": x["drug"]["id"]}, f"ot_drug_{x['drug']['id']}.json", 0.3)["data"] or {}).get("drug") or {}
            mech = [m for m in (dd_.get("mechanismsOfAction") or {}).get("rows", []) if gid in {tt["id"] for tt in m["targets"] or []}]
            ntg = min((len(m["targets"]) for m in mech), default=99)
            direct = bool(mech) and ntg <= MAX_TARGETS_DIRECT
            withdrawn = x["maxClinicalStage"] == "WITHDRAWAL"
            a = {m["actionType"] for m in mech if m["actionType"]}
            note = "; ".join(v for (gg, dn), v in CLINICAL_NOTES.items() if gg == sym and dn == x["drug"]["name"])
            hit = [i for i in ind if any(k in i.lower() for k in ["atopic", "eczema", "dermatitis", "psoria"])]
            drug_rows.append(dict(gene=sym, drug=x["drug"]["name"], chembl=x["drug"]["id"], stage=x["maxClinicalStage"], stage_num=st,
                                  action_types=";".join(sorted(a)), n_mechanism_targets=ntg, direct=direct, withdrawn=withdrawn,
                                  counted=direct and not withdrawn and st >= 1, AD_PSO_indications="; ".join(sorted(set(hit))),
                                  clinical_note=note))
            if direct and not withdrawn and st >= 1:
                best_direct = max(best_direct, st); acts |= a
            if note: notes.append(f"{x['drug']['name']}: {note}")
            dl.append(f"{x['drug']['name']} ({x['maxClinicalStage']}, {moa}{'' if direct else ', not direct/specific'})")
            if hit:
                ad_pso.append(f"{x['drug']['name']} ({x['maxClinicalStage']}): {'; '.join(sorted(set(hit)))}")
        rows.append(dict(
            gene=sym, gene_id=gid, biotype=t.get("biotype"),
            tract_SM=", ".join(tr.get("SM", [])), tract_AB=", ".join(tr.get("AB", [])),
            tract_PROTAC=", ".join(tr.get("PR", [])), tract_other=", ".join(tr.get("OC", [])),
            n_drugs=len(drugs), max_clinical_stage_any=best, max_clinical_stage=best_direct,
            direct_drug_actions=";".join(sorted(acts)), clinical_note=" | ".join(notes), drugs="; ".join(dl[:15]),
            drugs_in_AD_or_PSO=" | ".join(ad_pso),
            safety_liabilities="; ".join(sorted({s["event"] for s in t.get("safetyLiabilities") or [] if s.get("event")}))[:500],
            OT_AD_score=(assoc.get(("AD", gid)) or (None, None))[0],
            OT_AD_genetic=(assoc.get(("AD", gid)) or (None, None))[1],
            OT_PSO_score=(assoc.get(("PSO", gid)) or (None, None))[0],
            OT_PSO_genetic=(assoc.get(("PSO", gid)) or (None, None))[1],
            gnomad_LOEUF=gc.get("oe_lof_upper"), gnomad_pLI=gc.get("pLI")))
        print(sym, "drugs", len(drugs), "LOEUF", gc.get("oe_lof_upper"), flush=True)
    df = pd.DataFrame(rows)
    # structural / localisation evidence only: clinical-stage labels can come from off-target drugs
    sm_strong = {"Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket"}
    ab_strong = {"UniProt loc high conf", "GO CC high conf", "UniProt SigP or TMHMM"}
    has = lambda txt, ok: isinstance(txt, str) and any(x.strip() in ok for x in txt.split(","))
    cat, tcat = [], []
    for r in df.itertuples():
        t_ = ("SM+AB" if has(r.tract_SM, sm_strong) and has(r.tract_AB, ab_strong) else "SM" if has(r.tract_SM, sm_strong)
              else "AB" if has(r.tract_AB, ab_strong) else "weak/none")
        tcat.append(t_)
        if r.max_clinical_stage >= 1: cat.append("approved/clinical drug")
        elif r.biotype != "protein_coding": cat.append("non-coding")
        elif has(r.tract_SM, sm_strong) and has(r.tract_AB, ab_strong): cat.append("tractable SM+AB, no clinical drug")
        elif has(r.tract_SM, sm_strong): cat.append("tractable SM, no clinical drug")
        elif has(r.tract_AB, ab_strong): cat.append("tractable AB, no clinical drug")
        elif isinstance(r.tract_SM, str) or isinstance(r.tract_AB, str) or isinstance(r.tract_PROTAC, str):
            cat.append("weak tractability only (PROTAC/other evidence)")
        else: cat.append("not tractable (yet)")
    df["category"] = cat; df["tractability_structural"] = tcat
    pd.DataFrame(drug_rows).to_csv(RES / "druggability_drugs.tsv", sep="\t", index=False)
    df["LOEUF_lt_0.35"] = df.gnomad_LOEUF < 0.35
    df.sort_values(["max_clinical_stage", "gene"], ascending=[False, True]).to_csv(RES / "druggability.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
