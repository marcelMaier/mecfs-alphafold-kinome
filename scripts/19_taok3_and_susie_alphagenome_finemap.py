"""
Track A1 (v5.0): DecodeME SuSiE Credible-Set AlphaGenome Fine-Mapping (1000G GBR LD-Verified)
and TAOK3 Genomic/Splicing + Segregated ChEMBL/RDKit Cheminformatics Audit.

Outputs (strict license segregation):
1. CC BY-NC 4.0 + AlphaGenome Terms Addendum:
   - results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv
     (All 26 Open Targets SuSiE credible-set variants with live 1000G Phase 3 GBR r^2/D',
      exact AG1 vs AG2 separation, UCSC ENCODE cCREs, and clickable AlphaGenome Atlas &
      /atlas/track-predictions URLs)
   - results/v5/MECFS_v5_TAOK3_Genomic_Junction_Audit.csv
     (GENCODE v46 ENSG00000135090.14 exon/junction architecture around rs58282262, framing
      Canonical Intron 11 118201463:118212913 accurately as the primary flanking candidate
      junction pending base-pair predict_variant confirmation)
2. CC BY-SA 3.0 (strictly isolated, ZERO AlphaFold/AlphaGenome columns or strings):
   - results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv
     (All 40 ChEMBL TAOK3 leads + verified Ruboxistaurin Davis 2011 Kd=97.0 nM / 18.6x TAOK1 /
      40.2x TAOK2 / rank #8 of 115 exact '=' Kd hits with discordant CHEMBL3991601 >30 uM,
      free Cmax_u, and bidirectional biology caveats; exact CHEMBL5653589 MW=503.5, cLogP=5.75,
      2 Ro5 violations, TAOK1 untested)

License: MIT (script).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path
from urllib.parse import quote

REPO_ROOT = Path(__file__).resolve().parent.parent


def _default_data_dir() -> Path:
    env_dir = os.environ.get("MECFS_DATA_DIR", "").strip()
    if env_dir:
        return Path(env_dir)
    return REPO_ROOT / "data"


def _atlas_variant_url(variant_str: str) -> str:
    q = quote(variant_str, safe=":")
    return (
        "https://deepmind.google.com/science/alphagenome/atlas"
        f"?q={q}&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS"
    )


def _classify_ag_status(ag1_n: int, ag2_n: int) -> str:
    if ag1_n > 0 and ag2_n > 0:
        return "AG1_and_AG2_Active"
    if ag1_n > 0 and ag2_n == 0:
        return "AG1_Active_AG2_Null"
    if ag1_n == 0 and ag2_n > 0:
        return "AG1_Null_AG2_Active"
    return "AG1_and_AG2_Null"


def _classify_ld_tier(r2: float | None, cand_rsid: str, locus: str) -> str:
    if cand_rsid == "rs34175555":
        return "Unlinked_or_Low_LD (1000G_GBR_max_r2<=0.405; chr12_polyT_lead_gap)"
    if locus.startswith("chr12q24.23_rs58282262"):
        return "chr12_PolyT_Indel_LD_Gap (rs58282262_not_in_1000G_Phase3_pairwise_index)"
    if r2 is None:
        return "Indel_Not_In_1000G_GBR_Pairwise"
    if r2 >= 0.999:
        return "Perfect_LD (r2=1.000)"
    if r2 >= 0.80:
        return "Strong_LD (r2>=0.80)"
    if r2 >= 0.60:
        return "Moderate_High_LD (0.60<=r2<0.80)"
    return "Moderate_Low_LD (r2<0.60)"


def build_susie_finemap(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    src_csv = data_v5 / "a1_alphagenome_susie" / "MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv"
    ld_json = json.loads((data_v5 / "a1_alphagenome_susie" / "ld_gbr_verified.json").read_text(encoding="utf-8"))
    tp_json = json.loads(
        (data_v5 / "a1_alphagenome_susie" / "susie_track_prediction_urls.json").read_text(encoding="utf-8")
    )
    gnomad_json = json.loads(
        (data_v5 / "a1_alphagenome_susie" / "top_susie_gnomad_rsids.json").read_text(encoding="utf-8")
    )

    ld_vars = ld_json.get("variants", {})
    with src_csv.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.DictReader(fh))

    out_rows: list[dict[str, str]] = []
    for r in raw_rows:
        ot_id = r["ot_id"]
        ld_info = ld_vars.get(ot_id, {})
        cand_rsid = ld_info.get("cand_rsid") or ""
        if not cand_rsid and ot_id in gnomad_json:
            rs_list = gnomad_json[ot_id].get("rsids") or []
            cand_rsid = rs_list[0] if rs_list else ""

        r2_val = ld_info.get("r2_gbr")
        dp_val = ld_info.get("d_prime_gbr")
        ag1_n = int(r["ag1_n_raw_ge01"])
        ag2_n = int(r["ag2_mono_n_ge01"])
        ag_status = _classify_ag_status(ag1_n, ag2_n)
        ld_tier = _classify_ld_tier(r2_val, cand_rsid, r["locus"])

        # Normalize Atlas URL & attach verified /atlas/track-predictions URL when available
        atlas_url = (r.get("atlas_url") or "").strip()
        if not atlas_url.startswith("https://deepmind.google.com/science/alphagenome/atlas"):
            atlas_url = _atlas_variant_url(r["variant_str"])
        tp_rec = tp_json.get(ot_id, {})
        tp_url = (tp_rec.get("track_predictions_url") or "").strip()

        g_rec = gnomad_json.get(ot_id, {})
        af_all = f"{g_rec['af']:.4f}" if isinstance(g_rec.get("af"), (int, float)) else ""
        af_nfe = f"{g_rec['af_nfe']:.4f}" if isinstance(g_rec.get("af_nfe"), (int, float)) else ""

        out_rows.append(
            {
                "locus": r["locus"],
                "lead_rsid": r["locus"].split("_")[1],
                "target_gene": r["target_gene"],
                "ot_id": ot_id,
                "cand_rsid": cand_rsid,
                "variant_str": r["variant_str"],
                "variant_type": r["type"],
                "gnomad_v4_af": af_all,
                "gnomad_v4_af_nfe": af_nfe,
                "ld_1000g_gbr_r2": f"{r2_val:.4f}" if r2_val is not None else "",
                "ld_1000g_gbr_dprime": f"{dp_val:.4f}" if dp_val is not None else "",
                "ld_verification_tier": ld_tier,
                "avi_phred": r["avi_phred"],
                "avi_top_pct": r["avi_top_pct"],
                "avi_top_mod": r["avi_top_mod"],
                "ag1_n_raw_ge01": str(ag1_n),
                "ag1_max_abs_raw": r["ag1_max_abs_raw"],
                "ag1_top1_mod": r["ag1_top1_mod"],
                "ag1_top1_tf_gene": r["ag1_top1_tf_gene"],
                "ag1_top1_bio": r["ag1_top1_bio"],
                "ag1_top1_raw": r["ag1_top1_raw"],
                "ag1_top1_q": r["ag1_top1_q"],
                "ag1_top_rna": r["ag1_top_rna"],
                "ag1_top_splice": r["ag1_top_splice"],
                "ag2_mono_n_ge01": str(ag2_n),
                "ag2_mono_top1": r["ag2_mono_top1"],
                "ag1_vs_ag2_status": ag_status,
                "ucsc_ccre_direct": r["ucsc_ccre_direct"],
                "ucsc_ccre_2500bp": r["ucsc_ccre_2500bp"],
                "ucsc_ccre_closest": r["ucsc_ccre_closest"],
                "ot_qtl_note": r["ot_qtl_note"],
                "alphagenome_atlas_url": atlas_url,
                "alphagenome_track_predictions_url": tp_url,
            }
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    return out_rows


def build_taok3_junction_audit(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    gtf = json.loads((data_v5 / "a1_taok3" / "TAOK3_gtf_exons_junctions.json").read_text(encoding="utf-8"))
    variant_pos = 118202773  # rs58282262 (chr12:118202773:A>AT)
    v4_tp_url = (
        "https://deepmind.google.com/science/alphagenome/atlas/track-predictions"
        "?q=chr12:118202773:A%3EAT&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ"
        "&scores=chr12:118202773:A%3EAT:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood"
        "%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,"
        "chr12:118202773:A%3EAT:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq"
        ":Unstranded:ENSG00000135090.14:0:0&i=chr12:118149800-118372907"
    )
    rows: list[dict[str, str]] = []
    for j in gtf.get("junctions", []):
        js = int(j["junction_start"])
        je = int(j["junction_end"])
        spans = js <= variant_pos <= je
        dist_start = abs(variant_pos - js)
        dist_end = abs(variant_pos - je)
        is_primary = j["junction_str"] == "118201463:118212913"
        if is_primary:
            role = (
                "PRIMARY_FLANKING_CANDIDATE_JUNCTION: Canonical Intron 11 (Exon 11-12, minus strand); "
                "rs58282262 sits 1,310 bp upstream of Exon 12 acceptor 118201463; candidate target for "
                "gene-level AlphaGenome SpliceJunctionScorer +0.2030 (q=+0.9969) pending base-pair "
                "predict_variant confirmation"
            )
        elif spans:
            role = "Alternative_Spanning_Skipping_Junction (overlaps rs58282262 coordinate)"
        else:
            role = "Background_TAOK3_GENCODE_v46_Junction"
        rows.append(
            {
                "gene_name": gtf["gene_name"],
                "gene_id": gtf["gene_id"],
                "transcript_id": gtf["transcript_id"],
                "chromosome": gtf["chromosome"],
                "strand": gtf["strand"],
                "junction_type": j["type"],
                "upstream_exon": str(j["upstream_exon"]),
                "downstream_exon": str(j["downstream_exon"]),
                "junction_start": str(js),
                "junction_end": str(je),
                "junction_str": j["junction_str"],
                "intron_length_bp": str(j["intron_length"]),
                "spans_rs58282262": str(spans),
                "dist_to_rs58282262_min_bp": str(min(dist_start, dist_end)),
                "candidate_role": role,
                "alphagenome_atlas_url": _atlas_variant_url("chr12:118202773:A>AT"),
                "alphagenome_track_predictions_url": v4_tp_url if is_primary else "",
            }
        )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def build_taok3_chembl_segregated(data_v5: Path, out_csv: Path) -> list[dict[str, str]]:
    """Build strictly segregated CC BY-SA 3.0 TAOK3 ChEMBL/RDKit table (zero AF/AG leakage)."""
    src_csv = data_v5 / "a1_taok3" / "TAOK3_ChEMBL_RDKit_Leads.csv"
    rub_davis = json.loads(
        (data_v5 / "a1_taok3" / "ruboxistaurin_davis_kinome.json").read_text(encoding="utf-8")
    )
    acts = rub_davis.get("activities", [])
    exact_kd = [
        a
        for a in acts
        if a.get("standard_type") == "Kd"
        and a.get("standard_relation") == "="
        and a.get("standard_value") is not None
    ]
    exact_kd.sort(key=lambda x: float(x["standard_value"]))
    rub_rank = next(
        (idx for idx, a in enumerate(exact_kd, 1) if a.get("target_chembl_id") == "CHEMBL5701"),
        0,
    )

    with src_csv.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.DictReader(fh))

    out_rows: list[dict[str, str]] = []
    seen_cids: set[str] = set()
    for r in raw_rows:
        cid = r["cid"]
        seen_cids.add(cid)
        mw = float(r["MW"])
        clogp = float(r["cLogP"])
        t3 = float(r["taok3_nM"])
        t1 = float(r["taok1_nM"]) if r["taok1_nM"] else None
        t2 = float(r["taok2_nM"]) if r["taok2_nM"] else None
        sel_t1 = f"{t1 / t3:.1f}" if t1 is not None and t3 > 0 else "Untested"
        sel_t2 = f"{t2 / t3:.1f}" if t2 is not None and t3 > 0 else "Untested"
        ro5_viol = int(mw > 500.0) + int(clogp > 5.0)
        note = ""
        if cid == "CHEMBL5653589":
            note = (
                "50.7x TAOK3/TAOK2 (CHEMBL5649169); TAOK1 UNTESTED; 2 Lipinski Ro5 violations "
                "(MW=503.5 > 500, cLogP=5.75 > 5.0); preclinical chemical probe only"
            )
        elif cid == "CHEMBL477772":
            note = "Approved oncology multi-TKI (Pazopanib; FDA hepatotoxicity boxed warning; unsuitable for ME/CFS)"
        elif cid == "CHEMBL388978":
            note = "Pan-kinome tool compound (Staurosporine); non-selective control"
        else:
            note = "ChEMBL biochemical TAOK3 hit; verify pan-kinome selectivity and TAOK3 directionality"

        out_rows.append(
            {
                "chembl_id": cid,
                "pref_name": r["pref"],
                "assay_type": r["st"],
                "taok3_nM": r["taok3_nM"],
                "taok1_nM": r["taok1_nM"] or "Untested",
                "taok2_nM": r["taok2_nM"] or "Untested",
                "fold_sel_vs_taok1": sel_t1,
                "fold_sel_vs_taok2": sel_t2,
                "document_chembl_id": r["doc"],
                "MW": f"{mw:.1f}",
                "cLogP": f"{clogp:.2f}",
                "TPSA": r["TPSA"],
                "Ro5_MW_cLogP_violations": str(ro5_viol),
                "QED": r["QED"],
                "SA_Score": r["SA"],
                "CNS_MPO": r["CNS_MPO"],
                "PAINS_pass": r["PAINS_pass"],
                "Brenk_pass": r["Brenk_pass"],
                "NIH_pass": r["NIH_pass"],
                "alerts": r["alerts"],
                "canonical_smiles": r["smi"],
                "audit_notes": note,
            }
        )

    # Append verified Ruboxistaurin (CHEMBL91829) Davis 2011 entry (Kd=97.0 nM, 18.6x TAOK1, 40.2x TAOK2)
    if "CHEMBL91829" not in seen_cids:
        out_rows.append(
            {
                "chembl_id": "CHEMBL91829",
                "pref_name": "RUBOXISTAURIN",
                "assay_type": "Kd",
                "taok3_nM": "97.0",
                "taok1_nM": "1800.0",
                "taok2_nM": "3900.0",
                "fold_sel_vs_taok1": "18.6",
                "fold_sel_vs_taok2": "40.2",
                "document_chembl_id": "CHEMBL1908390",
                "MW": "468.6",
                "cLogP": "3.51",
                "TPSA": "68.5",
                "Ro5_MW_cLogP_violations": "0",
                "QED": "0.457",
                "SA_Score": "3.42",
                "CNS_MPO": "3.61",
                "PAINS_pass": "True",
                "Brenk_pass": "True",
                "NIH_pass": "True",
                "alerts": "Clean",
                "canonical_smiles": "CN(C)C[C@@H]1CCn2cc(c3ccccc32)C2=C(C(=O)NC2=O)c2cn(c3ccccc23)CCO1",
                "audit_notes": (
                    f"Davis 2011 (PMID:22037378) rank #{rub_rank}/{len(exact_kd)} exact '=' Kd hits "
                    "(PKC-beta/theta/delta primary; TAOK3 97 nM, 18.6x vs TAOK1, 40.2x vs TAOK2); "
                    "CAVEATS: discordant CHEMBL3991601 Kd >30,000 nM; human free Cmax_u (~1-5 nM at 32 mg) "
                    "falls below 97 nM; bidirectional TAOK3 biology unresolved (unapproved Ph3 compound)"
                ),
            }
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    return out_rows


def main() -> int:
    parser = argparse.ArgumentParser(description="v5.0 Track A1: SuSiE LD-Verified FineMap & TAOK3 Audit")
    parser.add_argument("--data-dir", type=Path, default=_default_data_dir(), help="Root data directory containing v5/")
    args = parser.parse_args()
    data_v5 = args.data_dir / "v5" if (args.data_dir / "v5").exists() else args.data_dir

    fm_rows = build_susie_finemap(data_v5, REPO_ROOT / "results/v5/MECFS_v5_DecodeME_SuSiE_AlphaGenome_FineMap.csv")
    j_rows = build_taok3_junction_audit(data_v5, REPO_ROOT / "results/v5/MECFS_v5_TAOK3_Genomic_Junction_Audit.csv")
    ch_rows = build_taok3_chembl_segregated(
        data_v5, REPO_ROOT / "results/v5_cc_by_sa_chembl/MECFS_v5_TAOK3_ChEMBL_RDKit_Leads.csv"
    )
    print(f"Track A1 complete: {len(fm_rows)} SuSiE variants, {len(j_rows)} TAOK3 junctions, {len(ch_rows)} ChEMBL TAOK3 leads")
    return 0


if __name__ == "__main__":
    sys.exit(main())
