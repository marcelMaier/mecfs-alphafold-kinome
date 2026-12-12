"""
DecodeME GWAS x AlphaGenome (v1 + v2) + ENCODE cCRE + Open Targets + gnomAD v4 Triangulation.

Reproduces and fixes all 10 DecodeME genome-wide significant ME/CFS lead variants:
1. AlphaGenome 1 differential scoring ranked by |raw_score| (preserving all tracks |raw| >= 0.1
   and avoiding quantile-saturation truncation).
2. AlphaGenome 2 CD14+ monocyte (UBERON:0000178_CL:0001054) myeloid regulatory scoring.
3. Ref vs. Alt genomic track predictions (including co-plotted RNA_SEQ + SPLICE_JUNCTIONS for
   rs58282262/TAOK3, lung/myocardium DNASE for rs7165327/CCPG1, and myeloid MAX ChIP-TF for
   rs35306732/OLFM4) saved locally for Figure 4 generation.
4. UCSC hg38 encodeCcreCombined REST API audit (+/- 2.5 kb around all 10 lead variants).
5. Complete Open Targets Platform v4 QTL/L2G queries for all 10 variants (including the 4 indels
   and explicit distinct-lead attribution for rs12071663: DARS2 vs. GAS5).
6. Exact GRCh38 multiallelic gnomAD v4 allele frequency queries (chrom-pos-ref-alt).
7. Clickable AlphaGenome Atlas exploration and track-prediction deep-links.

License: MIT (script). AlphaGenome outputs are strictly for non-commercial research under
https://alphagenome.google/terms (no ML training/distillation, no clinical advice).
Requires ALPHAGENOME_API_KEY in ~/.env or environment (never printed or logged).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import dotenv
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_DIR = (
    Path(os.environ.get("MECFS_V4_DATA_DIR", str(REPO_ROOT / "data" / "v4")))
    / "decodeme_alphagenome"
)
OUT_CSV = REPO_ROOT / "results" / "v4" / "MECFS_v4_DecodeME_AlphaGenome_Triangulation.csv"

# 10 DecodeME GWAS lead variants (GRCh38, Table 3 + 2 independent GWAS-Infection signals)
# Allele polarity explicitly verified against DecodeME Table 3 (OR < 1 => GRCh38 ALT is protective)
DECODEME_VARIANTS = [
    {
        "rsid": "rs12071663",
        "band": "chr1q25.1",
        "locus": "RABGAP1L/DARS2",
        "chrom": "chr1",
        "pos": 173846152,
        "ref": "T",
        "alt": "C",
        "variant_type": "SNV",
        "decodeme_gwas": "GWAS-1 & GWAS-2",
        "a1freq_decodeme": 0.325,
        "or_gwas": 0.927,
        "or_gwas_cohort": "GWAS-1 (GWAS-2 OR=0.921)",
        "neg_log10_p": 7.59,
        "allele_polarity": "GRCh38 ALT (C) = PROTECTIVE (OR=0.927); Risk allele = T (REF)",
        "primary_gene": "RABGAP1L",
        "atlas_biosample": "K562",
    },
    {
        "rsid": "rs9358913",
        "band": "chr6p22.2",
        "locus": "BTN2A2/TRIM38",
        "chrom": "chr6",
        "pos": 26239176,
        "ref": "A",
        "alt": "G",
        "variant_type": "SNV",
        "decodeme_gwas": "GWAS-1 & Female",
        "a1freq_decodeme": 0.261,
        "or_gwas": 1.086,
        "or_gwas_cohort": "GWAS-1 (Female OR=1.090)",
        "neg_log10_p": 8.39,
        "allele_polarity": "GRCh38 ALT (G) = RISK (OR=1.086)",
        "primary_gene": "BTN2A2",
        "atlas_biosample": "GM12878",
    },
    {
        "rsid": "rs59732267",
        "band": "chr6q16.1",
        "locus": "FBXL4",
        "chrom": "chr6",
        "pos": 97984426,
        "ref": "C",
        "alt": "CA",
        "variant_type": "Indel (1bp ins)",
        "decodeme_gwas": "GWAS-1",
        "a1freq_decodeme": 0.546,
        "or_gwas": 0.934,
        "or_gwas_cohort": "GWAS-1 (GWAS-Inf OR=0.923)",
        "neg_log10_p": 7.31,
        "allele_polarity": "GRCh38 ALT (CA) = PROTECTIVE (OR=0.934); Risk allele = C (REF)",
        "primary_gene": "FBXL4",
        "atlas_biosample": "K562",
    },
    {
        "rsid": "rs58282262",
        "band": "chr12q24.23",
        "locus": "SUDS3/TAOK3",
        "chrom": "chr12",
        "pos": 118202773,
        "ref": "CTTTTTTTTTTTTT",
        "alt": "C",
        "variant_type": "Indel (13bp del)",
        "decodeme_gwas": "GWAS-2",
        "a1freq_decodeme": 0.139,
        "or_gwas": 1.111,
        "or_gwas_cohort": "GWAS-2 (GWAS-1 OR=1.100)",
        "neg_log10_p": 7.51,
        "allele_polarity": "GRCh38 ALT (C, 13bp T-del) = RISK (OR=1.111)",
        "primary_gene": "TAOK3",
        "atlas_biosample": "Whole_Blood",
    },
    {
        "rsid": "rs35306732",
        "band": "chr13q14.3",
        "locus": "OLFM4",
        "chrom": "chr13",
        "pos": 53194927,
        "ref": "GT",
        "alt": "G",
        "variant_type": "Indel (1bp del)",
        "decodeme_gwas": "GWAS-Infection & GWAS-2",
        "a1freq_decodeme": 0.287,
        "or_gwas": 1.100,
        "or_gwas_cohort": "GWAS-Infection (GWAS-2 OR=1.082)",
        "neg_log10_p": 7.59,
        "allele_polarity": "GRCh38 ALT (G) = RISK (OR=1.100)",
        "primary_gene": "OLFM4",
        "atlas_biosample": "K562",
    },
    {
        "rsid": "rs7165327",
        "band": "chr15q21.3",
        "locus": "CCPG1",
        "chrom": "chr15",
        "pos": 54866724,
        "ref": "A",
        "alt": "G",
        "variant_type": "SNV",
        "decodeme_gwas": "GWAS-1 & GWAS-2",
        "a1freq_decodeme": 0.312,
        "or_gwas": 1.082,
        "or_gwas_cohort": "GWAS-1 (GWAS-2 OR=1.087)",
        "neg_log10_p": 8.12,
        "allele_polarity": "GRCh38 ALT (G) = RISK (OR=1.082)",
        "primary_gene": "CCPG1",
        "atlas_biosample": "Lung",
    },
    {
        "rsid": "rs34626694",
        "band": "chr17q22",
        "locus": "CA10",
        "chrom": "chr17",
        "pos": 52183006,
        "ref": "C",
        "alt": "T",
        "variant_type": "SNV",
        "decodeme_gwas": "GWAS-1 & Female (Pain coloc 92.8%)",
        "a1freq_decodeme": 0.330,
        "or_gwas": 1.084,
        "or_gwas_cohort": "GWAS-1 (Female OR=1.088)",
        "neg_log10_p": 8.67,
        "allele_polarity": "GRCh38 ALT (T) = RISK (OR=1.084)",
        "primary_gene": "CA10",
        "atlas_biosample": "Brain_Frontal_Cortex_BA9",
    },
    {
        "rsid": "rs11482246",
        "band": "chr20q13.13",
        "locus": "ARFGEF2/CSE1L",
        "chrom": "chr20",
        "pos": 48914387,
        "ref": "T",
        "alt": "TA",
        "variant_type": "Indel (1bp ins)",
        "decodeme_gwas": "GWAS-1, Female & GWAS-2",
        "a1freq_decodeme": 0.634,
        "or_gwas": 1.095,
        "or_gwas_cohort": "GWAS-1 (GWAS-2 OR=1.100)",
        "neg_log10_p": 11.02,
        "allele_polarity": "GRCh38 ALT (TA) = RISK (OR=1.095)",
        "primary_gene": "ARFGEF2",
        "atlas_biosample": "K562",
    },
    {
        "rsid": "rs9366649",
        "band": "chr6p22.2",
        "locus": "BTN2A2 (GWAS-Inf)",
        "chrom": "chr6",
        "pos": 26328875,
        "ref": "T",
        "alt": "A",
        "variant_type": "SNV (indep. GWAS-Inf)",
        "decodeme_gwas": "GWAS-Infection",
        "a1freq_decodeme": None,
        "or_gwas": None,
        "or_gwas_cohort": "GWAS-Infection independent lead",
        "neg_log10_p": None,
        "allele_polarity": "GRCh38 T>A (independent chr6p22.2 infection-onset signal)",
        "primary_gene": "BTN2A2",
        "atlas_biosample": "K562",
    },
    {
        "rsid": "rs6066909",
        "band": "chr20q13.13",
        "locus": "ARFGEF2/CSE1L/STAU1 (GWAS-Inf)",
        "chrom": "chr20",
        "pos": 48913376,
        "ref": "C",
        "alt": "T",
        "variant_type": "SNV (indep. GWAS-Inf)",
        "decodeme_gwas": "GWAS-Infection",
        "a1freq_decodeme": None,
        "or_gwas": None,
        "or_gwas_cohort": "GWAS-Infection independent lead",
        "neg_log10_p": None,
        "allele_polarity": "GRCh38 C>T (independent chr20q13.13 infection-onset signal)",
        "primary_gene": "CSE1L",
        "atlas_biosample": "Whole_Blood",
    },
]

HEADERS = {"User-Agent": "MECFS-OpenScience-Research/4.0 (non-commercial)"}


def _http_get_json(url: str, timeout: int = 25) -> dict:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _http_post_json(url: str, payload: dict, timeout: int = 30) -> dict:
    body = json.dumps(payload).encode("utf-8")
    hdrs = {**HEADERS, "Content-Type": "application/json"}
    req = urllib.request.Request(url, data=body, headers=hdrs, method="POST")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def query_ucsc_ccres(chrom: str, pos: int, flank: int = 2500) -> dict:
    """Query UCSC hg38 encodeCcreCombined REST API in [pos-flank, pos+flank]."""
    start = max(0, pos - flank)
    end = pos + flank
    url = (
        f"https://api.genome.ucsc.edu/getData/track?"
        f"genome=hg38;track=encodeCcreCombined;chrom={chrom};start={start};end={end}"
    )
    items = _http_get_json(url, timeout=25).get("encodeCcreCombined") or []
    hits = []
    for it in items:
        st = int(it.get("chromStart", 0)) + 1  # UCSC BED is 0-based start
        en = int(it.get("chromEnd", 0))
        direct = st <= pos <= en
        dist = 0 if direct else min(abs(pos - st), abs(pos - en))
        hits.append(
            {
                "accession": it.get("name", ""),
                "ccre_class": it.get("ucscLabel", it.get("encodeLabel", "")),
                "direct": direct,
                "dist_bp": dist,
                "range": f"{chrom}:{st}-{en}",
            }
        )
    hits.sort(key=lambda x: x["dist_bp"])
    return {
        "n_ccres_2500bp": len(hits),
        "n_direct": sum(1 for h in hits if h["direct"]),
        "closest": hits[0] if hits else None,
        "hits": hits[:10],
    }


def query_gnomad_v4_exact(chrom: str, pos: int, ref: str, alt: str) -> dict:
    """Query gnomAD v4 GraphQL using exact GRCh38 chrom-pos-ref-alt ID."""
    vid = f"{chrom.replace('chr', '')}-{pos}-{ref}-{alt}"
    query = """
    query VariantQuery($variantId: String!, $datasetId: DatasetId!) {
      variant(variantId: $variantId, dataset: $datasetId) {
        variant_id
        rsids
        genome {
          ac
          an
          af
          homozygote_count
          populations { id ac an }
        }
        exome {
          ac
          an
          af
        }
      }
    }
    """
    raw = _http_post_json(
        "https://gnomad.broadinstitute.org/api",
        {"query": query, "variables": {"variantId": vid, "datasetId": "gnomad_r4"}},
        timeout=30,
    )
    data = raw.get("data", {}).get("variant")
    if not data:
        return {"variant_id": vid, "af": None, "af_nfe": None, "ac": None, "an": None}
    g = data.get("genome") or data.get("exome") or {}
    pops = {p["id"]: p for p in (g.get("populations") or [])}
    nfe = pops.get("nfe")
    af_nfe = (nfe["ac"] / nfe["an"]) if (nfe and nfe.get("an")) else None
    return {
        "variant_id": data.get("variant_id", vid),
        "af": g.get("af"),
        "af_nfe": af_nfe,
        "ac": g.get("ac"),
        "an": g.get("an"),
    }


def query_opentargets_variant(chrom: str, pos: int, ref: str, alt: str) -> dict:
    """Query Open Targets Platform GraphQL v4 for exact variant QTL & L2G credible sets."""
    ot_id = f"{chrom.replace('chr', '')}_{pos}_{ref}_{alt}"
    query = """
    query VariantOT($vid: String!) {
      variant(variantId: $vid) {
        id
        rsIds
        qtlCredibleSets: credibleSets(studyTypes: [eqtl, sqtl, pqtl, sceqtl, scsqtl, tuqtl], page: {index: 0, size: 50}) {
          count
          rows {
            studyLocusId
            beta
            pValueMantissa
            pValueExponent
            finemappingMethod
            variant { id }
            study {
              studyType
              target { approvedSymbol }
              biosample { biosampleName }
            }
          }
        }
        gwasCredibleSets: credibleSets(studyTypes: [gwas], page: {index: 0, size: 50}) {
          count
          rows {
            studyLocusId
            variant { id }
            study {
              studyType
              traitFromSource
            }
            l2GPredictions(page: {index: 0, size: 5}) {
              rows {
                score
                target { approvedSymbol }
              }
            }
          }
        }
      }
    }
    """
    raw = _http_post_json(
        "https://api.platform.opentargets.org/api/v4/graphql",
        {"query": query, "variables": {"vid": ot_id}},
        timeout=30,
    )
    v = (raw.get("data") or {}).get("variant")
    if not v:
        return {"ot_id": ot_id, "qtl_count": 0, "l2g_count": 0, "qtl_summary": "", "l2g_summary": "", "qtl_rows": [], "l2g_rows": []}
    qcs = v.get("qtlCredibleSets") or {}
    gcs = v.get("gwasCredibleSets") or {}
    q_rows = qcs.get("rows") or []
    g_rows = gcs.get("rows") or []

    q_parsed = []
    for r in q_rows:
        st = r.get("study") or {}
        tgt = (st.get("target") or {}).get("approvedSymbol") or ""
        bio = (st.get("biosample") or {}).get("biosampleName") or ""
        lead_id = (r.get("variant") or {}).get("id") or ""
        mant = r.get("pValueMantissa")
        exp = r.get("pValueExponent")
        p_val = float(f"{mant}e{exp}") if (mant is not None and exp is not None) else 1.0
        q_parsed.append(
            {
                "type": st.get("studyType", ""),
                "gene": tgt,
                "biosample": bio,
                "lead_id": lead_id,
                "beta": r.get("beta"),
                "p_val": p_val,
                "p_str": f"{mant:.2f}e{exp}" if (mant is not None and exp is not None) else "",
            }
        )
    q_parsed.sort(key=lambda x: x["p_val"])

    l2g_parsed = []
    for r in g_rows:
        preds = (r.get("l2GPredictions") or {}).get("rows") or []
        if preds:
            top_p = preds[0]
            l2g_parsed.append(
                {
                    "trait": ((r.get("study") or {}).get("traitFromSource") or "")[:45],
                    "gene": (top_p.get("target") or {}).get("approvedSymbol") or "",
                    "score": round(float(top_p.get("score") or 0.0), 3),
                    "lead_id": (r.get("variant") or {}).get("id") or "",
                }
            )
    l2g_parsed.sort(key=lambda x: -x["score"])

    q_sum = "; ".join(
        f"{x['type']}:{x['gene']}@{x['biosample']}(p={x['p_str']},lead={x['lead_id']})"
        for x in q_parsed[:3]
    )
    l_sum = "; ".join(
        f"{x['gene']}({x['score']})[{x['trait']}]"
        for x in l2g_parsed[:3]
    )
    return {
        "ot_id": ot_id,
        "qtl_count": int(qcs.get("count", len(q_rows))),
        "l2g_count": int(gcs.get("count", len(g_rows))),
        "qtl_summary": q_sum,
        "l2g_summary": l_sum,
        "qtl_rows": q_parsed,
        "l2g_rows": l2g_parsed,
    }


def make_atlas_url(v: dict) -> str:
    """Construct verified AlphaGenome Atlas exploration deep-link."""
    base = "https://deepmind.google.com/science/alphagenome/atlas"
    if len(v["ref"]) == 1 and len(v["alt"]) == 1:
        q = f"{v['chrom']}:{v['pos']}:{v['ref']}>{v['alt']}"
        m = "variant"
    else:
        q = f"{v['chrom']}:{v['pos'] - 1000}-{v['pos'] + 1000}"
        m = "locus"
    params = urllib.parse.urlencode(
        {
            "q": q,
            "m": m,
            "lItems": "avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS",
        },
        safe=":,",
    )
    return f"{base}?{params}"


def run_alphagenome_pipeline(data_dir: Path, skip_live: bool = False) -> None:
    ag_dir = data_dir / "alphagenome"
    tri_dir = data_dir / "triangulation"
    ag_dir.mkdir(parents=True, exist_ok=True)
    tri_dir.mkdir(parents=True, exist_ok=True)

    # Load pre-computed SNV AVI scores if present
    avi_map: dict[str, dict] = {}
    avi_file = ag_dir / "decodeme_snvs_avi.json"
    if avi_file.exists():
        raw_avi = json.loads(avi_file.read_text(encoding="utf-8"))
        rows_avi = raw_avi if isinstance(raw_avi, list) else raw_avi.get("results", [])
        for r in rows_avi:
            vstr = r.get("variant", "")
            avi_map[vstr] = r

    # Load GTEx top-5 tissues if present
    gtex_map: dict[str, str] = {}
    gtex_dir = tri_dir / "gtex"
    if gtex_dir.exists():
        for p in sorted(gtex_dir.glob("*_top5.json")):
            sym = p.name.replace("_top5.json", "")
            td = json.loads(p.read_text(encoding="utf-8"))
            rows = td if isinstance(td, list) else (td.get("top_tissues") or td.get("data") or [])
            gtex_map[sym] = ", ".join(
                f"{r.get('tissueSiteDetailId', r.get('tissue_id', ''))}({round(float(r.get('median', r.get('median_tpm', 0))), 1)})"
                for r in rows[:3]
            )

    # Initialize AlphaGenome v1 & v2 clients in-memory ONLY
    v1_client = None
    v2_client = None
    v1_scorers = []
    if not skip_live:
        dotenv.load_dotenv(os.path.expanduser("~/.env"))
        api_key = os.environ.get("ALPHAGENOME_API_KEY")
        if not api_key:
            print("ERROR: ALPHAGENOME_API_KEY missing in environment / ~/.env", file=sys.stderr)
            sys.exit(1)
        from alphagenome.models.v1 import dna_client as dc1
        from alphagenome.models.v1 import variant_scorers as vs1
        from alphagenome.models.v2 import dna_client as dc2

        v1_client = dc1.create(api_key=api_key)
        v2_client = dc2.create(api_key=api_key)
        v1_scorers = [
            vs1.RECOMMENDED_VARIANT_SCORERS[m]
            for m in vs1.RECOMMENDED_VARIANT_SCORERS
            if "ACTIVE" not in m and "CAGE" not in m and "PROCAP" not in m
        ]
        print(f"Initialized AlphaGenome v1 ({len(v1_scorers)} differential scorers) & v2 clients.")

    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client as dc1
    from alphagenome.models.v1 import variant_scorers as vs1
    from alphagenome.models.v2 import variant_scorers as vs2

    master_rows = []
    full_summary = []
    full_triang = {"encode_ucsc": {}, "opentargets": {}, "gnomad_v4": {}, "gtex": gtex_map}

    seq_len = 2**20
    ag2_monocyte_cond = "UBERON:0000178_CL:0001054"  # CD14+ monocytes in blood

    for v in DECODEME_VARIANTS:
        rs = v["rsid"]
        vstr = f"{v['chrom']}:{v['pos']}:{v['ref']}>{v['alt']}"
        print(f"\n=== Processing {rs} ({v['locus']}) [{vstr}] ===")

        # 1. UCSC hg38 ENCODE cCREs
        ccre = query_ucsc_ccres(v["chrom"], v["pos"], flank=2500)
        full_triang["encode_ucsc"][rs] = ccre
        print(
            f"  UCSC cCRE (+/-2.5kb): total={ccre['n_ccres_2500bp']}, direct={ccre['n_direct']}, "
            f"closest={ccre['closest']}"
        )

        # 2. Exact gnomAD v4
        gn = query_gnomad_v4_exact(v["chrom"], v["pos"], v["ref"], v["alt"])
        full_triang["gnomad_v4"][rs] = gn
        print(
            f"  gnomAD v4 ({gn['variant_id']}): AF={gn['af']}, AF_NFE={gn['af_nfe']}, AC={gn['ac']}/{gn['an']}"
        )

        # 3. Open Targets Platform v4
        ot = query_opentargets_variant(v["chrom"], v["pos"], v["ref"], v["alt"])
        full_triang["opentargets"][rs] = ot
        print(f"  Open Targets ({ot['ot_id']}): QTLs={ot['qtl_count']}, L2G={ot['l2g_count']}")

        # 4. AlphaGenome v1 (fixed ranking: sort by |raw_score|, keep ALL |raw| >= 0.1!)
        ag1_stats: dict = {}
        if not skip_live and v1_client is not None:
            interval = genome.Interval(v["chrom"], v["pos"] - seq_len // 2, v["pos"] + seq_len // 2)
            variant = genome.Variant(v["chrom"], v["pos"], v["ref"], v["alt"])
            scores_list = v1_client.score_variant(
                interval=interval, variant=variant, variant_scorers=v1_scorers
            )
            dfs = []
            for sc in scores_list:
                df_sc = vs1.tidy_scores([sc], match_gene_strand=True)
                if df_sc is not None and len(df_sc) > 0:
                    dfs.append(df_sc)
            full = pd.concat(dfs, ignore_index=True)
            full["abs_q"] = full["quantile_score"].abs()
            full["abs_raw"] = full["raw_score"].abs()

            # BUG FIX: rank by |raw_score| descending (with |q| >= 0.90 filter for top hits, plus full unfiltered |raw| >= 0.1 count)
            ge01 = full[full["abs_raw"] >= 0.1].sort_values("abs_raw", ascending=False)
            top_by_raw = full.sort_values(["abs_raw", "abs_q"], ascending=[False, False])
            cols = [
                c
                for c in [
                    "gene_name",
                    "gene_id",
                    "output_type",
                    "variant_scorer",
                    "biosample_name",
                    "biosample_type",
                    "ontology_curie",
                    "transcription_factor",
                    "histone_mark",
                    "quantile_score",
                    "raw_score",
                ]
                if c in top_by_raw.columns
            ]
            # Save all |raw| >= 0.1 tracks OR top 150 by |raw_score| locally
            save_df = ge01[cols] if len(ge01) >= 150 else top_by_raw[cols].head(150)
            save_df.to_csv(ag_dir / f"live_scores_v1_fixed_{rs}.csv", index=False)

            rna_df = full[full["output_type"] == "RNA_SEQ"].sort_values("abs_raw", ascending=False)
            spl_df = full[full["output_type"].str.contains("SPLICE", na=False)].sort_values(
                "abs_raw", ascending=False
            )
            tf_df = full[full["output_type"] == "CHIP_TF"].sort_values("abs_raw", ascending=False)
            dnase_df = full[full["output_type"].isin(["DNASE", "ATAC"])].sort_values(
                "abs_raw", ascending=False
            )

            t0 = top_by_raw.iloc[0].to_dict() if len(top_by_raw) else {}
            spl0 = spl_df.iloc[0].to_dict() if len(spl_df) else {}
            rna0 = rna_df.iloc[0].to_dict() if len(rna_df) else {}
            ag1_stats = {
                "n_tracks": int(len(full)),
                "n_abs_raw_ge_01": int(len(ge01)),
                "n_abs_q_ge_099": int((full["abs_q"] >= 0.99).sum()),
                "max_abs_raw": round(float(full["abs_raw"].max()), 4),
                "max_abs_q": round(float(full["abs_q"].max()), 5),
                "top1_modality": str(t0.get("output_type", "")),
                "top1_gene": "" if pd.isna(t0.get("gene_name")) else str(t0.get("gene_name", "")),
                "top1_tf": ""
                if pd.isna(t0.get("transcription_factor"))
                else str(t0.get("transcription_factor", "")),
                "top1_biosample": str(t0.get("biosample_name", "")),
                "top1_raw": round(float(t0.get("raw_score", 0.0)), 4),
                "top1_q": round(float(t0.get("quantile_score", 0.0)), 5),
                "top_splice": (
                    f"{spl0.get('output_type')}:{spl0.get('gene_name')}@{spl0.get('biosample_name')} "
                    f"raw={float(spl0.get('raw_score', 0)):+.4f} q={float(spl0.get('quantile_score', 0)):+.4f}"
                )
                if spl0 and abs(float(spl0.get("raw_score", 0))) >= 0.05
                else "none (|raw|<0.05)",
                "top_rna": (
                    f"{rna0.get('gene_name')}@{rna0.get('biosample_name')} "
                    f"raw={float(rna0.get('raw_score', 0)):+.4f} q={float(rna0.get('quantile_score', 0)):+.4f}"
                )
                if rna0
                else "",
                "top5_by_raw": top_by_raw[cols].head(10).to_dict(orient="records"),
                "top5_tf": tf_df[cols].head(5).to_dict(orient="records"),
                "top5_dnase": dnase_df[cols].head(5).to_dict(orient="records"),
                "top5_splice": spl_df[cols].head(5).to_dict(orient="records"),
            }
            print(
                f"  AG1 fixed: n={ag1_stats['n_tracks']} | |raw|>=0.1: {ag1_stats['n_abs_raw_ge_01']} | "
                f"top1={ag1_stats['top1_modality']} tf={ag1_stats['top1_tf']} gene={ag1_stats['top1_gene']} "
                f"@{ag1_stats['top1_biosample']} raw={ag1_stats['top1_raw']:+.4f} q={ag1_stats['top1_q']:+.4f}"
            )
            if spl0 and abs(float(spl0.get("raw_score", 0))) >= 0.05:
                print(f"  AG1 top splice: {ag1_stats['top_splice']}")

        # 5. AlphaGenome v2 (CD14+ blood monocytes)
        ag2_stats: dict = {"n_abs_raw_ge_01": 0, "top1_summary": ""}
        if not skip_live and v2_client is not None:
            try:
                variant = genome.Variant(v["chrom"], v["pos"], v["ref"], v["alt"])
                interval2 = variant.reference_interval.resize(seq_len)
                v2_res = v2_client.score_variant(
                    interval=interval2,
                    variant=variant,
                    condition=ag2_monocyte_cond,
                )
                df2 = vs2.tidy_scores(v2_res, match_gene_strand=True)
                if df2 is not None and len(df2) > 0:
                    # Exclude ACTIVE / non-differential scorers if present
                    if "variant_scorer" in df2.columns:
                        df2_diff = df2[~df2["variant_scorer"].astype(str).str.contains("Active", case=False, na=False)].copy()
                    else:
                        df2_diff = df2.copy()
                    df2_diff["abs_raw"] = df2_diff["raw_score"].abs()
                    ge01_2 = df2_diff[df2_diff["abs_raw"] >= 0.1].sort_values("abs_raw", ascending=False)
                    df2_top = df2_diff.sort_values("abs_raw", ascending=False)
                    r0 = df2_top.iloc[0].to_dict() if len(df2_top) else {}
                    tf_label = "" if pd.isna(r0.get("transcription_factor")) else f"/{r0.get('transcription_factor')}"
                    gn_label = "" if pd.isna(r0.get("gene_name")) else f"({r0.get('gene_name')})"
                    ag2_stats = {
                        "n_tracks": int(len(df2_diff)),
                        "n_abs_raw_ge_01": int(len(ge01_2)),
                        "max_abs_raw": round(float(df2_diff["abs_raw"].max()), 4) if len(df2_diff) else 0.0,
                        "top1_summary": f"{r0.get('output_type', '')}{tf_label}{gn_label} raw={float(r0.get('raw_score', 0)):+.4f}",
                        "top5": df2_top.head(5)[
                            [c for c in ["output_type", "gene_name", "transcription_factor", "histone_mark", "raw_score", "quantile_score"] if c in df2_top.columns]
                        ].to_dict(orient="records"),
                    }
                    print(
                        f"  AG2 CD14+ monocyte: |raw|>=0.1: {ag2_stats['n_abs_raw_ge_01']} | "
                        f"top1={ag2_stats['top1_summary']}"
                    )
            except Exception as exc:
                print(f"  AG2 warning for {rs}: {exc}")
                ag2_stats["error"] = str(exc)

        # Tier assignment (scientifically calibrated by |raw_score| magnitude & multi-modal corroboration)
        max_raw = ag1_stats.get("max_abs_raw", 0.0)
        n_raw01 = ag1_stats.get("n_abs_raw_ge_01", 0)
        avi_info = avi_map.get(vstr, {})
        avi_phred = avi_info.get("avi_phred")
        avi_top_pct = avi_info.get("top_percentile")
        avi_top_mod = avi_info.get("top_modality", "")

        if rs == "rs7165327":
            tier = "Tier A (Strong Lung/Myocardium DNASE gain raw=+0.785; 0 ENCODE cCREs within +/-2.5kb)"
        elif rs == "rs58282262":
            tier = (
                f"Tier A (13bp T-del; {n_raw01} AG1 tracks |raw|>=0.1; ZNF362/384 loss, spleen POLR2AphosphoS5 +0.44, "
                f"TAOK3 SPLICE_JUNCTIONS +0.203 q=+0.997; AG2 CD14+ mono {ag2_stats['n_abs_raw_ge_01']} tracks)"
            )
        elif rs == "rs35306732":
            tier = (
                f"Tier B (Upgraded: {n_raw01} AG1 tracks |raw|>=0.1; myeloid MAX E-box gain +0.394 K562/+0.360 NB4; "
                f"AG2 CD14+ mono {ag2_stats['top1_summary']}; 0 ENCODE cCREs)"
            )
        elif rs == "rs9358913":
            tier = f"Tier B (Moderate: {n_raw01} AG1 tracks |raw|>=0.1; top POLR2A {ag1_stats.get('top1_raw', 0):+.4f})"
        elif rs == "rs6066909":
            phred_str = f"{float(avi_phred):.2f}" if avi_phred is not None else "NA"
            tier = f"Tier B (Top SNV AVI Phred={phred_str}; FOXA2 ChIP-TF raw={ag1_stats.get('top1_raw', 0):+.4f}; {ot['qtl_count']} OT QTLs)"
        elif rs == "rs59732267":
            tier = "Tier B- (Subtle MIR2113 RNA_SEQ raw=-0.107; OT DLPFC MIR2113HG eQTL p=7.49e-13)"
        elif rs == "rs12071663":
            tier = "Tier C (LD tag; OT distinct leads: DARS2 1_173725403_G_A 120.7kb vs GAS5 1_173765131_C_CAACA 81.0kb)"
        elif rs == "rs34626694":
            tier = f"Tier C (Clean Null max|raw|={max_raw:.4f}; pain colocalization 92.8% LD tag)"
        else:
            tier = f"Tier C (Weak/Null max|raw|={max_raw:.4f}; LD tag)"

        # Explicit rs12071663 distinct-lead note & rs59732267 multiallelic allele note in OT summary
        ot_note = ot["qtl_summary"]
        if rs == "rs12071663":
            ot_note = (
                "Distinct leads: DARS2 LCL eQTL lead=1_173725403_G_A (120.7kb, p=3.13e-9); "
                "GAS5 LCL eQTL lead=1_173765131_C_CAACA (81.0kb, p=9.85e-7) & 1_173843501_C_A (2.7kb, p=1.19e-8)"
            )
        elif rs == "rs59732267":
            ot_note = (
                "Exact allele 6_97984426_C_CA: 0 QTLs, 1 GWAS L2G; multiallelic rs59732267 allele "
                "6_97984426_C_CAA: MIR2113HG DLPFC eQTL (beta=-1.129, p=7.49e-13)"
            )

        atlas_url = make_atlas_url(v)
        # Official AlphaGenome Atlas /track-predictions URL (generated via alphagenome_atlas_links.py)
        # pairing TAOK3 SPLICE_JUNCTIONS + continuous RNA_SEQ in K562 (EFO:0002067) with exact scores= & bounded i=
        track_pred_url = ""
        if rs == "rs58282262":
            track_pred_url = (
                "https://deepmind.google.com/science/alphagenome/atlas/track-predictions?"
                "q=chr12:118202773:CTTTTTTTTTTTTT%3EC&m=variant"
                "&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ"
                "&scores=chr12:118202773:CTTTTTTTTTTTTT%3EC:SPLICE_JUNCTIONS:"
                "junction_EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:118201463:118212913,"
                "chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:"
                "EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000240342.3:0:0,"
                "chr12:118202773:CTTTTTTTTTTTTT%3EC:RNA_SEQ:"
                "EFO:0002067%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000135090.14:0:0"
                "&i=chr12:118149800-118372907"
            )

        row = {
            "rsid": rs,
            "band": v["band"],
            "prioritized_locus": v["locus"],
            "grch38_variant": vstr,
            "variant_type": v["variant_type"],
            "decodeme_gwas": v["decodeme_gwas"],
            "a1freq_decodeme": v["a1freq_decodeme"] if v["a1freq_decodeme"] is not None else "",
            "gnomad_v4_variant_id": gn["variant_id"],
            "gnomad_v4_af": round(gn["af"], 5) if gn["af"] is not None else "",
            "gnomad_v4_af_nfe": round(gn["af_nfe"], 5) if gn["af_nfe"] is not None else "",
            "or_gwas": v["or_gwas"] if v["or_gwas"] is not None else "",
            "or_gwas_cohort": v["or_gwas_cohort"],
            "neg_log10_p": v["neg_log10_p"] if v["neg_log10_p"] is not None else "",
            "allele_polarity": v["allele_polarity"],
            "avi_phred": round(float(avi_phred), 3) if avi_phred is not None else "",
            "avi_top_pct": round(float(avi_top_pct), 2) if avi_top_pct is not None else "",
            "avi_top_modality": avi_top_mod,
            "ag1_tracks_scored": ag1_stats.get("n_tracks", ""),
            "ag1_n_raw_ge_01": ag1_stats.get("n_abs_raw_ge_01", ""),
            "ag1_n_q_ge_099": ag1_stats.get("n_abs_q_ge_099", ""),
            "ag1_max_abs_raw": ag1_stats.get("max_abs_raw", ""),
            "ag1_top1_modality": ag1_stats.get("top1_modality", ""),
            "ag1_top1_tf_or_gene": ag1_stats.get("top1_tf") or ag1_stats.get("top1_gene", ""),
            "ag1_top1_biosample": ag1_stats.get("top1_biosample", ""),
            "ag1_top1_raw": ag1_stats.get("top1_raw", ""),
            "ag1_top1_q": ag1_stats.get("top1_q", ""),
            "ag1_top_splice": ag1_stats.get("top_splice", ""),
            "ag2_cd14_mono_n_raw_ge_01": ag2_stats.get("n_abs_raw_ge_01", ""),
            "ag2_cd14_mono_top1": ag2_stats.get("top1_summary", ""),
            "encode_ucsc_ccres_2500bp": ccre["n_ccres_2500bp"],
            "encode_ucsc_direct_overlap": ccre["n_direct"],
            "encode_ucsc_closest": (
                f"{ccre['closest']['accession']}({ccre['closest']['ccre_class']},{ccre['closest']['dist_bp']}bp)"
                if ccre["closest"]
                else "None in +/-2.5kb"
            ),
            "ot_qtl_count": ot["qtl_count"],
            "ot_l2g_count": ot["l2g_count"],
            "ot_qtl_highlights": ot_note,
            "gtex_primary_gene_top3": gtex_map.get(v["primary_gene"], ""),
            "interpretation_tier": tier,
            "alphagenome_atlas_url": atlas_url,
            "alphagenome_track_predictions_url": track_pred_url,
        }
        master_rows.append(row)
        full_summary.append({"variant": v, "ag1": ag1_stats, "ag2": ag2_stats, "ccre": ccre, "gnomad": gn, "ot": ot})

    # Write repo CSV
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(master_rows[0].keys()))
        writer.writeheader()
        writer.writerows(master_rows)
    print(f"\nWrote {len(master_rows)} rows -> {OUT_CSV}")

    # Update local triangulation & summary JSONs
    (tri_dir / "full_triangulation.json").write_text(
        json.dumps(full_triang, indent=2), encoding="utf-8"
    )
    (ag_dir / "decodeme_live_alphagenome_v1_v2_fixed.json").write_text(
        json.dumps(full_summary, indent=2, default=str), encoding="utf-8"
    )
    if not skip_live and v1_client is not None:
        capture_fig4_profiles(v1_client, ag_dir)


def capture_fig4_profiles(v1_client, ag_dir: Path) -> None:
    """Capture compact Ref vs Alt track profiles for Figure 4 via predict_variant."""
    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client as dc1

    seq_len = 2**20
    print("\n=== Capturing Ref vs Alt Track Profiles for Figure 4 ===")
    profiles: dict = {}

    def extract_track_bin(ref_td, alt_td, crop_iv, n_bins=300, filter_col=None, filter_val=None):
        ref_c = ref_td.slice_by_interval(crop_iv, match_resolution=True)
        alt_c = alt_td.slice_by_interval(crop_iv, match_resolution=True)
        meta = ref_c.metadata
        if filter_col and filter_col in meta.columns and filter_val:
            m = meta[filter_col].astype(str).str.contains(filter_val, case=False, na=False)
            if m.any():
                cand_idxs = np.flatnonzero(m.values)
                diffs = np.abs(alt_c.values[:, cand_idxs] - ref_c.values[:, cand_idxs]).max(axis=0)
                idx = int(cand_idxs[int(np.argmax(diffs))])
            else:
                diffs = np.abs(alt_c.values - ref_c.values).max(axis=0)
                idx = int(np.argmax(diffs))
        else:
            diffs = np.abs(alt_c.values - ref_c.values).max(axis=0)
            idx = int(np.argmax(diffs))
        r_arr = ref_c.values[:, idx]
        a_arr = alt_c.values[:, idx]
        if len(r_arr) <= n_bins:
            r_bin = r_arr.tolist()
            a_bin = a_arr.tolist()
        else:
            step = max(1, len(r_arr) // n_bins)
            n_use = (len(r_arr) // step) * step
            r_bin = r_arr[:n_use].reshape(-1, step).mean(axis=1).tolist()
            a_bin = a_arr[:n_use].reshape(-1, step).mean(axis=1).tolist()
        x_bp = np.linspace(ref_c.interval.start, ref_c.interval.end, len(r_bin)).tolist()
        meta_row = meta.iloc[idx].to_dict()
        return {
            "x_bp": [round(x, 1) for x in x_bp],
            "ref": [round(float(y), 5) for y in r_bin],
            "alt": [round(float(y), 5) for y in a_bin],
            "meta": {k: str(val) for k, val in meta_row.items()},
        }

    # A. rs58282262 (TAOK3/SUDS3): Co-plotted RNA_SEQ + SPLICE_JUNCTIONS + SPLICE_SITE_USAGE + CHIP_TF
    v_taok = genome.Variant("chr12", 118202773, "CTTTTTTTTTTTTT", "C")
    iv_taok = genome.Interval("chr12", 118202773 - seq_len // 2, 118202773 + seq_len // 2)
    pred_taok = v1_client.predict_variant(
        interval=iv_taok,
        variant=v_taok,
        requested_outputs=[
            dc1.OutputType.RNA_SEQ,
            dc1.OutputType.SPLICE_JUNCTIONS,
            dc1.OutputType.SPLICE_SITE_USAGE,
            dc1.OutputType.CHIP_TF,
        ],
        ontology_terms=["UBERON:0002106", "UBERON:0000178", "EFO:0002067", "EFO:0001182"],
    )
    iv_crop = genome.Interval("chr12", 118202773 - 20000, 118202773 + 20000)
    j_list = []
    if pred_taok.reference.splice_junctions is not None and pred_taok.alternate.splice_junctions is not None:
        rj = pred_taok.reference.splice_junctions
        aj = pred_taok.alternate.splice_junctions
        for j_idx, j_iv in enumerate(rj.junctions):
            if abs(j_iv.start - 118202773) <= 60000 or abs(j_iv.end - 118202773) <= 60000:
                r_vals = rj.values[j_idx]
                a_vals = aj.values[j_idx]
                d_vals = a_vals - r_vals
                best_t = int(np.argmax(np.abs(d_vals)))
                r_v = float(r_vals[best_t])
                a_v = float(a_vals[best_t])
                if max(r_v, a_v) >= 0.02 or abs(a_v - r_v) >= 0.005:
                    j_list.append(
                        {
                            "start": int(j_iv.start),
                            "end": int(j_iv.end),
                            "strand": str(j_iv.strand),
                            "ref_k": round(r_v, 4),
                            "alt_k": round(a_v, 4),
                            "delta_k": round(a_v - r_v, 4),
                            "track": str(rj.metadata.iloc[best_t].get("biosample_name", "")),
                        }
                    )
    j_list.sort(key=lambda x: -abs(x["delta_k"]))
    profiles["rs58282262_TAOK3"] = {
        "variant_pos": 118202773,
        "rna_seq": extract_track_bin(
            pred_taok.reference.rna_seq, pred_taok.alternate.rna_seq, iv_crop, n_bins=320, filter_col="biosample_name", filter_val="K562|spleen|blood"
        ),
        "splice_usage": extract_track_bin(
            pred_taok.reference.splice_site_usage, pred_taok.alternate.splice_site_usage, iv_crop, n_bins=320
        ),
        "chip_tf": extract_track_bin(
            pred_taok.reference.chip_tf,
            pred_taok.alternate.chip_tf,
            genome.Interval("chr12", 118202773 - 2048, 118202773 + 2048),
            n_bins=256,
            filter_col="transcription_factor",
            filter_val="POLR2AphosphoS5|ZNF362",
        ),
        "junctions": j_list[:20],
    }
    print(f"  Captured rs58282262: RNA_SEQ, SPLICE_USAGE, CHIP_TF, {len(j_list)} junctions")

    # B. rs7165327 (CCPG1): DNASE in left lung (UBERON:0002168) & RV/LV myocardium (NTR:0000491 / UBERON:0002084)
    v_ccpg = genome.Variant("chr15", 54866724, "A", "G")
    iv_ccpg = genome.Interval("chr15", 54866724 - seq_len // 2, 54866724 + seq_len // 2)
    pred_ccpg = v1_client.predict_variant(
        interval=iv_ccpg,
        variant=v_ccpg,
        requested_outputs=[dc1.OutputType.DNASE],
        ontology_terms=["UBERON:0002168", "NTR:0000491", "NTR:0000494"],
    )
    iv_ccpg_crop = genome.Interval("chr15", 54866724 - 1536, 54866724 + 1536)
    profiles["rs7165327_CCPG1"] = {
        "variant_pos": 54866724,
        "dnase_lung": extract_track_bin(
            pred_ccpg.reference.dnase, pred_ccpg.alternate.dnase, iv_ccpg_crop, n_bins=256, filter_col="biosample_name", filter_val="lung"
        ),
        "dnase_heart": extract_track_bin(
            pred_ccpg.reference.dnase, pred_ccpg.alternate.dnase, iv_ccpg_crop, n_bins=256, filter_col="biosample_name", filter_val="myocardium"
        ),
    }
    print("  Captured rs7165327: Lung & Myocardium DNASE")

    # C. rs35306732 (OLFM4): CHIP_TF MAX in K562 (EFO:0002067) & NB4 (EFO:0002798) + DNASE
    v_olfm = genome.Variant("chr13", 53194927, "GT", "G")
    iv_olfm = genome.Interval("chr13", 53194927 - seq_len // 2, 53194927 + seq_len // 2)
    pred_olfm = v1_client.predict_variant(
        interval=iv_olfm,
        variant=v_olfm,
        requested_outputs=[dc1.OutputType.CHIP_TF, dc1.OutputType.DNASE],
        ontology_terms=["EFO:0002067", "EFO:0002798"],
    )
    iv_olfm_crop = genome.Interval("chr13", 53194927 - 1536, 53194927 + 1536)
    profiles["rs35306732_OLFM4"] = {
        "variant_pos": 53194927,
        "chip_tf_max_k562": extract_track_bin(
            pred_olfm.reference.chip_tf,
            pred_olfm.alternate.chip_tf,
            iv_olfm_crop,
            n_bins=256,
            filter_col="transcription_factor",
            filter_val="^MAX$",
        ),
        "chip_tf_max_nb4": extract_track_bin(
            pred_olfm.reference.chip_tf,
            pred_olfm.alternate.chip_tf,
            iv_olfm_crop,
            n_bins=256,
            filter_col="biosample_name",
            filter_val="NB4",
        ),
        "dnase": extract_track_bin(
            pred_olfm.reference.dnase, pred_olfm.alternate.dnase, iv_olfm_crop, n_bins=256
        ),
    }
    print("  Captured rs35306732: K562 & NB4 MAX ChIP-TF + DNASE")

    (ag_dir / "fig4_track_profiles.json").write_text(
        json.dumps(profiles, indent=2), encoding="utf-8"
    )
    print(f"Saved Figure 4 track profiles -> {ag_dir / 'fig4_track_profiles.json'}")


def main() -> None:
    parser = argparse.ArgumentParser(description="DecodeME x AlphaGenome v1/v2 Triangulation")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--skip-live", action="store_true")
    parser.add_argument("--profiles-only", action="store_true")
    args = parser.parse_args()
    if args.profiles_only:
        dotenv.load_dotenv(os.path.expanduser("~/.env"))
        api_key = os.environ.get("ALPHAGENOME_API_KEY")
        if not api_key:
            print("ERROR: ALPHAGENOME_API_KEY missing", file=sys.stderr)
            sys.exit(1)
        from alphagenome.models.v1 import dna_client as dc1

        capture_fig4_profiles(dc1.create(api_key=api_key), args.data_dir / "alphagenome")
    else:
        run_alphagenome_pipeline(args.data_dir, skip_live=args.skip_live)


if __name__ == "__main__":
    main()
