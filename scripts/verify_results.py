"""
Zero-dependency automated scientific integrity verification script for mecfs-alphafold-kinome.

Verifies:
1. All required deliverables (docs, figures, CSVs, scripts, licenses, metadata) exist.
2. Core statistical, structural, STRING, and pharmacology CSV invariants match published whitepaper numbers.
3. Zero leaked private local paths or institution-specific draft leftovers in neutral docs.
"""

import csv
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent


def read_csv(rel_path: str) -> list[dict[str, str]]:
    with (REPO_ROOT / rel_path).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check(condition: bool, msg: str, failures: list[str]) -> None:
    if condition:
        print(f"  [PASS] {msg}")
    else:
        print(f"  [FAIL] {msg}")
        failures.append(msg)


def main() -> int:
    failures: list[str] = []
    print("=== mecfs-alphafold-kinome Automated Integrity Audit ===\n")

    # 1. File presence checks
    required_files = [
        "README.md",
        "LICENSE",
        "CITATION.cff",
        "requirements.txt",
        "CONTRIBUTING.md",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.md",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_EN.pdf",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.md",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_EN.pdf",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.md",
        "docs/MECFS_AlphaFold_Kinome_Whitepaper_v3_DE.pdf",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.md",
        "docs/MECFS_AlphaFold_Kinome_ExecutiveSummary_v3_DE.pdf",
        "figures/Fig1_Kinase_Enrichment_Audit.png",
        "figures/Fig2_Kinase_x_MECFS_Pillar_Heatmap.png",
        "figures/Fig3_Drug_Feasibility_Pharmacovigilance_Matrix.png",
        "results/MECFS_v3_Matched_ClusterPerm_Stats.csv",
        "results/MECFS_v3_Site_Directionality_pLDDT_Table.csv",
        "results/MECFS_v3_Drug_Safety_DDI_Matrix.csv",
        "results/MECFS_v3_STRING_Edges_9606.csv",
    ]
    for rel in required_files:
        p = REPO_ROOT / rel
        check(p.exists() and p.stat().st_size > 0, f"File exists & non-empty: {rel}", failures)

    # 2. Statistical invariants (v3 Matched Cluster Permutation)
    stats = read_csv("results/MECFS_v3_Matched_ClusterPerm_Stats.csv")
    check(len(stats) == 117, f"Stats table has 117 ME/CFS-active kinases (got {len(stats)})", failures)
    fdr_sig = sum(1 for r in stats if float(r["CTRLMatched_ClusterPerm_BH_FDR"]) < 0.05)
    check(fdr_sig == 0, f"Zero individual kinases survive kinome-wide BH-FDR < 0.05 (got {fdr_sig})", failures)
    nom_kinases = {r["Kinase_Gene"] for r in stats if float(r["CTRLMatched_ClusterPerm_p"]) < 0.05}
    for expected in ["ADRBK1", "ADRBK2", "GRK5", "CSNK1D", "PRKAA1"]:
        check(expected in nom_kinases, f"Expected nominal kinase present (p_clust < 0.05): {expected}", failures)
    ck2_rows = [r for r in stats if r["Kinase_Gene"] == "CSNK2A1"]
    ck2_p = float(ck2_rows[0]["CTRLMatched_ClusterPerm_p"]) if ck2_rows else -1.0
    check(abs(ck2_p - 0.2416) < 0.005, f"CSNK2A1 matched cluster p_clust ~ 0.2416 (got {ck2_p:.4f})", failures)

    # 3. Site directionality & AlphaFold DB v6 pLDDT invariants
    sites = read_csv("results/MECFS_v3_Site_Directionality_pLDDT_Table.csv")
    check(len(sites) == 34, f"Site table has 34 prioritized phosphosites (got {len(sites)})", failures)
    folded = sum(1 for r in sites if float(r["Residue_pLDDT"]) >= 70.0)
    check(folded == 2, f"Exactly 2/34 sites reside in folded domains pLDDT >= 70 (got {folded})", failures)

    # 4. Drug safety & DDI invariants
    drugs = read_csv("results/MECFS_v3_Drug_Safety_DDI_Matrix.csv")
    check(len(drugs) == 14, f"Drug safety/DDI matrix has 14 evaluated rows (got {len(drugs)})", failures)

    # 5. STRING v12 human edge invariants
    edges = read_csv("results/MECFS_v3_STRING_Edges_9606.csv")
    check(len(edges) == 343, f"STRING v12 human network has 343 edges >= 0.400 (got {len(edges)})", failures)
    hc_edges = sum(1 for r in edges if float(r["combined_score"]) >= 0.700)
    check(hc_edges == 152, f"STRING v12 high-confidence edges >= 0.700 = 152 (got {hc_edges})", failures)

    # 6. Neutral public repo hygiene check (no leaked local Windows paths in docs/)
    for md_path in sorted((REPO_ROOT / "docs").glob("*.md")):
        txt = md_path.read_text(encoding="utf-8")
        check("C:\\forschung" not in txt, f"No local C:\\forschung path in {md_path.name}", failures)
        check("Charite_DoorOpener" not in txt, f"No Charite_DoorOpener ref in {md_path.name}", failures)
        check("Charite_CoverLetter" not in txt, f"No Charite_CoverLetter ref in {md_path.name}", failures)

    print(f"\n=== Summary: {len(failures)} failure(s) ===")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
