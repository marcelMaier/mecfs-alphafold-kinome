# Contributing & Open Scientific Collaboration

We warmly welcome critical review, statistical audits, experimental validation data, and pull requests from ME/CFS researchers, bioinformaticians, medicinal chemists, and patient-scientists.

## Core Scientific Standards

To keep this repository rigorous, transparent, and trustworthy for academic laboratories:

1. **Preclinical Framing Only:** Never present computational predictions or off-label drug discussions as clinical treatment advice or patient self-administration recommendations.
2. **Statistical Discipline:**
   - Do not use naive site-level tests without controlling for within-protein correlation (always use protein-cluster permutation or equivalent clustered models).
   - Always test against compartment-, kinase-status-, and sequence-length-matched negative controls, and report multiple-testing correction (`BH-FDR`) across the full tested feature union transparently — including null and negative results.
3. **Verify Every Citation & Registry ID:** All PMIDs, PMCIDs, UniProt accessions, PDB IDs, ChEMBL IDs, OpenFDA FAERS counts, and ClinicalTrials.gov NCT numbers must be verified live against primary APIs/records.
4. **Separate Evidence Tiers Strictly:** Keep controlled human omics / clinical trial data strictly separated from preclinical cell/animal studies and uncontrolled online patient anecdotes.
5. **Respect Upstream Licenses:** Maintain non-commercial research attribution (`CC BY-NC 4.0`) for all AlphaFold DB / AlphaFold Kinome derived artifacts and preserve database license records in `licenses/`.

## High-Value Contributions Welcome

- **New Human ME/CFS / Post-Exertional Malaise (PEM) Phosphoproteomics or Transcriptomics Datasets:** Run our cluster-permutation cross-reference script against newly published cohorts to test whether predicted kinase–substrate pairs replicate *in vivo*.
- **Experimental *Ex Vivo* Results (Assays A–D):** Negative and positive pilot assay readouts (HUVEC eNOS T495, PBMC R406 IRF3 vs. TAK1 gate, NK TRPM3/p62-S403, B-cell circadian/STOML2 BN-PAGE) are equally valuable.
- **Typo, Reference, or Pharmacology Corrections:** Open a GitHub Issue or Pull Request with primary PMID/label citations.

## Running Automated Integrity Checks

Before opening a pull request, run:

```bash
python scripts/verify_results.py
```

All assertions must pass with exit code `0`.
