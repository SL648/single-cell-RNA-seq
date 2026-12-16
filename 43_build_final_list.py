# Final mechanosensitive list from mech_candidates_full.csv (this step had no script before).
# Rule: proposed_main_strict, minus 7 manual removals, plus 4 literature-only DCM genes (manual retain).
# Usage: python 43_build_final_list.py [candidates_full.csv] [out.csv]
import sys
import pandas as pd
src = sys.argv[1] if len(sys.argv) > 1 else "mech_list_2026Dec/mech_candidates_full.csv"
out = sys.argv[2] if len(sys.argv) > 2 else "mech_list_2026Dec/mech_main_list_FINAL.csv"
REMOVE = ["BAD", "FGF2", "GATA4", "JUN", "MAPK3", "MAPK8", "PIK3CA"]
RETAIN = ["DES", "FHL2", "LMNA", "NEXN"]
CAT = ["Sarcomere/Z-disc", "Cytoskeleton", "Intercalated disc/sarcolemma", "Focal adhesion/integrin",
       "ECM/integrin", "Ion channel", "Nucleus/LINC"]
COLS = ["gene", "category", "selection", "sources", "core_sets", "struct_sets", "literature_type", "in_IPMS",
        "ClinGen_DCM", "CM_meanCPM", "EC_meanCPM", "CM_pct_nuclei", "EC_pct_nuclei", "CM_LV_DCM_vs_donor_logFC",
        "CM_LV_DCM_vs_donor_FDR", "EC_LV_DCM_vs_donor_logFC", "EC_LV_DCM_vs_donor_FDR", "n_sig_broad_contrasts", "sig_contrasts"]
d = pd.read_csv(src, dtype=str, keep_default_na=False)
strict = d.proposed_main_strict.str.upper() == "TRUE"
assert set(RETAIN) <= set(d.gene)
m = d[(strict & ~d.gene.isin(REMOVE)) | d.gene.isin(RETAIN)].copy()
m["selection"] = ["literature-only, significant DCM gene (manual retain)" if g in RETAIN
                  else "rule: expressed + >=2 sources + sig" for g in m.gene]
m["in_IPMS"] = m.in_IPMS.str.title()
m["o"] = m.category.map(CAT.index)
m = m.sort_values(["o", "gene"])[COLS]
m.to_csv(out, index=False)
print("strict", strict.sum(), "final", len(m))
