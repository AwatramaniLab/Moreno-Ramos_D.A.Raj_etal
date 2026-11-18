# receptor_targets

Druggable receptors per mouse DA subtype (18 subtypes; GtoPdb v2026.2), gene labels colored by
drug-approval tier.

| | |
|---|---|
| compute/ | `compute_receptor_tables.py` (atlas h5ad -> frozen tables), `prepare_receptor_annotation.py` |
| frozen/ | `receptor_z.csv`, `receptor_pct.csv`, `figure_columns.csv`, `receptor_annotation.csv`, `subtype_crosswalk.csv` |
| code/ | `plot_receptor_targets.py` |
| output/ | `fig_druggable_targets_oscar_dotplot` (`.png`, `.ai`) |

Input: mouse DA atlas h5ad (Gaertner, Oram et al., eLife 2024), SCTransform corrected counts,
CP10K + log1p. The h5ad is not included:

    make compute-receptor H5AD=/path/to/Mouse_LRRK2_Dopamine_rawX.h5ad
