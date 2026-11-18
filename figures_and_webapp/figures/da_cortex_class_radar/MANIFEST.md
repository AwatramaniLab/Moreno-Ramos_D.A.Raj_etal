# da_cortex_class_radar

DA subtype x 13 Hintiryan 2016 / Harris 2019 cortical classes: fold enrichment with 95% intervals
from 100 mouse-resampled refits.

| | |
|---|---|
| compute/ | `compute_da_cortex_class_radar.py` -> `frozen/da_cortex_class_fold.csv` (run `make prep` first) |
| frozen/ | `da_cortex_class_fold.csv`: fold, ci_lo, ci_hi, q_fdr, significant; 6 subtypes x 13 classes |
| code/ | `plot_da_cortex_class_radar.py` |
| output/ | `da_cortex_class_radar_grid_piecewise-axis` (`.png`, `.ai`) |

Classification table: `data/updated/corticostriatal_classification_Hintiriyan and Harris et al.xlsx`.
