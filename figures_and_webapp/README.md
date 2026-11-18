# oscar_final

Code, intermediate tables and figures for the dopamine (DA) projection manuscript, and the
DopaConnect web app.

```
Makefile
common/             data loader, figure writer, labels, fonts
  compute/          shared preparation of the raw surfaces and mouse bootstraps (R)
data/               raw data (not included; only needed for `make compute`)
figures/
  da_cortex_class_radar/   DA subtype x 13 Hintiryan/Harris classes
  msn_target_cartoon/      DA -> SPN -> cortex cartoon
  receptor_targets/        druggable receptors per DA subtype
webapp/             DopaConnect
```

Each figure folder:

| Folder | Holds |
|---|---|
| `compute/` | raw data -> tables in `frozen/` |
| `frozen/` | the tables the drawing code reads |
| `code/` | `frozen/` -> figure |
| `output/` | figure as `.png` (600 dpi) and `.ai` |

```bash
make figures    # draw all figures from frozen/
make compute    # rebuild frozen/ from data/ (needs R and the raw data)
```

`make compute` expects:

```
data/final/    all.DA.projection.splines.rds, MSN.updated.splines.rds, cortico.updated.splines.rds,
               SNc.mask.rds, VTA.mask.rds
data/updated/  bootstraps.rds, bootstraps_aldhflpo.rds, SNc.Aldh1a1Flpo_surface.rds,
               corticostriatal_classification_Hintiriyan and Harris et al.xlsx
```

Python: numpy, pandas, scipy, matplotlib, pyreadr, openpyxl, fonttools; scanpy for the receptor
compute step. R: base only.
