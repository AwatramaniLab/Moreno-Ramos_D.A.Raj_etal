# make figures   draw every figure from frozen/
# make compute   rebuild frozen/ from data/
# make all       both

PY ?= python
RSCRIPT ?= Rscript
F = figures
export PYTHONDONTWRITEBYTECODE = 1

.PHONY: all figures compute prep radar cartoon receptor compute-radar compute-cartoon compute-receptor

all: compute figures

figures: radar cartoon receptor

radar:
	$(PY) $(F)/da_cortex_class_radar/code/plot_da_cortex_class_radar.py
cartoon:
	$(PY) $(F)/msn_target_cartoon/code/plot_msn_target_cartoon.py
receptor:
	$(PY) $(F)/receptor_targets/code/plot_receptor_targets.py

compute: prep compute-radar compute-cartoon

prep:
	$(RSCRIPT) common/compute/prepare_final_surfaces.R
	$(RSCRIPT) common/compute/precompute_da_flpo_bootstrap.R
	$(RSCRIPT) common/compute/precompute_da_mouse_bootstrap.R

compute-radar:
	$(PY) $(F)/da_cortex_class_radar/compute/compute_da_cortex_class_radar.py
compute-cartoon:
	$(PY) $(F)/msn_target_cartoon/compute/compute_msn_target_cartoon.py

# make compute-receptor H5AD=/path/to/Mouse_LRRK2_Dopamine_rawX.h5ad
compute-receptor:
	$(PY) $(F)/receptor_targets/compute/compute_receptor_tables.py $(H5AD) $(LAYER)
