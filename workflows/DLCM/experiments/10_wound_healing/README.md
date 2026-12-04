## README for ./DLCM/10_wound_healing

Data-driven wound healing experiment combining internal cell cycle
progression with population-level cell proliferation and migration.
Replicates certain aspects of _in vitro_ fibroblast experiments in [1].
Runs using the DLCM-solver in URDME.

E. Blom 2026-11-02

### Codes
* **run_wound_healing.m** Runs simulations of the main model; saves data
* **wound_healing.m** Wound healing model of [1].
* **data2DLCM.mat** Maps cell data positions to cell in a DLCM mesh.

visual/
* **Case_i_100S.mat** Data from 100 samples of Case (i) simulations.
* **Case_ii_100S.mat** Data from 100 samples of Case (ii) simulations.
* **Case_iii_100S.mat** Data from 100 samples of Case (iii) simulations.
* **Case_iii_greensleft_100S.mat** Data from 100 samples of Case (iii)
  simulations with cells in the S/G2/M phase occupying the left side of the
  population.
* **Case_iii_greensright_100S.mat** Data from 100 samples of Case (iii)
  simulations with cells in the S/G2/M phase occupying the right side of the
  population.
* **cell_cycle_dynamics.mat** Visualises the cell cycle progression, both
  from the data and the DLCM simulations.
* **cell_migration_dynamics.mat** Visualises the wound closure, both
  from the data and the DLCM simulations.
* **ticker_histogram.mat** Visualises the distribution of ticks (cell cycle
  stages).
* **visualise_spatial_data.mat** Visualises the data-DLCM mapping (Fig. 1
  in [1]) 
* **wh_sidebyside_exp.mat** DLCM simulation used to visualise the mapping
  from data to the DLCM mesh in **visualise_spatial_data.m**.


### References:
  [1] E. Blom, Q. Peng, L. Pomfret, R. Mort, S. Engblom. "Towards
  Data-Driven Modeling of Cell Cycle and Wound Closure Processes".
  ArXiv Preprint (2026) \
