## README for ./DLCM/experiments

E. Blom 2026-11-06 (long-range folder)
E. Blom 2025-04-16

### Sample models:

* 1_basic_test/
	Basic test of relaxation of a population of cells.

* 2_avascular_tumour/
	Avascular tumour model, results in §3.3 in [3].
  * old_examples/
  Earlier models from [5,6].

* 3_gradient_growth/
	Chemotaxis models (2D/3D), results in §3.4 in [3].

* 4_delta_notch/
	Delta-notch signalling in a growing population of cells.

* 6_NDR/
	Advanced Delta-notch signalling modeling in a growing population
	of cells. This example is used as the running model in [8]. Note:
	this is an earlier example not using the dlcm-solver
	directly. Refer to the README-file within this directory.

* 7_hes1/
  Hes1-Notch pathway models from [3,4].

* 9_cell_sorting/
  Cell sorting experiments. Results in §3.1 in [3].

* 10_wound_healing/
  Wound healing model and experiments. Results in [2]

* 11_long-range_patterning/
  Gierer-Meinhardt patterning models and experiments. Results in [1].

### References:
  [1] E. Blom, G. Menz, S. Engblom. "Stochastic activator-inhibitor models
  long-range cellular patterning from local kinetics and mechanochemical
  coupling". ArXiv Preprint (2026) \
  [2] E. Blom, Q. Peng, L. Pomfret, R. Mort, S. Engblom. "Towards
  Data-Driven Modeling of Cell Cycle and Wound Closure Processes".
  ArXiv Preprint (2026) \
  [3] E. Blom, S. Engblom. "DLCM: a versatile multi-level solver for
  heterogeneous multicellular systems". ArXiv Preprint (2025) \
  [4] Menz, G., Engblom, S. Modelling Population-Level Hes1 Dynamics:
  Insights from a Multi-framework Approach. Bull Math Biol. 87 (2025) \
  [5] E. Blom, S. Engblom, and G. Menz: "Modeling the hallmarks of
  avascular tumors", ENUMATH23 proceedings (2025) \
  [6] E. Blom, S. Engblom: "Morphological stability for in silico models
  of avascular tumors", Bull. Math. Biol. 86 (2024) \
  [7] S. Engblom: "Stochastic simulation of pattern formation in
  growing tissue: a multilevel approach", Bull. Math. Biol. 81 (2019) \
  [8]  S. Engblom, D. B. Wilson, and R. E. Baker: "Scalable
  population-level modeling of biological cells incorporating
  mechanics and kinetics in continuous time", Roy. Soc. Open
  Sci. 5(8) (2018). \
