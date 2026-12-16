# UiO-66 / PFOA vs PFBA: data package for the manuscript

Status: xTB screening study plus a small DFT check. `data/dft_gas_phase/` holds gas-phase PBE-D3(BJ)/def2-SVP single points (PySCF 2.15.1, pyscf-dispersion 1.7.0) on five xTB structures, computed with the notebooks in `notebooks/`; `colab_partA/` and `colab_partB/` are the outputs of the Colab runs; they agree with the workstation run (top-level files in that folder) to better than 1e-8 hartree. Single points on xTB geometries, no optimisation, no solvent.

## Contents
- `data/all_samples_merged.csv` : all 160 relaxed complexes (ligand, mode, exchange energy in water `dE_aq` and gas `dE_gas`, Zr-O distances, tail-Zr distance and contact flag, Zr-Zr, origin).
- `data/table_*.csv`, `crosscheck_per_structure.csv` : the tables behind Table 1, Table 2, the cut-off sensitivity, convergence, free-anion charges, GFN1/IPEA1 cross-check.
- `data/results_*.md` : auto-generated result summaries (verify against the manuscript).
- `structures/` : 166 xyz files = 160 complexes + host_defect_H2O, water, and the four free anions (BA, PFBA, OA, PFOA).
- `figures/` : exchange-energy and tail-Zr distance figures.
- `notebooks/` : 1_pipeline, 2_stage2, 3_analysis_FINAL, 4_robustness (xTB, reproduce the data); UiO66_DFT_partA / partB (PySCF DFT single points, gas phase PBE-D3(BJ)/def2-SVP; fixed version that stores every result).

## Method in one line
GFN2-xTB (tblite via ASE) gas-phase geometries; ALPB water single points; ligand exchange [Zr6]*H2O + L- -> [Zr6]*L + H2O; dE = E(complex)+E(H2O)-E(host_H2O)-E(L-), negative = stronger binding. Conversion 23.0605 kcal/mol per eV.

## Before submission (not done)
Extend DFT (optimisation, water, more structures), compare node geometry with the UiO-66 crystal structure, record software versions from the Colab run, deposit data with a DOI.


## Added in v1.0
- `docs/`: manuscript (md, docx, pdf)
- `SUBMISSION_CHECKLIST.md`, `REFERENCE_VERIFICATION.md`
- `LICENSE`, `CITATION.cff`, `.zenodo.json`, `requirements.txt` (contain [PLACEHOLDERS] for author and URL)
