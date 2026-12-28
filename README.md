# Automatic RI basis sets of CP2K: before and after a bug fix

G₀W₀<span>@</span>PBE energies of molecules with a d element, with the automatic RI basis set (`AUTO_BASIS RI_AUX SMALL`, `LARGE`, `HUGE`) of the current CP2K master (commit ba79e2b) and with the pull request (`pull_request.patch`), and with reference RI basis sets.

![Figure](figure.png)

(a) Ga 3d levels of Ga(CH₃)₃. (b) Absolute difference to def2-QZVPP-RI, averaged over all calculated levels above −30 eV (PBE energy): all valence levels and the five lowest empty levels. (c) Run time on one node (128 cores, 32 MPI ranks, 4 threads), the slower of two runs.

## Test set

Six molecules, chosen before the runs: Ga(CH₃)₃, TiCl₄, Zn(CH₃)₂, Ni(CO)₄, ferrocene Fe(C₅H₅)₂ and Cu(acac)₂. Geometries: PBE with DZVP-MOLOPT-SR-GTH (`geo/`). Orbital basis set: aug-TZVP-MOLOPT-GTH tier 2; Zn with 20, Ga with 13 electrons. Results so far: 4 of 6 molecules. Ferrocene and Cu(acac)₂ are still being calculated and will be added here.

## Folders

- `<molecule>/before_*`, `after_*`: automatic RI basis set before and after the fix. `def2/`: def2-QZVPP-RI (from the Basis Set Exchange, `BASIS_def2_QZVPP_RI`). `single/`: a very large RI basis set of single Gaussians (`BASIS_RI_SINGLE_GAUSSIANS`), a check of the reference: for TiCl₄ and Zn(CH₃)₂ it agrees with def2-QZVPP-RI within 3 meV. For Ga(CH₃)₃ this run stops because the functions are nearly linearly dependent; it was not made for the other molecules.
- `scf/`: SCF from which all runs of a molecule start. `timing/`: the runs of panel (c).
- `levels.txt`: table of all levels, sizes of the RI basis sets, run times and memory. The times in this table were measured on shared nodes and cannot be compared; use `timing/`.
- `effective_exponents.txt`: effective exponents and size of the automatic RI basis sets of several elements before and after the fix, from `scripts/autoaux.py`, which repeats the formulas of `src/auto_basis.F`.
- `regtest_values.txt`: all regtests whose value changes, compared with the same test without RI (`exact`) or with the largest automatic RI basis set of the corrected code (`HUGE`). `better`: the new value is closer. Eight more tests have a new value and are not compared: the six tests in `regtest-rixs`, `H2_admm_kpsym` and `H2O-pbe0-stress-truncated`. In the two periodic Ne tests, the test without RI differs by 0.8 Ha from the old and the new value for other reasons.
- The new test `G0W0_CuH_PBE_auto_RI_AUX` gives a gap of 3.9929 eV after and 3.8795 eV before the fix. The stress of `O2-ADMMP-RI_stress` varies by a relative 3·10⁻⁷ with the number of MPI ranks and threads after the fix (3·10⁻⁸ before), so its tolerance is 10⁻⁶.
- `scripts/`: inputs (`gen.py`), table (`table.py`) and figure (`fig.py`).
