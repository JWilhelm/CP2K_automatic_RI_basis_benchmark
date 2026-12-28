# Automatic RI basis sets of CP2K: before and after a bug fix

G₀W₀<span>@</span>PBE energies of molecules with a d element, with the automatic RI basis set (`AUTO_BASIS RI_AUX SMALL`, `LARGE`, `HUGE`) of the current CP2K master (commit ba79e2b) and with the pull request (`pull_request.patch`), and with reference RI basis sets.

![Figure](pseudopotentials_and_all_electrons.png)

Horizontal axis: number of RI functions divided by the number of orbital basis functions; the points of each line are `SMALL`, `LARGE` and `HUGE` from left to right (all electrons: `SMALL` and `HUGE`). Error: absolute difference to the same calculation with the reference RI basis set, averaged over all calculated levels above −30 eV (PBE energy), including the five lowest empty levels.

- (a) **GTH pseudopotentials**, reference def2-QZVPP-RI. Folders `<molecule>/before_*` (current CP2K master), `final_*` (pull request).
- (b) **All electrons** (GAPW), folder `all_electron/`: CCl₄ and SO₂ with aug-TZVP-MOLOPT-ae, TiCl₄ and Ga(CH₃)₃ with def2-TZVP. The reference is a large RI basis set of single Gaussians (`reference/`). In the current CP2K master, `HUGE` stops with a segmentation fault for TiCl₄ and Ga(CH₃)₃.
- (c) Run time of the whole G₀W₀ calculation with GTH pseudopotentials on one node (128 cores, 32 MPI ranks, 4 threads).

The folders `after_*` contain only the first correction (normalization factors of the primitive Gaussians). The pull request also corrects the two tables of the method and no longer stops the series of exponents one exponent too early (`final_*`).

`periodic_RI_Hartree_Fock_metric/`: four periodic H₂O with RI Hartree-Fock and a truncated Coulomb RI metric. With 1.5 Å the SCF energy runs away for `HUGE` in the current CP2K master and for `SMALL` with the pull request; with 2.5 Å it converges close to exact exchange.

## Test set

Six molecules, chosen before the runs: Ga(CH₃)₃, TiCl₄, Zn(CH₃)₂, Ni(CO)₄, ferrocene Fe(C₅H₅)₂ and Cu(acac)₂. Geometries: PBE with DZVP-MOLOPT-SR-GTH (`geo/`). Orbital basis set: aug-TZVP-MOLOPT-GTH tier 2; Zn with 20, Ga with 13 electrons. 

## Nearly linearly dependent RI functions

With larger radii in the automatic RI basis set alone (folders `after_*`), three of the 18 calculations stop: `HUGE` for ferrocene, `LARGE` and `HUGE` for Cu(acac)₂, and also `LARGE` for anthracene. The orbital basis set contains diffuse functions, the RI functions of neighboring atoms become nearly linearly dependent, and the Cholesky decomposition of the Coulomb matrix *V*_PQ fails. The pull request therefore multiplies the diagonal of *V*_PQ by 1 + 10⁻⁹. **With this factor all 18 calculations and anthracene finish** (`regularization/factor_1e-9`).

- `regularization/levels_difference.txt`: mean and largest difference of the levels to def2-QZVPP-RI and to the same calculation without the factor (`plain`).
- `regularization/lowest_eigenvalues.txt`: lowest eigenvalue of *V*_PQ, scaled to a diagonal of 1, for 1, 2 and 4 stacked molecules, and whether the Cholesky decomposition works with several factors (integrals from PySCF, script `stack.py`). 10⁻¹⁰ is just enough for 19232 functions, therefore 10⁻⁹.
- `regularization/finite_differences_H2O`: RI-MP2 forces and stress against finite differences for the factors 0, 10⁻⁹ and 10⁻⁶, with and without a separate RI metric. The yz component of the stress differs by 10⁻⁴ a.u. (10⁻³ a.u. with the overlap metric) for all factors, also without it.
- `regularization/H2O_CH_CH3_scan_of_the_factor`: regtests with several factors. RI-MP2 with only the long-range Coulomb potential still stops for H₂O without `DO_SVD`, with and without the factor (`noSVD_lr_*`).

These runs were made with a test version of CP2K that reads the factor from the environment variable `MU_TEST`; in the pull request it is fixed to 10⁻⁹.

The same six molecules with the orbital basis set TZV2P-MOLOPT-PBE-GTH (no diffuse functions, Zn with 12 electrons) are in `TZV2P-MOLOPT-PBE-GTH/`, the errors in `levels_TZV2P.txt`: after the fix no calculation stops there. Before the fix `HUGE` stops with a segmentation fault (`err`), because the tables of `init_orbital_pointers` end at a smaller angular momentum than the RI basis set.

## Folders

- `<molecule>/before_*`, `after_*`: automatic RI basis set before and after the fix. `def2/`: def2-QZVPP-RI (from the Basis Set Exchange, `BASIS_def2_QZVPP_RI`). `single/`: a very large RI basis set of single Gaussians (`BASIS_RI_SINGLE_GAUSSIANS`), a check of the reference: for TiCl₄ and Zn(CH₃)₂ it agrees with def2-QZVPP-RI within 3 meV. For Ga(CH₃)₃ this run stops because the functions are nearly linearly dependent; it was not made for the other molecules.
- `scf/`: SCF from which all runs of a molecule start. `timing/`: run times of the four small molecules on one node without the factor, e.g. `HUGE` for Ni(CO)₄: 36 s before, 93 s after. The numbers 1 to 4 at the end of the folder names count the repetitions.
- `levels.txt`: table of all levels, sizes of the RI basis sets, run times and memory. The times of ferrocene and Cu(acac)₂ were measured on a node of their own (32 MPI ranks, 4 threads) and can be compared; those of the other four molecules were measured on shared nodes and cannot be compared, use `timing/`.
- `effective_exponents.txt`: effective exponents and size of the automatic RI basis sets of several elements before and after the fix, from `scripts/autoaux.py`, which repeats the formulas of `src/auto_basis.F`.
- `regtest_values.txt`: all regtests whose value changes, compared with the same test without RI (`exact`) or with the largest automatic RI basis set of the corrected code (`HUGE`). `better`: the new value is closer. Eight more tests have a new value and are not compared: the six tests in `regtest-rixs`, `H2_admm_kpsym` and `H2O-pbe0-stress-truncated`. In the two periodic Ne tests, the test without RI differs by 0.8 Ha from the old and the new value for other reasons.
- The new test `G0W0_CuH_PBE_auto_RI_AUX` uses `HUGE` and gives a gap of 3.9895 eV; before the fix it stops with a segmentation fault. With `SMALL` the gap is 3.8795 eV before and 3.9929 eV after the fix. The stress of `O2-ADMMP-RI_stress` varies by a relative 3·10⁻⁷ with the number of MPI ranks and threads after the fix (3·10⁻⁸ before), so its tolerance is 10⁻⁶.
- `scripts/`: inputs (`gen.py`), table (`table.py`) and figure (`figure.py`, runs in the working folder of the calculations).
