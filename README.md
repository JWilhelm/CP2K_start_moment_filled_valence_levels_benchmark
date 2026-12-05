# CP2K: start moment on atoms whose valence orbitals are all filled or empty

Benchmark for the CP2K pull request "Atomic guess: start moment on atoms whose valence orbitals are all filled or empty (e.g. Pd) instead of an abort".

## Issue

CP2K builds the start density of the self-consistent field (SCF) cycle from atomic densities (`SCF_GUESS ATOMIC`). The keyword `&KIND%MAGNETIZATION` gives an atom a start moment m (number of majority-spin electrons minus number of minority-spin electrons). `init_atom_electronic_state` in `src/qs_kind_types.F` puts this moment only onto a partly filled valence level. When every valence level of the atom is completely filled or empty, CP2K aborts with the message

"Magnetization value cannot be imposed for this atom type"

Atoms for which this happens: Pd with the pseudopotential GTH-PBE-q18 (4s² 4p⁶ 4d¹⁰, 5s empty) or GTH-PBE-q10 (4d¹⁰), Zn (3d¹⁰ 4s²), Cd (4d¹⁰ 5s²), Mg with GTH-PBE-q10 (2s² 2p⁶ 3s²), Ca with GTH-PBE-q10 (3s² 3p⁶ 4s²). GTH stands for the Goedecker-Teter-Hutter pseudopotentials, PBE for the Perdew-Burke-Ernzerhof functional, and q is the number of valence electrons of the pseudopotential. A user who sets a small start moment on Pd in the Heusler compound Pd₂MnSn gets this abort.

## Change

|m|/2 electrons of the minority spin are taken from the outermost completely filled valence level and put into the majority spin of the next empty level. With the principal quantum number n, the next empty level is np after ns (Zn 4s → 4p, Cd 5s → 5p, Mg 3s → 3p, Ca 4s → 4p) and (n+1)s after 1s, np or nd (Pd 4d → 5s). The number of electrons stays the same and the start moment of the guess is exactly m. A negative m swaps the two spins. One of the two levels is always an s level, which takes one electron per spin, so the rule works for |m| ≤ 2.

Atomic guess printed in the outputs of this repository ("Guess for atomic kind"), occupations of the two levels involved:

| case | start moment m | electrons moved | majority spin | minority spin |
|---|---|---|---|---|
| `Pd2MnSn_Pd0.1` | Pd 0.1 | 4d → 5s | 4d 5.00, 5s 0.05 | 4d 4.95, 5s 0.00 |
| `FePd_Pd-0.3` | Pd -0.3 | 4d → 5s | 4d 5.00, 5s 0.15 (spin beta) | 4d 4.85, 5s 0.00 (spin alpha) |
| `Pd_fcc_q18_0.5`, `Pd_fcc_q10_0.5` | Pd 0.5 | 4d → 5s | 4d 5.00, 5s 0.25 | 4d 4.75, 5s 0.00 |
| `Zn_hcp_0.5` | Zn 0.5 | 4s → 4p | 4s 1.00, 4p 0.25 | 4s 0.75, 4p 0.00 |
| `Cd_hcp_0.5` | Cd 0.5 | 5s → 5p | 5s 1.00, 5p 0.25 | 5s 0.75, 5p 0.00 |
| `Mg_hcp_0.3` | Mg 0.3 | 3s → 3p | 3s 1.00, 3p 0.15 | 3s 0.85, 3p 0.00 |
| `Ca_fcc_0.3` | Ca 0.3 | 4s → 4p | 4s 1.00, 4p 0.15 | 4s 0.85, 4p 0.00 |

Not changed: atoms with a partly filled valence level get exactly the same guess as before. The abort with the same message stays for |m| > 2, and when the atom has a partly filled level that cannot take the moment.

The second changed file is `src/atom_kind_orbitals.F`: the atom calculation of the guess now also fills a level that has no electrons in the neutral atom but gets electrons from the start moment. This also changes inputs with the section `&KIND%BS`: electrons that `&BS` puts into such a level were dropped from the guess before and are in the guess now. Example: Pd with GTH-PBE-q18 and `&BS` with `&ALPHA NEL 1 L 0 N 5` and `&BETA NEL -1 L 2 N 4` had 17.5 electrons in the guess before and has 18 now. None of the 31 kinds with `&BS` in the CP2K regtests puts electrons into such a level.

New abort: the level that gets the electrons needs a function in the orbital basis set. When the basis set has none, CP2K now aborts with the message

"Atomic guess of kind Pd: the orbital basis set has no function for the 5s level, into which MAGNETIZATION or &BS puts electrons. Use a larger basis set."

Before, the electrons were dropped without a message. The two inputs in `basis_check/` show this: the Pd₂ molecule with `MAGNETIZATION 1.0` and the basis set SZV-MOLOPT-SR-GTH-q18 (no function for 5s), and the Mg atom with `MAGNETIZATION 0.3` and the basis set SZV-MOLOPT-SR-GTH-q10 (no function for 3p). Without the abort, the density matrix of the guess of Pd₂ had 18.001 majority-spin electrons instead of the 19.002 with the basis set DZVP-MOLOPT-SR-GTH-q18, and the one of Mg 5.018 instead of 5.165. With the DZVP basis sets the guess is the same as before the abort was added.

The whole change is in `start_moment_filled_valence_levels.diff`.

## Setup

All runs: PBE, GTH pseudopotentials, TZV2P-MOLOPT-PBE-GTH basis sets from the file `BASIS_MOLOPT_UZH` (exception: Pd with GTH-PBE-q10, see below), plane-wave cutoff 600 Ry (`REL_CUTOFF 60`), Monkhorst-Pack k-points (`10x10x10` for Pd₂MnSn, `10x10x8` for FePd, `12x12x12` for fcc Pd and bcc Fe, `12x12x7` for hcp Zn and Cd, `10x10x6` for hcp Mg, `8x8x8` for fcc Ca), Fermi-Dirac smearing at 1000 K, diagonalisation with Broyden mixing (`ALPHA 0.2`, `BETA 0.5`), `EPS_SCF 1.0E-7`, `EPS_DEFAULT 1.0E-14`, `MAX_SCF 300`. Each run used 8 MPI (Message Passing Interface) ranks with 4 OpenMP threads each on the cluster Noctua 2 in Paderborn.

Two binaries are compared: the current CP2K master 4b1c2b1e14 (folders `current_master`) and the same commit plus the change (folders `with_change`).

Test set: 14 cases, all written by `make_test_inputs.py` and fixed before the runs. No case was added or removed after the runs.

- 10 cases with a start moment on an atom whose valence levels are all filled or empty: Pd₂MnSn with Pd +0.1 and -0.1 (Mn 4.0), FePd in the L1₀ structure with Pd +0.3 and -0.3 (Fe 3.0), fcc Pd with 0.5 (GTH-PBE-q18 and GTH-PBE-q10), hcp Zn 0.5, hcp Cd 0.5, hcp Mg 0.3, fcc Ca 0.3. The elements were chosen as the common ones with only filled or empty valence levels in their GTH pseudopotentials; Pd₂MnSn and FePd are magnetic compounds in which a user would set a start moment on Pd.
- 4 controls without such a start moment, which must give the same result with both binaries: Pd₂MnSn, FePd and fcc Pd with Pd 0.0, and bcc Fe with 2.5 (partly filled 3d level, the code for it is unchanged).

Input error in the first run of `Pd_fcc_q10_0.5`: the input asked for the basis set TZV2P-MOLOPT-PBE-GTH-q10 for Pd, which does not exist. The case was rerun with both binaries with the basis set qvSZP-GTH-q10 from the file `BASIS_TB_UZH` and the pseudopotential GTH-PBE-q10 from the file `GTH_POTENTIALS`; this is the only basis set available for the Pd pseudopotential with 10 valence electrons. The repository contains the corrected input and the outputs of the rerun. `Pd_fcc_q10_0.5/current_master/run.out` is one run (one "PROGRAM STARTED AT" line, started 17:30:13): the abort message appears twice in it because another MPI rank wrote the abort box to the top of the same file and overwrote its first lines.

The outputs in the folders `with_change` come from the final code of the pull request (binary `cs3`). The build of the previous version of the pull request (binary `cs2`), which searched for the empty level in a longer way and had no abort for a missing basis function, gave the same atomic guess in all 14 cases (identical "Guess for atomic kind" blocks) and energies within 1e-10 Ha.

## Results

The current CP2K master 4b1c2b1e14 aborts in 10 of 10 cases with a start moment on an atom whose valence levels are all filled or empty. With the change, 10 of 10 converge (14 to 25 SCF steps). The 4 controls converge with both binaries in the same number of SCF steps, with energies that agree within 1.4·10⁻¹⁰ Ha.

Table of all test cases (`table.md`, written by `scripts/make_table.py`). Energies are in Hartree (Ha) as printed in the output. "Start moments" are the values of `&KIND%MAGNETIZATION` in the input. "Total moment" is the difference of the numbers of majority-spin and minority-spin electrons in the cell from the Mulliken population analysis at the end of the run with the change. "abort" stands for the message "Magnetization value cannot be imposed for this atom type".

| case | start moments | current CP2K master: outcome | SCF steps | energy [Ha] | with the change: outcome | SCF steps | energy [Ha] | total moment |
|---|---|---|---|---|---|---|---|---|
| `Ca_fcc_0.3` | Ca 0.3 | abort |  |  | converged | 17 | -36.739387430177757 | -0.000000 |
| `Cd_hcp_0.5` | Cd 0.5 | abort |  |  | converged | 16 | -92.138078051037326 | 0.000000 |
| `FePd_Pd-0.3` | Fe 3.0, Pd -0.3 | abort |  |  | converged | 24 | -250.255762666380406 | 3.372243 |
| `FePd_Pd0` (control) | Fe 3.0, Pd 0.0 | converged | 24 | -250.255762432695150 | converged | 24 | -250.255762432694951 | 3.372243 |
| `FePd_Pd0.3` | Fe 3.0, Pd 0.3 | abort |  |  | converged | 25 | -250.255762538071849 | 3.372243 |
| `Fe_bcc_2.5` (control) | Fe 2.5 | converged | 17 | -123.569640921648713 | converged | 17 | -123.569640921515614 | 0.000000 |
| `Mg_hcp_0.3` | Mg 0.3 | abort |  |  | converged | 14 | -126.659692859256808 | -0.000000 |
| `Pd2MnSn_Pd-0.1` | Mn 4.0, Sn 0.0, Pd -0.1 | abort |  |  | converged | 23 | -360.369627456429328 | 4.213825 |
| `Pd2MnSn_Pd0` (control) | Mn 4.0, Sn 0.0, Pd 0.0 | converged | 23 | -360.369627672676700 | converged | 23 | -360.369627672677041 | 4.213825 |
| `Pd2MnSn_Pd0.1` | Mn 4.0, Sn 0.0, Pd 0.1 | abort |  |  | converged | 23 | -360.369628365791414 | 4.213825 |
| `Pd_fcc_q10_0.5` | Pd 0.5 | abort |  |  | converged | 22 | -28.813517467102077 | 0.000000 |
| `Pd_fcc_q18_0` (control) | Pd 0.0 | converged | 12 | -126.655560578842909 | converged | 12 | -126.655560578889322 | -0.000000 |
| `Pd_fcc_q18_0.5` | Pd 0.5 | abort |  |  | converged | 20 | -126.655560643571420 | -0.000000 |
| `Zn_hcp_0.5` | Zn 0.5 | abort |  |  | converged | 15 | -121.134602915778430 | 0.000000 |

Final state with the start moment compared with the control without it: for the 5 cases that have such a control (Pd₂MnSn with Pd +0.1 and -0.1, FePd with Pd +0.3 and -0.3, fcc Pd with GTH-PBE-q18), the energy agrees with the control within 7·10⁻⁷ Ha and the total moment is the same (4.213825 for Pd₂MnSn, 3.372243 for FePd, 0 for fcc Pd). The set contains no run without start moment for fcc Pd with GTH-PBE-q10, Zn, Cd, Mg and Ca; these 5 cases converge to a total moment of 0.

bcc Fe ends with a total moment of 0 with both binaries. This comes from the atomic guess with the default `MULTIPLICITY 1`, which rescales both spins to the same number of electrons; the change does not touch this.

## Regtest

The pull request adds the regtest `tests/QS/regtest-bs/Pd2Zn_start_moment.inp`: Pd₂Zn molecule with `MULTIPLICITY 1`, `MAGNETIZATION 1.0` on the first Pd atom, `MAGNETIZATION -1.0` on the second Pd atom and `MAGNETIZATION 1.0` on Zn, basis sets DZVP-MOLOPT-SR-GTH-q18 (Pd) and DZVP-MOLOPT-SR-GTH-q12 (Zn), cutoff 200 Ry. It covers both signs of the start moment and both cases of the rule (4d → 5s for Pd, 4s → 4p for Zn). The SCF stops after 3 steps (`MAX_SCF 3`, `IGNORE_CONVERGENCE_FAILURE`), so the result still depends on the atomic guess. The test checks the total energy (-314.904844422228734 Ha) and the Mulliken spin moments of atom 1 (0.091883) and atom 2 (-0.213722) with the two new matchers `Mulliken_spin_moment_atom_1` and `Mulliken_spin_moment_atom_2` in `tests/matchers.toml`. The current CP2K master 4b1c2b1e14 aborts with the message "Magnetization value cannot be imposed for this atom type". Input and both outputs are in `regtest/`.

## Files

- `<case>/current_master/` and `<case>/with_change/`: `run.inp` and `run.out` of each of the 14 cases with the two binaries.
- `regtest/`: `Pd2Zn_start_moment.inp`, `current_master/Pd2Zn_start_moment.out` (abort), `with_change/Pd2Zn_start_moment.out`.
- `basis_check/Pd2_SZV/` and `basis_check/Mg_SZV/`: `run.inp`, `run.out` (with the change, ends with the new abort) and `without_abort.out` (previous version of the pull request, binary `cs2`, without the abort; its lines "Re-scaling the density matrix" show the majority-spin Trace(P) 18.001 for Pd₂ and 5.018 for Mg).
- `start_moment_filled_valence_levels.diff`: the change of the pull request against the current CP2K master 4b1c2b1e14.
- `make_test_inputs.py`: writes the 14 inputs. The output path in it is the one of the cluster and has to be adapted; its two binary names correspond to the folders `current_master` and `with_change`.
- `table.md`: table of all test cases, written by `python3 scripts/make_table.py`.

## How to reproduce

Build CP2K at commit 4b1c2b1e14 once unchanged and once with `git apply start_moment_filled_valence_levels.diff`, then run each `run.inp` with both binaries (8 MPI ranks, 4 OpenMP threads).
