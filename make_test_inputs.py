#!/usr/bin/env python3
"""0324: start moment (MAGNETIZATION) on atoms whose valence levels are all filled or empty. The current CP2K master aborts with
"Magnetization value cannot be imposed for this atom type" when every valence level of the atom is filled or empty.
Set fixed before the runs: every case below, run with the current master 4b1c2b1 and with the change.
  abort today:  start moment on Pd (4d10, q18 and q10), Zn (3d10 4s2), Cd (4d10 5s2), Mg (2s2 2p6 3s2), Ca (3s2 3p6 4s2),
                both signs, in Pd2MnSn, FePd, and the bulk metals
  control:      the same systems without a start moment on that atom, and bcc Fe; energies must be identical
Writes <out>/<case>/<binary>/run.inp and <out>/list_<binary> (dir MPI OMP runtime limit)."""
import os, sys

OUT = "/scratch/hpc-prf-metdyn/eprop2d1_Jan/54_Claude/cp2k_magnetic_scf/0324_closed_shell_moment"
BINARIES = ["master4b1", "cs1"]
TEMPLATE = """&GLOBAL
  PROJECT run
  RUN_TYPE ENERGY
  PRINT_LEVEL MEDIUM
&END GLOBAL
&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH
    POTENTIAL_FILE_NAME POTENTIAL_UZH
    UKS
    &KPOINTS
      SCHEME MONKHORST-PACK {kp}
    &END KPOINTS
    &MGRID
      CUTOFF 600
      REL_CUTOFF 60
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-14
    &END QS
    &SCF
      EPS_SCF 1.0E-7
      SCF_GUESS ATOMIC
      MAX_SCF 300
      ADDED_MOS 20
      &DIAGONALIZATION
        ALGORITHM STANDARD
      &END DIAGONALIZATION
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBUFFER 32
      &END MIXING
      &SMEAR
        METHOD FERMI_DIRAC
        ELECTRONIC_TEMPERATURE [K] 1000
      &END SMEAR
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
    &PRINT
      &MULLIKEN
      &END MULLIKEN
    &END PRINT
  &END DFT
  &SUBSYS
    &CELL
{cell}
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
"""
Q = {"Mn": 15, "Sn": 4, "Pd": 18, "Fe": 16, "Zn": 12, "Cd": 12, "Mg": 10, "Ca": 10}


def kind(el, mag, q=None, basis=None):
    q = q or Q[el]
    basis = basis or f"TZV2P-MOLOPT-PBE-GTH-q{q}"
    return (f"    &KIND {el}\n      ELEMENT {el}\n      BASIS_SET {basis}\n"
            f"      POTENTIAL GTH-PBE-q{q}\n      MAGNETIZATION {mag}\n    &END KIND")


def fcc(a):
    h = a / 2
    return f"      A 0.0 {h} {h}\n      B {h} 0.0 {h}\n      C {h} {h} 0.0"


def hcp(a, c):
    return f"      A {a} 0.0 0.0\n      B {-a / 2} {a * 3 ** 0.5 / 2} 0.0\n      C 0.0 0.0 {c}"


def hcp_coord(el, a, c):
    return (f"      {el} {a / 2} {a * 3 ** 0.5 / 6} {c / 4}\n"
            f"      {el} {0.0} {a * 3 ** 0.5 / 3} {3 * c / 4}")


heusler = ("      A 0.0 3.19 3.19\n      B 3.19 0.0 3.19\n      C 3.19 3.19 0.0",
           "      Mn 0.0 0.0 0.0\n      Sn 3.19 3.19 3.19\n      Pd 1.595 1.595 1.595\n      Pd 4.785 4.785 4.785")
afe, cfe = 2.722, 3.72
fepd = (f"      A {afe} 0.0 0.0\n      B 0.0 {afe} 0.0\n      C 0.0 0.0 {cfe}",
        f"      Fe 0.0 0.0 0.0\n      Pd {afe / 2} {afe / 2} {cfe / 2}")
CASES = {  # name: (cell, coord, kinds, k-mesh)
    "Pd2MnSn_Pd0.1": (*heusler, [kind("Mn", 4.0), kind("Sn", 0.0), kind("Pd", 0.1)], "10 10 10"),
    "Pd2MnSn_Pd-0.1": (*heusler, [kind("Mn", 4.0), kind("Sn", 0.0), kind("Pd", -0.1)], "10 10 10"),
    "Pd2MnSn_Pd0": (*heusler, [kind("Mn", 4.0), kind("Sn", 0.0), kind("Pd", 0.0)], "10 10 10"),
    "FePd_Pd0.3": (*fepd, [kind("Fe", 3.0), kind("Pd", 0.3)], "10 10 8"),
    "FePd_Pd-0.3": (*fepd, [kind("Fe", 3.0), kind("Pd", -0.3)], "10 10 8"),
    "FePd_Pd0": (*fepd, [kind("Fe", 3.0), kind("Pd", 0.0)], "10 10 8"),
    "Pd_fcc_q18_0.5": (fcc(3.89), "      Pd 0.0 0.0 0.0", [kind("Pd", 0.5)], "12 12 12"),
    # Pd q10 (4d10, 5s empty): the only basis for GTH-PBE-q10 is qvSZP in BASIS_TB_UZH, the potential is in GTH_POTENTIALS
    "Pd_fcc_q10_0.5": (fcc(3.89), "      Pd 0.0 0.0 0.0", [kind("Pd", 0.5, 10, "qvSZP-GTH-q10")], "12 12 12"),
    "Pd_fcc_q18_0": (fcc(3.89), "      Pd 0.0 0.0 0.0", [kind("Pd", 0.0)], "12 12 12"),
    "Zn_hcp_0.5": (hcp(2.665, 4.947), hcp_coord("Zn", 2.665, 4.947), [kind("Zn", 0.5)], "12 12 7"),
    "Cd_hcp_0.5": (hcp(2.98, 5.62), hcp_coord("Cd", 2.98, 5.62), [kind("Cd", 0.5)], "12 12 7"),
    "Mg_hcp_0.3": (hcp(3.21, 5.21), hcp_coord("Mg", 3.21, 5.21), [kind("Mg", 0.3)], "10 10 6"),
    "Ca_fcc_0.3": (fcc(5.58), "      Ca 0.0 0.0 0.0", [kind("Ca", 0.3)], "8 8 8"),
    "Fe_bcc_2.5": ("      A -1.415 1.415 1.415\n      B 1.415 -1.415 1.415\n      C 1.415 1.415 -1.415",
                   "      Fe 0.0 0.0 0.0", [kind("Fe", 2.5)], "12 12 12"),
}

if __name__ == "__main__":
    for b in BINARIES:
        lines = []
        for name, (cell, coord, kinds, kp) in CASES.items():
            d = f"{OUT}/{name}/{b}"
            os.makedirs(d, exist_ok=True)
            text = TEMPLATE.format(kp=kp, cell=cell, coord=coord, kinds="\n".join(kinds))
            if "qvSZP" in text:
                text = text.replace("BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH", "BASIS_SET_FILE_NAME BASIS_TB_UZH")
                text = text.replace("POTENTIAL_FILE_NAME POTENTIAL_UZH", "POTENTIAL_FILE_NAME GTH_POTENTIALS")
            open(f"{d}/run.inp", "w").write(text)
            lines.append(f"{d} 8 4 {b} 60m")
        open(f"{OUT}/list_{b}", "w").write("\n".join(lines) + "\n")
    print(len(CASES), "cases x", len(BINARIES), "binaries")
