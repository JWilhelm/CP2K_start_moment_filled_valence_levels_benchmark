#!/usr/bin/env python3
"""Table of all test cases (table.md): for each case the result of the current CP2K master and of the change."""
import glob, os, re

ABORT = "Magnetization value cannot be imposed for this atom type"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def result(out):
    text = open(out).read()
    if ABORT in text:
        return "abort: " + ABORT, "", "", ""
    if "ABORT" in text:
        return "other abort", "", "", ""
    steps = re.search(r"SCF run converged in\s+(\d+) steps", text)
    energy = re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(\S+)", text)
    spin = [line.split()[-1] for line in text.splitlines() if "# Total charge and spin" in line]
    return ("converged" if steps else "not converged", steps.group(1) if steps else "",
            energy[-1] if energy else "", spin[-1] if spin else "")


def start_moments(inp):
    text = open(inp).read()
    kinds = re.findall(r"&KIND (\w+).*?MAGNETIZATION\s+(\S+).*?&END KIND", text, flags=re.S)
    return ", ".join(f"{el} {m}" for el, m in kinds)


rows = []
for case in sorted(d for d in os.listdir(ROOT) if os.path.isdir(f"{ROOT}/{d}/with_change") and d != "regtest"):
    rm = result(f"{ROOT}/{case}/current_master/run.out")
    rc = result(f"{ROOT}/{case}/with_change/run.out")
    rows.append(f"| {case} | {start_moments(f'{ROOT}/{case}/with_change/run.inp')} | {rm[0]} | {rm[1]} | {rm[2]} | "
                f"{rc[0]} | {rc[1]} | {rc[2]} | {rc[3]} |")
rm = result(f"{ROOT}/regtest/current_master/Pd2_start_moment.out")
rc = result(f"{ROOT}/regtest/with_change/Pd2_start_moment.out")
rows.append(f"| regtest Pd2_start_moment | {start_moments(f'{ROOT}/regtest/Pd2_start_moment.inp')} | {rm[0]} | {rm[1]} | "
            f"{rm[2]} | {rc[0]} | {rc[1]} | {rc[2]} | (MULTIPLICITY 3) |")
head = ("| case | start moments (MAGNETIZATION) | current master | SCF steps | energy [Ha] | with change | SCF steps | "
        "energy [Ha] | total moment (Mulliken) |\n|---|---|---|---|---|---|---|---|---|\n")
open(f"{ROOT}/table.md", "w").write(head + "\n".join(rows) + "\n")
print("\n".join(rows))
