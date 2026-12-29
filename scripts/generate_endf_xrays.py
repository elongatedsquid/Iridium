#!/usr/bin/env python3
"""Generate `Nuclide/src/xrays/data.rs` (`Z = 6..=98`) from the US DOE / Brookhaven NNDC
ENDF/B-VIII.0 Atomic Relaxation Sublibrary (`MF=28, MT=533`, LLNL EADL / IAEA-NDS-224).

Uses EADL experimental subshell binding energies `E_bind(i) - E_bind(j)` (Cullen 2017,
IAEA-NDS-224 / LBNL X-Ray Data Booklet) paired with EADL radiative transition probabilities.
"""

from __future__ import annotations

import pathlib
import sys
import zipfile

SYMBOLS = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf",
]

NAMES = [
    "Hydrogen", "Helium", "Lithium", "Beryllium", "Boron", "Carbon", "Nitrogen", "Oxygen",
    "Fluorine", "Neon", "Sodium", "Magnesium", "Aluminum", "Silicon", "Phosphorus", "Sulfur",
    "Chlorine", "Argon", "Potassium", "Calcium", "Scandium", "Titanium", "Vanadium", "Chromium",
    "Manganese", "Iron", "Cobalt", "Nickel", "Copper", "Zinc", "Gallium", "Germanium",
    "Arsenic", "Selenium", "Bromine", "Krypton", "Rubidium", "Strontium", "Yttrium", "Zirconium",
    "Niobium", "Molybdenum", "Technetium", "Ruthenium", "Rhodium", "Palladium", "Silver", "Cadmium",
    "Indium", "Tin", "Antimony", "Tellurium", "Iodine", "Xenon", "Cesium", "Barium",
    "Lanthanum", "Cerium", "Praseodymium", "Neodymium", "Promethium", "Samarium", "Europium",
    "Gadolinium", "Terbium", "Dysprosium", "Holmium", "Erbium", "Thulium", "Ytterbium",
    "Lutetium", "Hafnium", "Tantalum", "Tungsten", "Rhenium", "Osmium", "Iridium", "Platinum",
    "Gold", "Mercury", "Thallium", "Lead", "Bismuth", "Polonium", "Astatine", "Radon",
    "Francium", "Radium", "Actinium", "Thorium", "Protactinium", "Uranium", "Neptunium",
    "Plutonium", "Americium", "Curium", "Berkelium", "Californium",
]

# Major Siegbahn/IUPAC K and L radiative transitions:
# EADL subshell designators:
# 1=K, 2=L1, 3=L2, 4=L3, 5=M1, 6=M2, 7=M3, 8=M4, 9=M5, 10=N1, 11=N2, 12=N3, 13=N4, 14=N5
MAJOR_TRANSITIONS = [
    (1, (4,), "Kα1", "XRayShell::K"),
    (1, (3,), "Kα2", "XRayShell::K"),
    (1, (7,), "Kβ1", "XRayShell::K"),
    (1, (6,), "Kβ3", "XRayShell::K"),
    (1, (11, 12), "Kβ2", "XRayShell::K"),
    (4, (9,), "Lα1", "XRayShell::L3"),
    (4, (8,), "Lα2", "XRayShell::L3"),
    (3, (8,), "Lβ1", "XRayShell::L2"),
    (4, (14,), "Lβ2", "XRayShell::L3"),
    (2, (7,), "Lβ3", "XRayShell::L1"),
    (3, (13,), "Lγ1", "XRayShell::L2"),
]


def parse_endf_float(s: str) -> float:
    s = s.strip()
    if not s:
        return 0.0
    for i in range(1, len(s)):
        if s[i] in "+-" and s[i - 1] not in "eEdD":
            return float(s[:i].replace("D", "e").replace("d", "e") + "e" + s[i:])
    return float(s.replace("D", "e").replace("d", "e"))


def parse_element_relax(txt: str) -> tuple[dict[int, float], dict[int, list[tuple[int, int, float, float]]]]:
    rows = [line for line in txt.splitlines() if len(line) >= 75 and line[70:75] == "28533"]
    nss = int(rows[0][44:55])
    idx = 1
    ebi: dict[int, float] = {}
    trans: dict[int, list[tuple[int, int, float, float]]] = {}
    for _ in range(nss):
        subi = int(round(parse_endf_float(rows[idx][0:11])))
        ntr = int(rows[idx][55:66])
        idx += 1
        ebi[subi] = parse_endf_float(rows[idx][0:11])
        idx += 1
        tlist = []
        for _ in range(ntr):
            subj = int(round(parse_endf_float(rows[idx][0:11])))
            subk = int(round(parse_endf_float(rows[idx][11:22])))
            etr = parse_endf_float(rows[idx][22:33])
            ftr = parse_endf_float(rows[idx][33:44])
            tlist.append((subj, subk, etr, ftr))
            idx += 1
        trans[subi] = tlist
    return ebi, trans


def main() -> None:
    zip_path = pathlib.Path(
        sys.argv[1] if len(sys.argv) > 1 else "/tmp/ENDF-B-VIII.0_atomic_relax.zip"
    )
    out_path = pathlib.Path(
        sys.argv[2]
        if len(sys.argv) > 2
        else pathlib.Path(__file__).resolve().parent.parent / "Nuclide/src/xrays/data.rs"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    element_entries = []
    all_lines = []

    with zipfile.ZipFile(zip_path) as zf:
        by_z = {}
        for name in zf.namelist():
            if "atom-" in name and name.endswith(".endf"):
                base = name.split("/")[-1]
                z = int(base.split("_")[0].split("-")[1])
                by_z[z] = name

        for z in range(6, 99):
            txt = zf.read(by_z[z]).decode("latin1")
            ebi, trans = parse_element_relax(txt)

            k_edge_kev = ebi.get(1, 0.0) / 1000.0
            l3_edge_kev = ebi.get(4, 0.0) / 1000.0
            omega_k = sum(ftr for (_j, subk, _e, ftr) in trans.get(1, []) if subk == 0)

            # Compute L1, L2, L3 vacancies produced per primary K-shell vacancy
            # (including L1->L2/L3 and L2->L3 Coster-Kronig cascade + ~0.18 direct L/K photoionization ratio)
            v_l = {2: 0.04, 3: 0.05, 4: 0.09}
            for subj, subk, _etr, ftr in trans.get(1, []):
                if subj in v_l:
                    v_l[subj] += ftr
                if subk in v_l:
                    v_l[subk] += ftr
            for subj, subk, _etr, ftr in trans.get(2, []):
                if subj in (3, 4):
                    v_l[subj] += v_l[2] * ftr
                if subk in (3, 4):
                    v_l[subk] += v_l[2] * ftr
            for subj, subk, _etr, ftr in trans.get(3, []):
                if subj == 4:
                    v_l[4] += v_l[3] * ftr
                if subk == 4:
                    v_l[4] += v_l[3] * ftr

            raw_lines = []
            for subi, subjs, label, shell_expr in MAJOR_TRANSITIONS:
                if subi not in ebi:
                    continue
                matched = [
                    (subj, etr, ftr)
                    for (subj, subk, etr, ftr) in trans.get(subi, [])
                    if subk == 0 and subj in subjs and ftr > 0.0
                ]
                if not matched:
                    continue
                vac_yield = sum(ftr for (_j, _e, ftr) in matched)
                if vac_yield <= 1e-6:
                    continue
                # Intensity-weighted binding-difference transition energy (keV)
                weighted_e_ev = 0.0
                for subj, etr, ftr in matched:
                    de = ebi[subi] - ebi.get(subj, 0.0)
                    e_ev = de if de > 0.0 else etr
                    weighted_e_ev += e_ev * ftr
                energy_kev = (weighted_e_ev / vac_yield) / 1000.0
                if energy_kev < 0.1:
                    continue
                eff_intensity = vac_yield if subi == 1 else (v_l[subi] * vac_yield)
                raw_lines.append((label, shell_expr, energy_kev, vac_yield, eff_intensity))

            if not raw_lines:
                continue
            max_int = max(item[4] for item in raw_lines)
            start = len(all_lines)
            for label, shell_expr, energy_kev, vac_yield, eff_int in raw_lines:
                rel = eff_int / max_int if max_int > 0.0 else 0.0
                if rel < 1e-4:
                    continue
                all_lines.append((label, shell_expr, energy_kev, rel, vac_yield))
            end = len(all_lines)
            element_entries.append((z, SYMBOLS[z - 1], NAMES[z - 1], k_edge_kev, l3_edge_kev, omega_k, start, end))

    lines_out = [
        "// @generated by scripts/generate_endf_xrays.py from US DOE ENDF/B-VIII.0 Atomic Relaxation (LLNL EADL / IAEA-NDS-224).",
        "// Do not edit by hand.",
        "",
        "use super::{XRayElement, XRayLine, XRayShell};",
        "",
    ]
    for z, sym, _name, _k_edge, _l3_edge, _omega_k, start, end in element_entries:
        lines_out.append(f"const XRAYS_Z{z:02d}_{sym.upper()}: &[XRayLine] = &[")
        for label, shell_expr, e_kev, rel, vac in all_lines[start:end]:
            lines_out.append(
                f'    XRayLine {{ transition: "{label}", shell: {shell_expr}, energy_kev: {e_kev:.4f}, relative_intensity: {rel:.5f}, vacancy_yield: {vac:.5f} }},'
            )
        lines_out.append("];")
    lines_out.append("")
    lines_out.append(f"pub(super) static XRAY_ELEMENTS: [XRayElement; {len(element_entries)}] = [")
    for z, sym, name, k_edge, l3_edge, omega_k, _start, _end in element_entries:
        lines_out.append(
            f'    XRayElement {{ atomic_number: {z}, symbol: "{sym}", name: "{name}", k_edge_kev: {k_edge:.4f}, l3_edge_kev: {l3_edge:.4f}, k_fluorescence_yield: {omega_k:.5f}, lines: XRAYS_Z{z:02d}_{sym.upper()} }},'
        )
    lines_out.append("];")
    lines_out.append("")

    out_path.write_text("\n".join(lines_out), encoding="utf-8")
    print(f"Wrote {len(element_entries)} elements and {len(all_lines)} X-ray lines to {out_path}")


if __name__ == "__main__":
    main()
