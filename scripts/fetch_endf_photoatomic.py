#!/usr/bin/env python3
"""Generate elemental photon mass-attenuation tables (Z = 1..=98) from ENDF/B-VIII.0.

Reads the US DOE / Brookhaven NNDC ENDF/B-VIII.0 photo-atomic sublibrary
(derived from LLNL EPDL97 / IAEA EPICS2017, D. E. Cullen, IAEA-NDS-225, 2018),
converts MF=23 cross sections (MT=502 coherent, MT=504 incoherent, MT=515+517
pair production, MT=522 total photoionization) from barns/atom to cm^2/g over
1 keV - 20,000 keV, preserves exact duplicate energy knots at K/L/M/N absorption
edges, and writes `Nuclide/src/photoatomic/data.rs`.

Data provenance & license:
  ENDF/B-VIII.0 Photo-Atomic Sublibrary (LLNL EPDL97 / IAEA-NDS-225, D. E. Cullen
  et al., National Nuclear Data Center, Brookhaven National Laboratory, 2018).
  Freely redistributable US DOE / IAEA evaluated nuclear data (no NIST SRD data).

Usage:
  python3 scripts/fetch_endf_photoatomic.py [--zip /path/to/ENDF-B-VIII.0_photoat.zip]
"""

from __future__ import annotations

import argparse
import bisect
import io
import math
import pathlib
import urllib.request
import zipfile

PHOTOAT_URL = "https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_photoat.zip"
AVOGADRO_PER_MOL = 6.022_140_76e23
NEUTRON_MASS_G_PER_MOL = 1.008_664_915_95
MIN_Z = 1
MAX_Z = 98
MIN_E_EV = 1_000.0
MAX_E_EV = 20_000_000.0

BASE_GRID_KEV = [
    1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0,
    10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0,
    100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 600.0, 800.0,
    1000.0, 1022.0, 1250.0, 1500.0, 2000.0, 2044.0, 3000.0, 4000.0,
    5000.0, 6000.0, 8000.0, 10000.0, 15000.0, 20000.0,
]


def parse_endf_float(raw: str) -> float:
    txt = raw.strip()
    if not txt:
        return 0.0
    for idx in range(1, len(txt)):
        if txt[idx] in "+-" and txt[idx - 1] not in "eEdD":
            return float(txt[:idx] + "e" + txt[idx:])
    return float(txt.replace("D", "e").replace("d", "e"))


def parse_mf23(text: str) -> tuple[float, dict[int, list[tuple[float, float]]]]:
    lines = text.splitlines()
    mts: dict[int, list[tuple[float, float]]] = {}
    awr: float | None = None
    idx = 0
    wanted = {502, 504, 515, 517, 522}
    while idx < len(lines):
        line = lines[idx]
        if len(line) >= 75:
            mf = int(line[70:72])
            mt = int(line[72:75])
            if mf == 23 and mt in wanted:
                if awr is None:
                    awr = parse_endf_float(line[11:22])
                idx += 1
                nr_regions = int(lines[idx][44:55])
                np_points = int(lines[idx][55:66])
                idx += 1 + (nr_regions * 2 + 5) // 6
                pts: list[tuple[float, float]] = []
                data_lines = (np_points * 2 + 5) // 6
                for _ in range(data_lines):
                    row = lines[idx]
                    for col in range(3):
                        es = row[col * 22 : col * 22 + 11]
                        xs = row[col * 22 + 11 : col * 22 + 22]
                        if es.strip() and xs.strip() and len(pts) < np_points:
                            pts.append((parse_endf_float(es), parse_endf_float(xs)))
                    idx += 1
                mts[mt] = pts
                continue
        idx += 1
    if awr is None:
        raise ValueError("Missing AWR in ENDF MF=23 file")
    return awr, mts


def eval_tab1(pts: list[tuple[float, float]], energy_ev: float, side: str = "right") -> float:
    """Evaluate ENDF TAB1 curve at `energy_ev` using log-log (or linear across 0) interpolation.

    `side='left'` selects the pre-edge branch at a duplicate-energy discontinuity;
    `side='right'` selects the post-edge branch.
    """
    if not pts:
        return 0.0
    energies = [p[0] for p in pts]
    if energy_ev < energies[0]:
        return 0.0
    if energy_ev > energies[-1]:
        return pts[-1][1]

    lo_idx = bisect.bisect_left(energies, energy_ev)
    hi_idx = bisect.bisect_right(energies, energy_ev)
    if lo_idx < hi_idx:
        # Exact knot match (possibly a duplicate edge knot)
        return pts[lo_idx][1] if side == "left" else pts[hi_idx - 1][1]

    i1 = lo_idx
    i0 = i1 - 1
    e0, y0 = pts[i0]
    e1, y1 = pts[i1]
    if e1 <= e0:
        return y1
    if y0 <= 0.0 or y1 <= 0.0:
        return y0 + (y1 - y0) * (energy_ev - e0) / (e1 - e0)
    frac = math.log(energy_ev / e0) / math.log(e1 / e0)
    return math.exp(math.log(y0) + frac * (math.log(y1) - math.log(y0)))


def build_element_rows(awr: float, mts: dict[int, list[tuple[float, float]]]) -> list[list[float]]:
    atomic_mass_g_mol = awr * NEUTRON_MASS_G_PER_MOL
    barns_to_cm2_per_g = 1.0e-24 * AVOGADRO_PER_MOL / atomic_mass_g_mol

    pe_pts = mts.get(522, [])
    inc_pts = mts.get(504, [])
    coh_pts = mts.get(502, [])
    pair_e_pts = mts.get(515, [])
    pair_n_pts = mts.get(517, [])

    # Collect duplicate absorption-edge knots inside (1 keV, 20 MeV)
    edge_energies_ev: list[float] = []
    for idx in range(1, len(pe_pts)):
        e_prev, y_prev = pe_pts[idx - 1]
        e_curr, y_curr = pe_pts[idx]
        if (
            MIN_E_EV < e_curr < MAX_E_EV
            and abs(e_curr - e_prev) <= 1.0e-7 * e_curr
            and y_curr > y_prev * 1.01
        ):
            if not edge_energies_ev or abs(e_curr - edge_energies_ev[-1]) > 1.0e-6 * e_curr:
                edge_energies_ev.append(e_curr)

    # Merge base grid (excluding base knots too close to an exact edge) with edge pairs
    knots: list[tuple[float, str]] = []
    for e_kev in BASE_GRID_KEV:
        e_ev = e_kev * 1_000.0
        if any(abs(e_ev - edge) <= 1.5e-4 * edge for edge in edge_energies_ev):
            continue
        knots.append((e_ev, "right"))
    for edge_ev in edge_energies_ev:
        knots.append((edge_ev, "left"))
        knots.append((edge_ev, "right"))

    knots.sort(key=lambda item: (item[0], 0 if item[1] == "left" else 1))

    rows: list[list[float]] = []
    for e_ev, side in knots:
        pe = eval_tab1(pe_pts, e_ev, side) * barns_to_cm2_per_g
        inc = eval_tab1(inc_pts, e_ev, side) * barns_to_cm2_per_g
        coh = eval_tab1(coh_pts, e_ev, side) * barns_to_cm2_per_g
        pair = (
            eval_tab1(pair_e_pts, e_ev, side) + eval_tab1(pair_n_pts, e_ev, side)
        ) * barns_to_cm2_per_g
        tot_wo_coh = pe + inc + pair
        tot = tot_wo_coh + coh
        rows.append([e_ev * 1.0e-3, tot, tot_wo_coh, pe, inc, coh, pair])
    return rows


def fmt_f32(val: float) -> str:
    if val == 0.0:
        return "0.0"
    s = f"{val:.5g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s


def generate_rust(all_rows: dict[int, list[list[float]]]) -> str:
    offsets = [0]
    flat_count = 0
    for z in range(MIN_Z, MAX_Z + 1):
        flat_count += len(all_rows[z])
        offsets.append(flat_count)

    out = io.StringIO()
    out.write(
        "//! Generated ENDF/B-VIII.0 elemental photon mass-attenuation tables (`Z = 1..=98`).\n"
        "//!\n"
        "//! Energy grid spans `1 keV..=20_000 keV` with duplicate knots preserved at\n"
        "//! K/L/M/N absorption edges. All attenuation values are in `cm^2/g`.\n"
        "//!\n"
        "//! Column order per row:\n"
        "//! `[energy_kev, total, total_without_coherent, photoelectric, incoherent, coherent, pair]`.\n"
        "//!\n"
        "//! Source: ENDF/B-VIII.0 Photo-Atomic Sublibrary (LLNL EPDL97 / IAEA-NDS-225,\n"
        "//! D. E. Cullen et al., Brookhaven National Laboratory NNDC, 2018), generated by\n"
        "//! `scripts/fetch_endf_photoatomic.py`.\n\n"
        "/// Minimum tabulated atomic number (`Z = 1`).\n"
        f"pub const MIN_Z: u8 = {MIN_Z};\n"
        "/// Maximum tabulated atomic number (`Z = 98`).\n"
        f"pub const MAX_Z: u8 = {MAX_Z};\n"
        "/// Minimum tabulated photon energy in keV.\n"
        "pub const MIN_ENERGY_KEV: f64 = 1.0_f64;\n"
        "/// Maximum tabulated photon energy in keV.\n"
        "pub const MAX_ENERGY_KEV: f64 = 20_000.0_f64;\n\n"
        "/// Half-open index ranges into [`PHOTOATOMIC_ROWS`] for each element `z` in `1..=98`.\n"
        "///\n"
        "/// Element `z` occupies `PHOTOATOMIC_ROWS[ELEMENT_OFFSETS[z - 1]..ELEMENT_OFFSETS[z]]`.\n"
        f"pub(crate) const ELEMENT_OFFSETS: [usize; {len(offsets)}] = [\n    "
    )
    out.write(", ".join(str(o) for o in offsets))
    out.write(",\n];\n\n")
    out.write(
        "/// Flattened ENDF/B-VIII.0 photo-atomic rows (`[energy_kev, total, total_wo_coh, pe, inc, coh, pair]`).\n"
        "#[expect(\n"
        "    clippy::unreadable_literal,\n"
        '    reason = "Generated ENDF/B-VIII.0 numeric literals match evaluated cross-section tables."\n'
        ")]\n"
        f"pub(crate) static PHOTOATOMIC_ROWS: [[f32; 7]; {flat_count}] = [\n"
    )
    for z in range(MIN_Z, MAX_Z + 1):
        out.write(f"    // Z = {z}\n")
        for row in all_rows[z]:
            vals = ", ".join(fmt_f32(v) for v in row)
            out.write(f"    [{vals}],\n")
    out.write("];\n")
    return out.getvalue()


def main() -> None:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    default_out = repo_root / "Nuclide/src/photoatomic/data.rs"

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=pathlib.Path, default=None, help="Local ENDF-B-VIII.0_photoat.zip")
    parser.add_argument("--output", type=pathlib.Path, default=default_out)
    args = parser.parse_args()

    if args.zip is not None and args.zip.is_file():
        raw_zip = args.zip.read_bytes()
    else:
        req = urllib.request.Request(PHOTOAT_URL, headers={"User-Agent": "Iridium-ENDF-Builder/1.0"})
        with urllib.request.urlopen(req, timeout=120) as resp:
            raw_zip = resp.read()

    all_rows: dict[int, list[list[float]]] = {}
    with zipfile.ZipFile(io.BytesIO(raw_zip)) as zf:
        names = zf.namelist()
        for z in range(MIN_Z, MAX_Z + 1):
            prefix = f"photoat-{z:03d}_"
            matches = [n for n in names if pathlib.PurePosixPath(n).name.startswith(prefix)]
            if not matches:
                raise FileNotFoundError(f"Missing ENDF photoatomic file for Z={z}")
            text = zf.read(matches[0]).decode("ascii", errors="replace")
            awr, mts = parse_mf23(text)
            all_rows[z] = build_element_rows(awr, mts)

    rust_code = generate_rust(all_rows)
    args.output.write_text(rust_code, encoding="utf-8")
    total = sum(len(v) for v in all_rows.values())
    print(f"Wrote {total} rows for Z={MIN_Z}..={MAX_Z} to {args.output}")


if __name__ == "__main__":
    main()
