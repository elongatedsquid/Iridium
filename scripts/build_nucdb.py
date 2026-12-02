#!/usr/bin/env python3
"""Build compact, zlib-compressed `.nucdb` binary nuclide databases for Iridium/Nuclide.

Combines:
  1. IAEA LiveChart `ground_states` (NUBASE2020 + ENSDF) for all ~3,385 nuclides
  2. LNHB / DDEP (Nucléide-Lara) JSONs (~478 metrologically evaluated nuclides, highest priority)
  3. IAEA LiveChart `decay_rads` (`g` which includes gammas, X-rays & 511 keV annihilation,
     plus `a` for alpha-emitting / heavy nuclides) for all remaining nuclides and isomers.

Zero third-party Python dependencies (stdlib only).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import io
import json
import math
import pathlib
import re
import struct
import subprocess
import sys
import time
import urllib.error
import urllib.request
import zlib
from dataclasses import dataclass, field

MAGIC = b"NUCDB001"
AVOGADRO = 6.022_140_76e23
LN2 = math.log(2.0)

IAEA_BASE = "https://nds.iaea.org/relnsd/v1/data?"
NUBASE2020_URL = "https://www-nds.iaea.org/amdc/ame2020/nubase_4.mas20.txt"
USER_AGENT = "Iridium-Nuclide-Builder/1.0"

# Element symbols Z = 1..=118 (matching Nuclide/src/nuclidedata/index.rs)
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
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
]
SYM_TO_Z = {s.lower(): i + 1 for i, s in enumerate(SYMBOLS)}

# Source enum values (must match Rust `DataSource`)
SRC_DDEP = 0
SRC_ENSDF = 1
SRC_NUBASE = 2

# EmissionKind enum values (must match Rust `EmissionKind`)
EM_GAMMA = 0
EM_XRAY = 1
EM_ALPHA = 2
EM_BETA_MINUS = 3
EM_BETA_PLUS = 4
EM_ANNIHILATION = 5
EM_CONVERSION_ELECTRON = 6
EM_AUGER = 7
EM_OTHER = 255


def pack_nuclide_id(z: int, a: int, isomer: int = 0) -> int:
    if not (1 <= z <= 118 and a >= z and 0 <= isomer <= 255):
        raise ValueError(f"Invalid NuclideId(z={z}, a={a}, isomer={isomer})")
    return (z << 24) | (a << 8) | isomer


def parse_nuclide_name(name: str) -> int | None:
    """Parse names like 'Cs-137', 'Ba-137m', 'Am-242m2' into packed u32 NuclideId."""
    s = name.strip()
    m = re.match(r"^([A-Za-z]{1,2})-?(\d+)(?:[mM](\d*))?$", s)
    if not m:
        return None
    sym, a_str, iso_str = m.group(1), m.group(2), m.group(3)
    z = SYM_TO_Z.get(sym.lower())
    if z is None:
        return None
    a = int(a_str)
    if a < z:
        return None
    if iso_str is None:
        isomer = 0
    elif iso_str == "":
        isomer = 1
    else:
        isomer = int(iso_str)
        if isomer <= 0 or isomer > 255:
            return None
    return pack_nuclide_id(z, a, isomer)


def parse_float(s: str | float | int | None, default: float = math.nan) -> float:
    if s is None:
        return default
    if isinstance(s, (int, float)):
        val = float(s)
        return val if math.isfinite(val) or math.isinf(val) else default
    txt = str(s).strip()
    if not txt or txt in {"?", "-", "—"}:
        return default
    if txt.upper() == "STABLE":
        return math.inf
    try:
        return float(txt)
    except ValueError:
        return default


def clean_unc(val: float) -> float:
    return val if (math.isfinite(val) and val >= 0.0) else math.nan


def compute_specific_activity(
    hl_s: float, hl_err: float, mass_u: float, mass_err: float
) -> tuple[float, float]:
    if math.isinf(hl_s):
        return 0.0, math.nan
    if not (math.isfinite(hl_s) and hl_s > 0.0 and math.isfinite(mass_u) and mass_u > 0.0):
        return math.nan, math.nan
    sa = (LN2 * AVOGADRO) / (hl_s * mass_u)
    rel_t = (hl_err / hl_s) if (math.isfinite(hl_err) and hl_err >= 0.0) else None
    rel_m = (mass_err / mass_u) if (math.isfinite(mass_err) and mass_err >= 0.0) else None
    if rel_t is None and rel_m is None:
        return sa, math.nan
    if rel_t is not None and rel_m is not None:
        return sa, sa * math.hypot(rel_t, rel_m)
    return sa, sa * (rel_t if rel_t is not None else rel_m)


@dataclass
class BranchRec:
    daughter_id: int  # packed NuclideId or 0 if unknown/SF
    branching_pct: float
    mode: str


@dataclass
class ParentRec:
    parent_id: int
    branching_pct: float


@dataclass
class EmissionRec:
    energy_kev: float
    energy_err_kev: float
    intensity_pct: float
    intensity_err_pct: float
    kind: int
    origin: str


@dataclass
class NuclideRec:
    id: int
    source: int
    citation: str
    half_life_s: float = math.nan
    half_life_err_s: float = math.nan
    atomic_mass_u: float = math.nan
    atomic_mass_err_u: float = math.nan
    specific_activity: float = math.nan
    specific_activity_err: float = math.nan
    daughters: list[BranchRec] = field(default_factory=list)
    parents: list[ParentRec] = field(default_factory=list)
    emissions: list[EmissionRec] = field(default_factory=list)


def fetch_iaea_cached(cache_dir: pathlib.Path, key: str, query: str, retries: int = 3) -> str:
    cache_file = cache_dir / f"{key}.csv"
    if cache_file.exists():
        return cache_file.read_text(encoding="utf-8", errors="replace")

    url = IAEA_BASE + query
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=25) as resp:
                text = resp.read().decode("utf-8", errors="replace")
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(text, encoding="utf-8")
            return text
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def compute_daughter_id(z: int, n: int, decay_mode: str) -> int:
    """Compute ground-state daughter NuclideId from parent (Z, N) and IAEA decay mode string."""
    m = decay_mode.strip().upper()
    a = z + n
    if m == "A":
        dz, dn = -2, -2
    elif m == "B-":
        dz, dn = 1, -1
    elif m in {"EC", "B+", "EC+B+", "B++EC"}:
        dz, dn = -1, 1
    elif m == "2B-":
        dz, dn = 2, -2
    elif m in {"2EC", "2B+"}:
        dz, dn = -2, 2
    elif m == "P":
        dz, dn = -1, 0
    elif m == "2P":
        dz, dn = -2, 0
    elif m == "N":
        dz, dn = 0, -1
    elif m == "2N":
        dz, dn = 0, -2
    elif m == "IT":
        dz, dn = 0, 0
    elif m == "B-N":
        dz, dn = 1, -2
    elif m == "B-2N":
        dz, dn = 1, -3
    elif m == "B-A":
        dz, dn = -1, -3
    elif m in {"ECP", "B+P"}:
        dz, dn = -2, 1
    elif m in {"ECA", "B+A"}:
        dz, dn = -3, -1
    else:
        return 0
    nz, nn = z + dz, n + dn
    na = nz + nn
    if 1 <= nz <= 118 and na >= nz:
        return pack_nuclide_id(nz, na, 0)
    return 0


def load_iaea_ground_states(cache_dir: pathlib.Path) -> tuple[dict[int, NuclideRec], list[tuple[int, int, str, bool]]]:
    """Load all ground states from IAEA LiveChart. Returns (records_by_id, query_list)."""
    text = fetch_iaea_cached(cache_dir, "ground_states_all", "fields=ground_states&nuclides=all")
    reader = csv.DictReader(io.StringIO(text))
    records: dict[int, NuclideRec] = {}
    query_list: list[tuple[int, int, str, bool]] = []  # (z, a, iaea_code, has_alpha)

    for row in reader:
        z_str = (row.get("z") or "").strip()
        n_str = (row.get("n") or "").strip()
        if not z_str.isdigit() or not n_str.isdigit():
            continue
        z, n = int(z_str), int(n_str)
        if z < 1 or z > 118:
            continue
        a = z + n
        nid = pack_nuclide_id(z, a, 0)

        hl_raw = (row.get("half_life") or "").strip()
        if hl_raw.upper() == "STABLE":
            hl_s = math.inf
            hl_err = math.nan
        else:
            hl_s = parse_float(row.get("half_life_sec"))
            hl_err = clean_unc(parse_float(row.get("unc_hls")))

        # IAEA `atomic_mass` is in micro-daltons (µu)
        am_micro = parse_float(row.get("atomic_mass"))
        am_u = (am_micro * 1e-6) if math.isfinite(am_micro) else math.nan
        am_err_micro = clean_unc(parse_float(row.get("unc_am")))
        am_err_u = (am_err_micro * 1e-6) if math.isfinite(am_err_micro) else math.nan

        sa, sa_err = compute_specific_activity(hl_s, hl_err, am_u, am_err_u)

        daughters: list[BranchRec] = []
        has_alpha = False
        for i in (1, 2, 3):
            mode = (row.get(f"decay_{i}") or "").strip()
            if not mode:
                continue
            br = parse_float(row.get(f"decay_{i}_%"), 0.0)
            if not math.isfinite(br) or br < 0.0:
                br = 0.0
            if "A" in mode.upper() and mode.upper() != "SF":
                has_alpha = True
            d_id = compute_daughter_id(z, n, mode)
            daughters.append(BranchRec(daughter_id=d_id, branching_pct=br, mode=mode))

        authors = (row.get("ENSDFauthors") or "").strip()
        cutoff = (row.get("ENSDFpublicationcut-off") or "").strip()
        citation = f"IAEA/ENSDF ({cutoff})" if cutoff else "IAEA/NUBASE2020"
        if authors and len(authors) <= 48:
            citation = f"ENSDF: {authors} ({cutoff})" if cutoff else f"ENSDF: {authors}"

        records[nid] = NuclideRec(
            id=nid,
            source=SRC_NUBASE,
            citation=citation,
            half_life_s=hl_s,
            half_life_err_s=hl_err,
            atomic_mass_u=am_u,
            atomic_mass_err_u=am_err_u,
            specific_activity=sa,
            specific_activity_err=sa_err,
            daughters=daughters,
        )
        sym = SYMBOLS[z - 1].lower()
        query_list.append((z, a, f"{a}{sym}", has_alpha or z >= 52))

    return records, query_list


def load_lnhb_records(lnhb_dir: pathlib.Path | None, git_repo: pathlib.Path | None, git_ref: str) -> dict[int, NuclideRec]:
    """Load LNHB/DDEP JSON records from a directory or git ref (e.g. testing:resources/nuclide_data)."""
    raw_items: list[tuple[str, str]] = []
    if lnhb_dir is not None and lnhb_dir.is_dir():
        for p in sorted(lnhb_dir.glob("*.json")):
            raw_items.append((p.name, p.read_text(encoding="utf-8")))
    elif git_repo is not None:
        listing = subprocess.check_output(
            ["git", "-C", str(git_repo), "ls-tree", "--name-only", f"{git_ref}:resources/nuclide_data"],
            text=True,
        ).splitlines()
        for fname in sorted(listing):
            if not fname.endswith(".json"):
                continue
            blob = subprocess.check_output(
                ["git", "-C", str(git_repo), "show", f"{git_ref}:resources/nuclide_data/{fname}"],
                text=True,
            )
            raw_items.append((fname, blob))

    records: dict[int, NuclideRec] = {}
    for fname, text in raw_items:
        data = json.loads(text)
        nid = parse_nuclide_name(data.get("Nuclide", ""))
        if nid is None:
            continue

        hl = data.get("Half-life (s)", [math.nan, math.nan])
        hl_s = parse_float(hl[0] if len(hl) > 0 else None)
        hl_err = clean_unc(parse_float(hl[1] if len(hl) > 1 else None))
        if hl_err == 0.0:
            hl_err = math.nan

        sa_pair = data.get("Specific activity (Bq/g)", [math.nan, math.nan])
        sa = parse_float(sa_pair[0] if len(sa_pair) > 0 else None)
        sa_err = clean_unc(parse_float(sa_pair[1] if len(sa_pair) > 1 else None))
        if sa_err == 0.0:
            sa_err = math.nan

        daughters: list[BranchRec] = []
        for entry in data.get("Daughters", []):
            if len(entry) >= 3:
                mode = str(entry[0]).strip().strip("()")
                d_id = parse_nuclide_name(str(entry[1])) or 0
                br = parse_float(entry[2], 0.0)
                daughters.append(BranchRec(daughter_id=d_id, branching_pct=max(br, 0.0), mode=mode))

        parents: list[ParentRec] = []
        for entry in data.get("Parents", []):
            if len(entry) >= 2:
                p_id = parse_nuclide_name(str(entry[0]))
                if p_id is not None:
                    br = parse_float(entry[1], 0.0)
                    parents.append(ParentRec(parent_id=p_id, branching_pct=max(br, 0.0)))

        emissions: list[EmissionRec] = []
        seen_ems: set[tuple[float, float, int, str]] = set()
        for em in data.get("Emissions", []):
            e = parse_float(em.get("Energy (keV)"))
            i = parse_float(em.get("I (%)"))
            if not (math.isfinite(e) and e > 0.0 and math.isfinite(i) and i > 0.0):
                continue
            e_err = clean_unc(parse_float(em.get("Energy error (keV)")))
            i_err = clean_unc(parse_float(em.get("I error (%)")))
            raw_t = str(em.get("Type", "")).strip().lower()
            origin = str(em.get("Origin", "")).strip()
            if abs(e - 511.0) <= 0.05 and raw_t in {"g", "gamma", "annihilation", ""}:
                kind = EM_ANNIHILATION
            elif raw_t in {"g", "gamma"}:
                kind = EM_GAMMA
            elif raw_t in {"x", "x-ray", "xray"}:
                kind = EM_XRAY
            elif raw_t in {"a", "alpha"}:
                kind = EM_ALPHA
            elif raw_t in {"b-", "beta-"}:
                kind = EM_BETA_MINUS
            elif raw_t in {"b+", "beta+"}:
                kind = EM_BETA_PLUS
            elif raw_t in {"ce", "e"}:
                kind = EM_CONVERSION_ELECTRON
            else:
                kind = EM_OTHER
            dedup_key = (round(e, 4), round(i, 6), kind, origin)
            if dedup_key in seen_ems:
                continue
            seen_ems.add(dedup_key)
            emissions.append(EmissionRec(e, e_err, i, i_err, kind, origin))

        emissions.sort(key=lambda x: x.energy_kev)
        records[nid] = NuclideRec(
            id=nid,
            source=SRC_DDEP,
            citation=str(data.get("citation_ref", "LNHB/DDEP")).strip(),
            half_life_s=hl_s,
            half_life_err_s=hl_err,
            specific_activity=sa,
            specific_activity_err=sa_err,
            daughters=daughters,
            parents=parents,
            emissions=emissions,
        )
    return records


def fetch_nubase2020_isomers(cache_dir: pathlib.Path) -> dict[tuple[int, int], list[tuple[int, float]]]:
    """Download/cache official NUBASE2020 table and return (Z, A) -> [(isomer_idx, energy_kev)]."""
    cache_file = cache_dir / "nubase_4.mas20.txt"
    if cache_file.exists():
        text = cache_file.read_text(encoding="utf-8", errors="replace")
    else:
        req = urllib.request.Request(NUBASE2020_URL, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=25) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_text(text, encoding="utf-8")

    isomers: dict[tuple[int, int], list[tuple[int, float]]] = {}
    for line in text.splitlines():
        if len(line) < 54 or line.startswith("#"):
            continue
        a_str = line[0:3].strip()
        z_str = line[4:7].strip()
        iso_ch = line[7:8].strip()
        if not (a_str.isdigit() and z_str.isdigit() and iso_ch.isdigit()):
            continue
        iso = int(iso_ch)
        if iso <= 0:
            continue
        z, a = int(z_str), int(a_str)
        if not (1 <= z <= 118 and a >= z):
            continue
        # Excitation energy in keV (columns 43..54, strip '#' systematics marker)
        ex_str = line[42:54].strip().rstrip("#").strip()
        ex_kev = parse_float(ex_str)
        if math.isfinite(ex_kev) and ex_kev >= 0.0:
            isomers.setdefault((z, a), []).append((iso, ex_kev))
    return isomers


def parse_iaea_decay_rads(
    z: int,
    a: int,
    g_csv: str,
    a_csv: str,
    ground_mass: tuple[float, float],
    nubase_isomers: list[tuple[int, float]] | None = None,
) -> dict[int, NuclideRec]:
    """Parse IAEA `decay_rads` CSVs for one (Z, A) into ground + isomer NuclideRecs."""
    # Group rows by parent level energy (0.0 = ground state, >0 = isomers)
    by_level: dict[float, dict] = {}

    def ingest_csv(text: str, is_alpha: bool) -> None:
        lines = text.splitlines()
        if len(lines) < 2 or "," not in lines[0]:
            return
        reader = csv.DictReader(io.StringIO(text))
        for row in reader:
            e = parse_float(row.get("energy"))
            i = parse_float(row.get("intensity"))
            if not (math.isfinite(e) and e > 0.0 and math.isfinite(i) and i > 0.0):
                continue
            p_en = parse_float(row.get("p_energy"), 0.0)
            if not math.isfinite(p_en) or p_en < 0.0:
                p_en = 0.0
            # Round parent level energy to 0.1 keV to group identical isomer states cleanly
            lvl_key = 0.0 if p_en < 0.01 else round(p_en, 1)

            bucket = by_level.setdefault(
                lvl_key,
                {
                    "hl_s": parse_float(row.get("half_life_sec")),
                    "hl_err": clean_unc(parse_float(row.get("unc_hls"))),
                    "authors": (row.get("ensdf_authors") or "").strip(),
                    "cutoff": (row.get("ensdf_publication_cut-off") or "").strip(),
                    "branches": {},
                    "emissions": [],
                    "seen_ems": set(),
                },
            )
            d_mode = (row.get("decay") or "").strip()
            d_br = parse_float(row.get("decay_%"), 0.0)
            dz_s = (row.get("d_z") or "").strip()
            dn_s = (row.get("d_n") or "").strip()
            d_id = 0
            if dz_s.isdigit() and dn_s.isdigit():
                dz, dn = int(dz_s), int(dn_s)
                if 1 <= dz <= 118 and (dz + dn) >= dz:
                    d_id = pack_nuclide_id(dz, dz + dn, 0)
            if d_mode and (d_mode, d_id) not in bucket["branches"]:
                bucket["branches"][(d_mode, d_id)] = max(d_br, 0.0) if math.isfinite(d_br) else 0.0

            e_err = clean_unc(parse_float(row.get("unc_en")))
            i_err = clean_unc(parse_float(row.get("unc_i")))
            d_sym = (row.get("d_symbol") or "").strip()
            if is_alpha:
                kind = EM_ALPHA
                origin = f"{SYMBOLS[z - 1]}-{a}"
            else:
                s_lvl = (row.get("start_level_energy") or "").strip()
                e_lvl = (row.get("end_level_energy") or "").strip()
                mult = (row.get("multipolarity") or "").strip()
                if not s_lvl and not e_lvl and not mult:
                    if abs(e - 511.0) <= 0.05:
                        kind = EM_ANNIHILATION
                        origin = "annihilation"
                    else:
                        kind = EM_XRAY
                        origin = d_sym or SYMBOLS[z - 1]
                else:
                    kind = EM_GAMMA
                    if dz_s.isdigit() and dn_s.isdigit() and d_sym:
                        origin = f"{d_sym}-{int(dz_s) + int(dn_s)}"
                    else:
                        origin = d_sym

            dedup_key = (round(e, 4), round(i, 6), kind, origin)
            if dedup_key in bucket["seen_ems"]:
                continue
            bucket["seen_ems"].add(dedup_key)
            bucket["emissions"].append(EmissionRec(e, e_err, i, i_err, kind, origin))

    ingest_csv(g_csv, is_alpha=False)
    if a_csv:
        ingest_csv(a_csv, is_alpha=True)

    out: dict[int, NuclideRec] = {}
    isomer_levels = sorted(k for k in by_level.keys() if k > 0.0)
    level_to_isomer: dict[float, int] = {0.0: 0}
    used_isomers: set[int] = set()

    # Match excited parent levels to official NUBASE2020 isomer indices first
    if nubase_isomers:
        for lvl in isomer_levels:
            best_iso = None
            best_diff = math.inf
            tol = max(15.0, 0.05 * lvl)
            for iso, ex_kev in nubase_isomers:
                if iso in used_isomers:
                    continue
                diff = abs(lvl - ex_kev)
                if diff <= tol and diff < best_diff:
                    best_diff = diff
                    best_iso = iso
            if best_iso is not None:
                level_to_isomer[lvl] = best_iso
                used_isomers.add(best_iso)

    # Fallback sequential numbering for any unmatched excited levels
    next_iso = 1
    for lvl in isomer_levels:
        if lvl in level_to_isomer:
            continue
        while next_iso in used_isomers:
            next_iso += 1
        if next_iso <= 255:
            level_to_isomer[lvl] = next_iso
            used_isomers.add(next_iso)
            next_iso += 1

    mass_u, mass_err = ground_mass
    for lvl_key, b in by_level.items():
        iso = level_to_isomer.get(lvl_key)
        if iso is None:
            continue
        nid = pack_nuclide_id(z, a, iso)
        hl_s = b["hl_s"]
        hl_err = b["hl_err"]
        sa, sa_err = compute_specific_activity(hl_s, hl_err, mass_u, mass_err)
        cutoff = b["cutoff"]
        authors = b["authors"]
        citation = f"ENSDF: {authors} ({cutoff})" if (authors and cutoff and len(authors) <= 48) else (
            f"IAEA/ENSDF ({cutoff})" if cutoff else "IAEA/ENSDF"
        )
        daughters = [
            BranchRec(daughter_id=d_id, branching_pct=br, mode=mode)
            for (mode, d_id), br in b["branches"].items()
        ]
        ems = b["emissions"]
        ems.sort(key=lambda x: x.energy_kev)
        out[nid] = NuclideRec(
            id=nid,
            source=SRC_ENSDF,
            citation=citation,
            half_life_s=hl_s,
            half_life_err_s=hl_err,
            atomic_mass_u=mass_u,
            atomic_mass_err_u=mass_err,
            specific_activity=sa,
            specific_activity_err=sa_err,
            daughters=daughters,
            emissions=ems,
        )
    return out


def populate_reverse_parents(records: dict[int, NuclideRec]) -> None:
    """Fill `parents` for any nuclide that doesn't already have explicit parents."""
    parent_map: dict[int, dict[int, float]] = {}
    for nid, rec in records.items():
        for br in rec.daughters:
            if br.daughter_id != 0 and br.daughter_id != nid:
                d_map = parent_map.setdefault(br.daughter_id, {})
                d_map[nid] = max(d_map.get(nid, 0.0), br.branching_pct)
    for nid, rec in records.items():
        if rec.parents:
            continue
        pmap = parent_map.get(nid)
        if pmap:
            rec.parents = [
                ParentRec(parent_id=pid, branching_pct=br)
                for pid, br in sorted(pmap.items())
            ]


def serialize_nucdb(records: dict[int, NuclideRec]) -> bytes:
    """Serialize records into zlib-compressed NUCDB001 binary format."""
    sorted_ids = sorted(records.keys())

    # Deduplicated UTF-8 string table
    str_buf = bytearray()
    str_index: dict[str, tuple[int, int]] = {}

    def intern(s: str) -> tuple[int, int]:
        if s in str_index:
            return str_index[s]
        raw = s.encode("utf-8")[:65535]
        off = len(str_buf)
        str_buf.extend(raw)
        pair = (off, len(raw))
        str_index[s] = pair
        return pair

    nuc_buf = bytearray()
    branch_buf = bytearray()
    parent_buf = bytearray()
    em_buf = bytearray()

    branch_count = 0
    parent_count = 0
    em_count = 0

    for nid in sorted_ids:
        rec = records[nid]
        cit_off, cit_len = intern(rec.citation)

        d_start = branch_count
        d_len = min(len(rec.daughters), 65535)
        for br in rec.daughters[:d_len]:
            m_off, m_len = intern(br.mode)
            branch_buf.extend(struct.pack("<IdIH", br.daughter_id, br.branching_pct, m_off, m_len))
        branch_count += d_len

        p_start = parent_count
        p_len = min(len(rec.parents), 65535)
        for pr in rec.parents[:p_len]:
            parent_buf.extend(struct.pack("<Id", pr.parent_id, pr.branching_pct))
        parent_count += p_len

        e_start = em_count
        e_len = len(rec.emissions)
        for em in rec.emissions:
            o_off, o_len = intern(em.origin)
            em_buf.extend(
                struct.pack(
                    "<ddddBHI",
                    em.energy_kev,
                    em.energy_err_kev,
                    em.intensity_pct,
                    em.intensity_err_pct,
                    em.kind,
                    o_len,
                    o_off,
                )
            )
        em_count += e_len

        nuc_buf.extend(
            struct.pack(
                "<IBBHIddddddIHIIH",
                rec.id,
                rec.source,
                0,  # flags
                cit_len,
                cit_off,
                rec.half_life_s,
                rec.half_life_err_s,
                rec.atomic_mass_u,
                rec.atomic_mass_err_u,
                rec.specific_activity,
                rec.specific_activity_err,
                d_start,
                d_len,
                e_start,
                e_len,
                p_len,
            )
        )
        # Append parent_start (u32) right after
        nuc_buf.extend(struct.pack("<I", p_start))

    header = MAGIC + struct.pack(
        "<IIIII",
        len(sorted_ids),
        branch_count,
        parent_count,
        em_count,
        len(str_buf),
    )
    raw = bytes(header) + bytes(str_buf) + bytes(nuc_buf) + bytes(branch_buf) + bytes(parent_buf) + bytes(em_buf)
    return zlib.compress(raw, level=9)


def main() -> int:
    parser = argparse.ArgumentParser(description="Build .nucdb datasets for Iridium/Nuclide")
    parser.add_argument("--cache-dir", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent / ".cache" / "iaea")
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent / "Nuclide" / "data")
    parser.add_argument("--lnhb-dir", type=pathlib.Path, default=None)
    parser.add_argument("--lnhb-git-repo", type=pathlib.Path, default=None)
    parser.add_argument("--lnhb-git-ref", type=str, default="testing")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--skip-iaea-rads", action="store_true", help="Only build ground_states + DDEP (fast mode)")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    print("1/4 Loading IAEA LiveChart ground_states & NUBASE2020 isomers...", flush=True)
    gs_records, query_list = load_iaea_ground_states(args.cache_dir)
    nubase_isomers = fetch_nubase2020_isomers(args.cache_dir)
    print(f"    Loaded {len(gs_records)} ground states and {sum(len(v) for v in nubase_isomers.values())} NUBASE2020 isomer levels.", flush=True)

    print("2/4 Loading LNHB/DDEP records...", flush=True)
    ddep_records = load_lnhb_records(args.lnhb_dir, args.lnhb_git_repo, args.lnhb_git_ref)
    # Enrich DDEP records with IAEA atomic mass
    for nid, rec in ddep_records.items():
        gs_id = nid & ~0xFF
        if gs_id in gs_records:
            rec.atomic_mass_u = gs_records[gs_id].atomic_mass_u
            rec.atomic_mass_err_u = gs_records[gs_id].atomic_mass_err_u
            if not math.isfinite(rec.specific_activity):
                rec.specific_activity, rec.specific_activity_err = compute_specific_activity(
                    rec.half_life_s, rec.half_life_err_s, rec.atomic_mass_u, rec.atomic_mass_err_u
                )
    print(f"    Loaded {len(ddep_records)} LNHB/DDEP nuclides.", flush=True)

    if ddep_records:
        ddep_blob = serialize_nucdb(ddep_records)
        ddep_path = args.out_dir / "ddep.nucdb"
        ddep_path.write_bytes(ddep_blob)
        ddep_ems = sum(len(r.emissions) for r in ddep_records.values())
        print(f"    Wrote {ddep_path} ({len(ddep_blob):,} bytes, {len(ddep_records)} nuclides, {ddep_ems:,} emissions)", flush=True)

    combined = dict(gs_records)

    if not args.skip_iaea_rads:
        print(f"3/4 Fetching IAEA decay_rads for {len(query_list)} nuclides ({args.workers} workers)...", flush=True)
        t0 = time.monotonic()

        def fetch_one(item: tuple[int, int, str, bool]) -> tuple[int, int, str, str]:
            z, a, code, fetch_alpha = item
            g_csv = fetch_iaea_cached(args.cache_dir / "g", code, f"fields=decay_rads&nuclides={code}&rad_types=g")
            a_csv = ""
            if fetch_alpha:
                a_csv = fetch_iaea_cached(args.cache_dir / "a", code, f"fields=decay_rads&nuclides={code}&rad_types=a")
            return z, a, g_csv, a_csv

        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            for z, a, g_csv, a_csv in pool.map(fetch_one, query_list):
                done += 1
                if done % 400 == 0 or done == len(query_list):
                    dt = time.monotonic() - t0
                    print(f"    Progress: {done}/{len(query_list)} ({dt:.1f}s)", flush=True)
                gs_id = pack_nuclide_id(z, a, 0)
                gs = gs_records.get(gs_id)
                mass_pair = (gs.atomic_mass_u, gs.atomic_mass_err_u) if gs else (math.nan, math.nan)
                parsed = parse_iaea_decay_rads(z, a, g_csv, a_csv, mass_pair, nubase_isomers.get((z, a)))
                for nid, rec in parsed.items():
                    if nid in combined and not rec.daughters:
                        rec.daughters = combined[nid].daughters
                    if nid in combined and not math.isfinite(rec.half_life_s):
                        rec.half_life_s = combined[nid].half_life_s
                        rec.half_life_err_s = combined[nid].half_life_err_s
                    combined[nid] = rec

    # Overlay DDEP (highest priority metrological evaluations)
    for nid, rec in ddep_records.items():
        combined[nid] = rec

    populate_reverse_parents(combined)

    print("4/4 Serializing combined all.nucdb...", flush=True)
    all_blob = serialize_nucdb(combined)
    all_path = args.out_dir / "all.nucdb"
    all_path.write_bytes(all_blob)
    total_ems = sum(len(r.emissions) for r in combined.values())
    isomer_count = sum(1 for nid in combined if (nid & 0xFF) != 0)
    print(
        f"    Wrote {all_path} ({len(all_blob):,} bytes, {len(combined)} nuclides "
        f"[{isomer_count} isomers], {total_ems:,} emissions)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
