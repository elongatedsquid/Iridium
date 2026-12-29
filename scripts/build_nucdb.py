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
import zipfile
import zlib
from dataclasses import dataclass, field

MAGIC = b"NUCDB002"
MAGIC_V1 = b"NUCDB001"
# Exact SI / CODATA 2018-2022 Avogadro constant N_A (mol^-1)
AVOGADRO = 6.022_140_76e23
LN2 = math.log(2.0)

IAEA_BASE = "https://nds.iaea.org/relnsd/v1/data?"
NUBASE2020_URL = "https://www-nds.iaea.org/amdc/ame2020/nubase_4.mas20.txt"
NIST_NLEN_URL = "https://www.ncnr.nist.gov/resources/n-lengths/list.html"
FY_PARENTS = ["232th", "233u", "235u", "238u", "237np", "239pu", "241pu", "241am"]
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
    """Compute specific activity A_sp = (ln 2 * N_A) / (T_1/2 * M) in Bq/g
    (exact SI/CODATA 2022 N_A = 6.02214076e23 mol^-1), propagating independent
    1-sigma uncertainties in quadrature: sigma_A / A = sqrt((sigma_T / T)^2 + (sigma_M / M)^2).
    """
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


# FissionYieldKind enum values (must match Rust `FissionYieldKind`)
FY_CUMULATIVE = 0
FY_INDEPENDENT = 1

# NeutronSpectrum enum values (must match Rust `NeutronSpectrum`)
SPEC_THERMAL = 0
SPEC_FAST = 1
SPEC_HIGH_ENERGY = 2
SPEC_SPONTANEOUS = 3


@dataclass
class FissionYieldRec:
    parent_id: int
    product_id: int
    kind: int
    spectrum: int
    yield_fraction: float
    yield_err: float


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
    excitation_kev: float = 0.0
    excitation_err_kev: float = math.nan
    mass_excess_kev: float = math.nan
    mass_excess_err_kev: float = math.nan
    binding_per_nucleon_kev: float = math.nan
    binding_per_nucleon_err_kev: float = math.nan
    natural_abundance_pct: float = math.nan
    natural_abundance_err_pct: float = math.nan
    q_beta_minus_kev: float = math.nan
    q_beta_minus_err_kev: float = math.nan
    q_alpha_kev: float = math.nan
    q_alpha_err_kev: float = math.nan
    q_ec_kev: float = math.nan
    q_ec_err_kev: float = math.nan
    s_n_kev: float = math.nan
    s_n_err_kev: float = math.nan
    s_p_kev: float = math.nan
    s_p_err_kev: float = math.nan
    thermal_abs_barns: float = math.nan
    thermal_abs_err_barns: float = math.nan
    thermal_scatt_barns: float = math.nan
    thermal_scatt_err_barns: float = math.nan
    spin_parity: str = ""
    daughters: list[BranchRec] = field(default_factory=list)
    parents: list[ParentRec] = field(default_factory=list)
    emissions: list[EmissionRec] = field(default_factory=list)


def fetch_iaea_cached(cache_dir: pathlib.Path, key: str, query: str, retries: int = 5) -> str:
    cache_file = cache_dir / f"{key}.csv"
    if cache_file.exists():
        return cache_file.read_text(encoding="utf-8", errors="replace")

    url = IAEA_BASE + query
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=45) as resp:
                text = resp.read().decode("utf-8", errors="replace")
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(text, encoding="utf-8")
            return text
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            time.sleep(min(8.0, 0.8 * (2 ** attempt)))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def compute_daughter_id(z: int, n: int, decay_mode: str) -> int:
    """Compute ground-state daughter NuclideId from parent (Z, N) and IAEA decay mode string."""
    m = decay_mode.strip().upper()
    if m == "A":
        dz, dn = -2, -2
    elif m == "B-":
        dz, dn = 1, -1
    elif m in {"EC", "B+", "EC+B+", "B++EC", "B+EC", "ECB+"}:
        dz, dn = -1, 1
    elif m == "2B-":
        dz, dn = 2, -2
    elif m in {"2EC", "2B+"}:
        dz, dn = -2, 2
    elif m == "P":
        dz, dn = -1, 0
    elif m == "2P":
        dz, dn = -2, 0
    elif m == "3P":
        dz, dn = -3, 0
    elif m == "N":
        dz, dn = 0, -1
    elif m == "2N":
        dz, dn = 0, -2
    elif m == "3N":
        dz, dn = 0, -3
    elif m == "IT":
        dz, dn = 0, 0
    elif m == "B-N":
        dz, dn = 1, -2
    elif m == "B-A":
        dz, dn = -1, -3
    elif m in {"ECP", "B+P"}:
        dz, dn = -2, 1
    elif m in {"ECA", "B+A"}:
        dz, dn = -3, -1
    elif (bm_kn := re.fullmatch(r"B-(\d+)N", m)):
        k = int(bm_kn.group(1))
        dz, dn = 1, -(1 + k)
    elif (ec_kp := re.fullmatch(r"(?:EC|B\+)(\d+)P", m)):
        k = int(ec_kp.group(1))
        dz, dn = -(1 + k), 1
    else:
        return 0
    nz, nn = z + dz, n + dn
    na = nz + nn
    if 1 <= nz <= 118 and na >= nz:
        return pack_nuclide_id(nz, na, 0)
    return 0


def load_iaea_ground_states(
    cache_dir: pathlib.Path,
) -> tuple[dict[int, NuclideRec], list[tuple[int, int, str, bool, bool, bool, bool]]]:
    """Load all ground states from IAEA LiveChart. Returns (records_by_id, query_list)."""
    text = fetch_iaea_cached(cache_dir, "ground_states_all", "fields=ground_states&nuclides=all")
    reader = csv.DictReader(io.StringIO(text))
    records: dict[int, NuclideRec] = {}
    # (z, a, iaea_code, fetch_alpha, fetch_bm, fetch_bp, fetch_e)
    query_list: list[tuple[int, int, str, bool, bool, bool, bool]] = []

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
        is_stable = hl_raw.upper() == "STABLE"
        if is_stable:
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
        has_bm = False
        has_bp = False
        for i in (1, 2, 3):
            mode = (row.get(f"decay_{i}") or "").strip()
            if not mode:
                continue
            mu = mode.upper()
            br = parse_float(row.get(f"decay_{i}_%"), 0.0)
            if not math.isfinite(br) or br < 0.0:
                br = 0.0
            if "A" in mu and mu != "SF":
                has_alpha = True
            if "B-" in mu:
                has_bm = True
            if "B+" in mu or "EC" in mu:
                has_bp = True
            d_id = compute_daughter_id(z, n, mode)
            if d_id == nid:
                continue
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
            excitation_kev=0.0,
            excitation_err_kev=math.nan,
            mass_excess_kev=parse_float(row.get("massexcess")),
            mass_excess_err_kev=clean_unc(parse_float(row.get("unc_me"))),
            binding_per_nucleon_kev=parse_float(row.get("binding")),
            binding_per_nucleon_err_kev=clean_unc(parse_float(row.get("unc_ba"))),
            natural_abundance_pct=parse_float(row.get("abundance")),
            natural_abundance_err_pct=clean_unc(parse_float(row.get("unc_a"))),
            q_beta_minus_kev=parse_float(row.get("qbm")),
            q_beta_minus_err_kev=clean_unc(parse_float(row.get("unc_qb"))),
            q_alpha_kev=parse_float(row.get("qa")),
            q_alpha_err_kev=clean_unc(parse_float(row.get("unc_qa"))),
            q_ec_kev=parse_float(row.get("qec")),
            q_ec_err_kev=clean_unc(parse_float(row.get("unc_qec"))),
            s_n_kev=parse_float(row.get("sn")),
            s_n_err_kev=clean_unc(parse_float(row.get("unc_sn"))),
            s_p_kev=parse_float(row.get("sp")),
            s_p_err_kev=clean_unc(parse_float(row.get("unc_sp"))),
            spin_parity=(row.get("jp") or "").strip(),
            daughters=daughters,
        )
        sym = SYMBOLS[z - 1].lower()
        fetch_e = (not is_stable) or has_bm or has_bp
        query_list.append((z, a, f"{a}{sym}", has_alpha or z >= 52, has_bm, has_bp, fetch_e))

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


def load_ddep_from_nucdb(path: pathlib.Path) -> dict[int, NuclideRec]:
    """Extract DDEP records (`source == SRC_DDEP`) from an existing NUCDB001 or NUCDB002 file."""
    if not path.is_file():
        return {}
    raw = zlib.decompress(path.read_bytes())
    magic = raw[:8]
    if magic not in (MAGIC_V1, MAGIC):
        raise ValueError(f"Expected NUCDB001 or NUCDB002 in {path}, got {magic!r}")
    pos = 8
    if magic == MAGIC_V1:
        n_nuc, n_br, n_par, n_em, str_len = struct.unpack_from("<IIIII", raw, pos)
        pos += 20
    else:
        n_nuc, n_br, n_par, n_em, _n_fy, str_len = struct.unpack_from("<IIIIII", raw, pos)
        pos += 24
    strings = raw[pos : pos + str_len].decode("utf-8")
    pos += str_len

    def s_at(off: int, ln: int) -> str:
        return strings[off : off + ln]

    nuc_rows = []
    if magic == MAGIC_V1:
        fmt = "<IBBHIddddddIHIIHI"
        sz = struct.calcsize(fmt)
        for _ in range(n_nuc):
            vals = struct.unpack_from(fmt, raw, pos)
            pos += sz
            (
                nid, src, _flags, cit_len, cit_off,
                hl, hl_err, am, am_err, sa, sa_err,
                d_start, d_len, e_start, e_len, p_len, p_start,
            ) = vals
            nuc_rows.append((nid, src, cit_off, cit_len, hl, hl_err, am, am_err, sa, sa_err, d_start, d_len, p_start, p_len, e_start, e_len))
    else:
        fmt = "<IBBHIHI28dIHIHII"
        sz = struct.calcsize(fmt)
        for _ in range(n_nuc):
            vals = struct.unpack_from(fmt, raw, pos)
            pos += sz
            nid, src = vals[0], vals[1]
            cit_len, cit_off = vals[3], vals[4]
            hl, hl_err, am, am_err, sa, sa_err = vals[7:13]
            d_start, d_len, p_start, p_len, e_start, e_len = vals[35:41]
            nuc_rows.append((nid, src, cit_off, cit_len, hl, hl_err, am, am_err, sa, sa_err, d_start, d_len, p_start, p_len, e_start, e_len))

    branches = []
    for _ in range(n_br):
        d_id, br_pct, m_off, m_len = struct.unpack_from("<IdIH", raw, pos)
        pos += struct.calcsize("<IdIH")
        branches.append(BranchRec(daughter_id=d_id, branching_pct=br_pct, mode=s_at(m_off, m_len)))

    parents = []
    for _ in range(n_par):
        p_id, br_pct = struct.unpack_from("<Id", raw, pos)
        pos += struct.calcsize("<Id")
        parents.append(ParentRec(parent_id=p_id, branching_pct=br_pct))

    emissions = []
    for _ in range(n_em):
        e, e_err, i, i_err, kind, o_len, o_off = struct.unpack_from("<ddddBHI", raw, pos)
        pos += struct.calcsize("<ddddBHI")
        emissions.append(EmissionRec(e, e_err, i, i_err, kind, s_at(o_off, o_len)))

    records: dict[int, NuclideRec] = {}
    for row in nuc_rows:
        (
            nid, src, cit_off, cit_len,
            hl, hl_err, am, am_err, sa, sa_err,
            d_start, d_len, p_start, p_len, e_start, e_len,
        ) = row
        if src != SRC_DDEP:
            continue
        # Deduplicate emissions on load
        seen_ems: set[tuple[float, float, int, str]] = set()
        dedup_ems: list[EmissionRec] = []
        for em in emissions[e_start : e_start + e_len]:
            key = (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
            if key not in seen_ems:
                seen_ems.add(key)
                dedup_ems.append(em)
        records[nid] = NuclideRec(
            id=nid,
            source=src,
            citation=s_at(cit_off, cit_len),
            half_life_s=hl,
            half_life_err_s=hl_err,
            atomic_mass_u=am,
            atomic_mass_err_u=am_err,
            specific_activity=sa,
            specific_activity_err=sa_err,
            daughters=branches[d_start : d_start + d_len],
            parents=parents[p_start : p_start + p_len],
            emissions=dedup_ems,
        )
    return records


def load_full_nucdb(path: pathlib.Path) -> tuple[dict[int, NuclideRec], list[FissionYieldRec]]:
    """Losslessly load all NuclideRecs and FissionYieldRecs from an existing NUCDB002 file."""
    raw = zlib.decompress(path.read_bytes())
    magic = raw[:8]
    if magic != MAGIC:
        raise ValueError(f"Expected {MAGIC!r} in {path}, got {magic!r}")
    pos = 8
    n_nuc, n_br, n_par, n_em, n_fy, str_len = struct.unpack_from("<IIIIII", raw, pos)
    pos += 24
    strings = raw[pos : pos + str_len].decode("utf-8")
    pos += str_len

    def s_at(off: int, ln: int) -> str:
        return strings[off : off + ln]

    nuc_rows = []
    fmt = "<IBBHIHI28dIHIHII"
    sz = struct.calcsize(fmt)
    for _ in range(n_nuc):
        vals = struct.unpack_from(fmt, raw, pos)
        pos += sz
        nuc_rows.append(vals)

    branches: list[BranchRec] = []
    br_sz = struct.calcsize("<IdIH")
    for _ in range(n_br):
        d_id, br_pct, m_off, m_len = struct.unpack_from("<IdIH", raw, pos)
        pos += br_sz
        branches.append(BranchRec(daughter_id=d_id, branching_pct=br_pct, mode=s_at(m_off, m_len)))

    parents: list[ParentRec] = []
    par_sz = struct.calcsize("<Id")
    for _ in range(n_par):
        p_id, br_pct = struct.unpack_from("<Id", raw, pos)
        pos += par_sz
        parents.append(ParentRec(parent_id=p_id, branching_pct=br_pct))

    emissions: list[EmissionRec] = []
    em_sz = struct.calcsize("<ddddBHI")
    for _ in range(n_em):
        e, e_err, i, i_err, kind, o_len, o_off = struct.unpack_from("<ddddBHI", raw, pos)
        pos += em_sz
        emissions.append(EmissionRec(e, e_err, i, i_err, kind, s_at(o_off, o_len)))

    fission_yields: list[FissionYieldRec] = []
    fy_sz = struct.calcsize("<IIBBdd")
    for _ in range(n_fy):
        p_id, prod_id, kind, spec, y_frac, y_err = struct.unpack_from("<IIBBdd", raw, pos)
        pos += fy_sz
        fission_yields.append(FissionYieldRec(p_id, prod_id, kind, spec, y_frac, y_err))

    records: dict[int, NuclideRec] = {}
    for vals in nuc_rows:
        nid, src = vals[0], vals[1]
        cit_len, cit_off = vals[3], vals[4]
        jp_len, jp_off = vals[5], vals[6]
        d = vals[7:35]
        d_start, d_len, p_start, p_len, e_start, e_len = vals[35:41]
        records[nid] = NuclideRec(
            id=nid,
            source=src,
            citation=s_at(cit_off, cit_len),
            spin_parity=s_at(jp_off, jp_len),
            half_life_s=d[0],
            half_life_err_s=d[1],
            atomic_mass_u=d[2],
            atomic_mass_err_u=d[3],
            specific_activity=d[4],
            specific_activity_err=d[5],
            excitation_kev=d[6],
            excitation_err_kev=d[7],
            mass_excess_kev=d[8],
            mass_excess_err_kev=d[9],
            binding_per_nucleon_kev=d[10],
            binding_per_nucleon_err_kev=d[11],
            natural_abundance_pct=d[12],
            natural_abundance_err_pct=d[13],
            q_beta_minus_kev=d[14],
            q_beta_minus_err_kev=d[15],
            q_alpha_kev=d[16],
            q_alpha_err_kev=d[17],
            q_ec_kev=d[18],
            q_ec_err_kev=d[19],
            s_n_kev=d[20],
            s_n_err_kev=d[21],
            s_p_kev=d[22],
            s_p_err_kev=d[23],
            thermal_abs_barns=d[24],
            thermal_abs_err_barns=d[25],
            thermal_scatt_barns=d[26],
            thermal_scatt_err_barns=d[27],
            daughters=branches[d_start : d_start + d_len],
            parents=parents[p_start : p_start + p_len],
            emissions=emissions[e_start : e_start + e_len],
        )
    return records, fission_yields


def load_ndata_records(ndata_dir: pathlib.Path) -> tuple[dict[int, NuclideRec], dict[int, set[str]]]:
    """Load schema_version 1 JSON nuclide records from `ndata/{ddep,ensdf}/*.json`.

    ICRP-107 is intentionally excluded due to non-commercial redistribution restrictions.
    """
    sub_sources = (
        ("ensdf", SRC_ENSDF, "IAEA/ENSDF"),
        ("ddep", SRC_DDEP, "LNHB/DDEP"),
    )
    kind_map = {
        "gamma": EM_GAMMA,
        "X": EM_XRAY,
        "alpha": EM_ALPHA,
        "beta-": EM_BETA_MINUS,
        "beta+": EM_BETA_PLUS,
        "annihilation": EM_ANNIHILATION,
        "ce": EM_CONVERSION_ELECTRON,
        "auger": EM_AUGER,
        "alpha_recoil": EM_OTHER,
        "fission_fragment": EM_OTHER,
        "neutron": EM_OTHER,
    }

    records: dict[int, NuclideRec] = {}
    provides_by_id: dict[int, set[str]] = {}

    for sub_name, src_code, fallback_cit in sub_sources:
        sub_dir = ndata_dir / sub_name
        if not sub_dir.is_dir():
            continue
        for p in sorted(sub_dir.glob("*.json")):
            data = json.loads(p.read_text(encoding="utf-8"))
            nuc = data.get("nuclide", {})
            name = str(nuc.get("name", "")).strip()
            nid = parse_nuclide_name(name)
            if nid is None:
                continue
            z = nid >> 24
            a = (nid >> 8) & 0xFFFF
            iso = nid & 0xFF
            sym = SYMBOLS[z - 1]
            nuc_label = f"{sym}-{a}"

            hl_s = parse_float(nuc.get("half_life_s"))
            hl_err = clean_unc(parse_float(nuc.get("half_life_unc_s")))
            if hl_err == 0.0:
                hl_err = math.nan

            lvl_kev = parse_float(nuc.get("level_keV"))
            ex_kev = 0.0 if iso == 0 else (lvl_kev if math.isfinite(lvl_kev) and lvl_kev >= 0.0 else math.nan)

            src_meta = data.get("source", {})
            eval_str = str(src_meta.get("evaluation") or "").strip()
            eval_date = str(src_meta.get("evaluation_date") or "").strip()
            if eval_str:
                citation = eval_str if (not eval_date or eval_date in eval_str) else f"{eval_str} ({eval_date})"
            else:
                citation = fallback_cit
            provides_by_id[nid] = set(src_meta.get("provides") or [])

            daughters: list[BranchRec] = []
            seen_br: set[tuple[int, str]] = set()
            for dm in data.get("decay_modes", []):
                mode = str(dm.get("mode") or "").strip()
                if not mode:
                    continue
                frac = parse_float(dm.get("fraction"), 0.0)
                br_pct = max(frac * 100.0, 0.0) if math.isfinite(frac) else 0.0
                d_name = dm.get("daughter")
                d_id = parse_nuclide_name(str(d_name)) if d_name else None
                if d_id is None:
                    if "SF" in mode.upper():
                        d_id = 0
                    else:
                        computed = compute_daughter_id(z, a - z, mode)
                        if computed == 0:
                            # Skip unresolved exotic/other modes with no concrete daughter
                            continue
                        d_id = computed
                if d_id == nid:
                    continue
                br_key = (d_id, mode)
                if br_key in seen_br:
                    continue
                seen_br.add(br_key)
                daughters.append(BranchRec(daughter_id=d_id, branching_pct=br_pct, mode=mode))

            default_gamma_origin = nuc_label
            concrete_daughters = [b.daughter_id for b in daughters if b.daughter_id != 0]
            if len(concrete_daughters) == 1:
                dz = concrete_daughters[0] >> 24
                da = (concrete_daughters[0] >> 8) & 0xFFFF
                default_gamma_origin = f"{SYMBOLS[dz - 1]}-{da}"

            emissions: list[EmissionRec] = []
            seen_ems: set[tuple[float, float, int, str]] = set()
            for em_key, table in (data.get("emissions") or {}).items():
                kind = kind_map.get(em_key)
                if kind is None or not isinstance(table, dict):
                    continue
                cols = table.get("columns") or []
                col_idx = {c: idx for idx, c in enumerate(cols)}
                idx_e = col_idx.get("energy_keV", 0)
                idx_e_unc = col_idx.get("energy_unc_keV", 1)
                idx_i = col_idx.get("intensity", 2)
                idx_i_unc = col_idx.get("intensity_unc", 3)
                idx_origin = col_idx.get("origin", -1)
                idx_shell = col_idx.get("shell", -1)
                idx_type = col_idx.get("type", -1)

                for row in table.get("data") or []:
                    e = parse_float(row[idx_e] if idx_e < len(row) else None)
                    i_frac = parse_float(row[idx_i] if idx_i < len(row) else None)
                    if not (math.isfinite(e) and e > 0.0 and math.isfinite(i_frac) and i_frac > 0.0):
                        continue
                    i_pct = i_frac * 100.0
                    e_err = clean_unc(parse_float(row[idx_e_unc] if idx_e_unc < len(row) else None))
                    i_unc_frac = clean_unc(parse_float(row[idx_i_unc] if idx_i_unc < len(row) else None))
                    i_err = (i_unc_frac * 100.0) if math.isfinite(i_unc_frac) else math.nan

                    origin = ""
                    if 0 <= idx_origin < len(row) and row[idx_origin]:
                        origin = str(row[idx_origin]).strip()
                    elif 0 <= idx_shell < len(row) and row[idx_shell]:
                        shell = str(row[idx_shell]).strip()
                        origin = f"{sym} ({shell})"
                    elif kind == EM_ANNIHILATION:
                        origin = "annihilation"
                    elif kind == EM_GAMMA:
                        origin = default_gamma_origin
                    elif kind == EM_OTHER and 0 <= idx_type < len(row) and row[idx_type]:
                        origin = f"{nuc_label} ({str(row[idx_type]).strip()})"
                    else:
                        origin = nuc_label
                    if not origin:
                        origin = nuc_label

                    dedup_key = (round(e, 4), round(i_pct, 6), kind, origin)
                    if dedup_key in seen_ems:
                        continue
                    seen_ems.add(dedup_key)
                    emissions.append(EmissionRec(e, e_err, i_pct, i_err, kind, origin))

            emissions.sort(key=lambda x: x.energy_kev)
            records[nid] = NuclideRec(
                id=nid,
                source=src_code,
                citation=citation,
                half_life_s=hl_s,
                half_life_err_s=hl_err,
                excitation_kev=ex_kev,
                daughters=daughters,
                emissions=emissions,
            )

    return records, provides_by_id


def fetch_nubase2020_metadata(
    cache_dir: pathlib.Path,
) -> tuple[dict[tuple[int, int], list[tuple[int, float]]], dict[int, dict]]:
    """Fetch NUBASE2020 (Kondev et al., Chin. Phys. C 45, 030001 (2021)) metadata.

    Returns:
      - isomers_by_za: `(Z, A) -> [(isomer_idx, ex_kev), ...]`
      - meta_by_id: `packed_nuclide_id -> {ex_kev, ex_err_kev, me_kev, me_err_kev, jp}`
    """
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
    meta: dict[int, dict] = {}
    for line in text.splitlines():
        if len(line) < 42 or line.startswith("#"):
            continue
        a_str = line[0:3].strip()
        z_str = line[4:7].strip()
        iso_ch = line[7:8].strip()
        if not (a_str.isdigit() and z_str.isdigit() and iso_ch.isdigit()):
            continue
        z, a, iso = int(z_str), int(a_str), int(iso_ch)
        if not (1 <= z <= 118 and a >= z and 0 <= iso <= 255):
            continue
        me_str = line[18:31].strip().rstrip("#").strip()
        me_err_str = line[31:42].strip().rstrip("#").strip()
        ex_str = line[42:54].strip().rstrip("#").strip() if len(line) >= 54 else ""
        ex_err_str = line[54:65].strip().rstrip("#").strip() if len(line) >= 65 else ""
        jp_raw = line[88:102].strip() if len(line) >= 90 else ""
        # Take the first Jpi token, stripping NUBASE '*' / '#' qualifiers
        jp = jp_raw.split()[0].rstrip("*#") if jp_raw else ""

        me_kev = parse_float(me_str)
        me_err_kev = clean_unc(parse_float(me_err_str))
        ex_kev = 0.0 if iso == 0 else parse_float(ex_str)
        ex_err_kev = math.nan if iso == 0 else clean_unc(parse_float(ex_err_str))

        nid = pack_nuclide_id(z, a, iso)
        meta[nid] = {
            "ex_kev": ex_kev,
            "ex_err_kev": ex_err_kev,
            "me_kev": me_kev,
            "me_err_kev": me_err_kev,
            "jp": jp,
        }
        if iso > 0 and math.isfinite(ex_kev) and ex_kev >= 0.0:
            isomers.setdefault((z, a), []).append((iso, ex_kev))
    return isomers, meta


def parse_nist_val_unc(cell: str) -> tuple[float, float]:
    """Parse NIST NCNR table cell such as '3835.(9.)', '0.3326', '5333.(7.)', '1.91(2)'."""
    s = re.sub(r"<[^>]+>", "", cell).strip()
    if not s or s in {"---", "-"}:
        return math.nan, math.nan
    s = s.replace("(+/-)", "").strip()
    m = re.match(r"^([+-]?\d+(?:\.\d*)?)\s*\(\s*(\d+(?:\.\d*)?)\s*\)$", s)
    if m:
        val_s, unc_s = m.group(1), m.group(2)
        val = float(val_s)
        if "." in unc_s:
            unc = float(unc_s)
        elif "." in val_s and not val_s.endswith("."):
            decimals = len(val_s.split(".")[1])
            unc = int(unc_s) * (10.0 ** (-decimals))
        else:
            unc = float(unc_s)
        return val, unc
    m2 = re.match(r"^([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)", s)
    if m2:
        return float(m2.group(1)), math.nan
    return math.nan, math.nan


def load_nist_thermal_cs(
    cache_dir: pathlib.Path,
    gs_records: dict[int, NuclideRec],
) -> dict[int, tuple[float, float, float, float]]:
    """Load 2200 m/s thermal neutron absorption & bound scattering cross sections (barns)
    from NIST NCNR (V. F. Sears, Neutron News 3(3):26-37, 1992).

    Returns `packed_nuclide_id -> (abs_b, abs_err_b, scatt_b, scatt_err_b)`.
    """
    html_path = cache_dir / "thermal_cs" / "nist_n_lengths.html"
    if not html_path.is_file():
        return {}
    text = html_path.read_text(encoding="utf-8", errors="replace")

    mono_map: dict[int, int] = {}
    by_z: dict[int, list[tuple[float, int]]] = {}
    for nid, rec in gs_records.items():
        if math.isfinite(rec.natural_abundance_pct) and rec.natural_abundance_pct > 0.0:
            by_z.setdefault(nid >> 24, []).append((rec.natural_abundance_pct, nid))
    for z, items in by_z.items():
        items.sort(reverse=True)
        if items[0][0] >= 99.9:
            mono_map[z] = items[0][1]

    out: dict[int, tuple[float, float, float, float]] = {}
    for row_html in text.split("<tr>"):
        cells = row_html.split("<td>")[1:]
        if len(cells) < 8:
            continue
        iso_tok = re.sub(r"<[^>]+>", "", cells[0]).strip()
        conc_tok = re.sub(r"<[^>]+>", "", cells[1]).strip()
        scatt, scatt_err = parse_nist_val_unc(cells[6])
        abs_xs, abs_err = parse_nist_val_unc(cells[7])
        if not (math.isfinite(abs_xs) or math.isfinite(scatt)):
            continue

        m = re.match(r"^(\d+)([A-Za-z]{1,2})$", iso_tok)
        if m:
            a = int(m.group(1))
            z = SYM_TO_Z.get(m.group(2).lower())
            if z is None or a < z:
                continue
            nid = pack_nuclide_id(z, a, 0)
            out[nid] = (abs_xs, abs_err, scatt, scatt_err)
        elif re.match(r"^[A-Za-z]{1,2}$", iso_tok) and conc_tok == "100":
            z = SYM_TO_Z.get(iso_tok.lower())
            if z is not None and z in mono_map:
                out.setdefault(mono_map[z], (abs_xs, abs_err, scatt, scatt_err))
    return out


def load_iaea_fission_yields(cache_dir: pathlib.Path) -> list[FissionYieldRec]:
    """Load IAEA LiveChart cumulative & independent fission product yields from `.cache/iaea/fy/`."""
    fy_dir = cache_dir / "fy"
    if not fy_dir.is_dir():
        return []

    out: list[FissionYieldRec] = []
    seen: set[tuple[int, int, int, int]] = set()
    spec_cols = {
        FY_CUMULATIVE: [
            (SPEC_THERMAL, "cumulative_thermal_fy", "unc_ct"),
            (SPEC_FAST, "cumulative_fast_fy", "unc_cf"),
            (SPEC_HIGH_ENERGY, "cumulative_14mev_fy", "unc_c14"),
        ],
        FY_INDEPENDENT: [
            (SPEC_THERMAL, "independent_thermal_fy", "unc_it"),
            (SPEC_FAST, "independent_fast_fy", "unc_if"),
            (SPEC_HIGH_ENERGY, "independent_14mev_fy", "unc_i14"),
        ],
    }

    for kind, prefix in ((FY_CUMULATIVE, "cumulative_fy"), (FY_INDEPENDENT, "independent_fy")):
        for p_code in FY_PARENTS:
            csv_path = fy_dir / f"{prefix}_{p_code}.csv"
            if not csv_path.is_file():
                continue
            text = csv_path.read_text(encoding="utf-8", errors="replace")
            for row in csv.DictReader(io.StringIO(text)):
                zp_s = (row.get("z_parent") or "").strip()
                ap_s = (row.get("a_parent") or "").strip()
                zd_s = (row.get("z_daughter") or "").strip()
                ad_s = (row.get("a_daughter") or "").strip()
                lvl_s = (row.get("daughter_level_idx") or "0").strip()
                if not (zp_s.isdigit() and ap_s.isdigit() and zd_s.isdigit() and ad_s.isdigit()):
                    continue
                zp, ap, zd, ad = int(zp_s), int(ap_s), int(zd_s), int(ad_s)
                lvl = int(lvl_s) if lvl_s.isdigit() else 0
                if not (1 <= zp <= 118 and ap >= zp and 1 <= zd <= 118 and ad >= zd and 0 <= lvl <= 255):
                    continue
                parent_id = pack_nuclide_id(zp, ap, 0)
                product_id = pack_nuclide_id(zd, ad, lvl)
                for spec, val_col, unc_col in spec_cols[kind]:
                    val = parse_float(row.get(val_col))
                    if not (math.isfinite(val) and val > 0.0):
                        continue
                    err = clean_unc(parse_float(row.get(unc_col)))
                    key = (parent_id, kind, spec, product_id)
                    if key in seen:
                        continue
                    seen.add(key)
                    out.append(FissionYieldRec(parent_id, product_id, kind, spec, val, err))

    out.sort(key=lambda r: (r.parent_id, r.kind, r.spectrum, r.product_id))
    return out


def parse_endf6_float(field: str) -> float:
    s = field.strip()
    if not s:
        return 0.0
    for idx in range(1, len(s)):
        if s[idx] in "+-" and s[idx - 1] not in "eEdD":
            return float(s[:idx].replace("D", "e").replace("d", "e") + "e" + s[idx:])
    return float(s.replace("D", "e").replace("d", "e"))


def load_endf_sfy_zip(
    sfy_zip: pathlib.Path,
    allowed_nuclide_ids: set[int] | None = None,
) -> list[FissionYieldRec]:
    """Load ENDF/B-VIII.0 Spontaneous Fission Yields (`MF=8, MT=454` Independent and
    `MF=8, MT=459` Cumulative) from `ENDF-B-VIII.0_sfy.zip`.
    """
    out: list[FissionYieldRec] = []
    seen: set[tuple[int, int, int, int]] = set()
    with zipfile.ZipFile(sfy_zip) as zf:
        for name in sorted(zf.namelist()):
            if not name.endswith(".endf") or "sfy-" not in name:
                continue
            txt = zf.read(name).decode("latin1")
            for mt_code, fy_kind in ((" 8454", FY_INDEPENDENT), (" 8459", FY_CUMULATIVE)):
                rows = [line for line in txt.splitlines() if len(line) >= 75 and line[70:75] == mt_code]
                if len(rows) < 3:
                    continue
                za_parent = int(round(parse_endf6_float(rows[0][0:11])))
                zp, ap = za_parent // 1000, za_parent % 1000
                if not (1 <= zp <= 118 and ap >= zp):
                    continue
                parent_id = pack_nuclide_id(zp, ap, 0)
                if allowed_nuclide_ids is not None and parent_id not in allowed_nuclide_ids:
                    continue
                nfp = int(rows[1][55:66])
                floats: list[float] = []
                for line in rows[2:]:
                    for col in range(0, 66, 11):
                        if len(floats) >= 4 * nfp:
                            break
                        chunk = line[col : col + 11]
                        if chunk.strip():
                            floats.append(parse_endf6_float(chunk))
                for idx in range(0, min(len(floats), 4 * nfp) - 3, 4):
                    zafp = int(round(floats[idx]))
                    fps = int(round(floats[idx + 1]))
                    yld = floats[idx + 2]
                    dy = clean_unc(floats[idx + 3])
                    if not (math.isfinite(yld) and yld >= 1e-12):
                        continue
                    zd, ad = zafp // 1000, zafp % 1000
                    if not (1 <= zd <= 118 and ad >= zd and 0 <= fps <= 255):
                        continue
                    product_id = pack_nuclide_id(zd, ad, fps)
                    if allowed_nuclide_ids is not None and product_id not in allowed_nuclide_ids:
                        continue
                    key = (parent_id, fy_kind, SPEC_SPONTANEOUS, product_id)
                    if key in seen:
                        continue
                    seen.add(key)
                    out.append(FissionYieldRec(parent_id, product_id, fy_kind, SPEC_SPONTANEOUS, yld, dy))
    out.sort(key=lambda r: (r.parent_id, r.kind, r.spectrum, r.product_id))
    return out


def parse_iaea_decay_rads(
    z: int,
    a: int,
    g_csv: str,
    a_csv: str,
    bm_csv: str,
    bp_csv: str,
    e_csv: str,
    ground_mass: tuple[float, float],
    nubase_isomers: list[tuple[int, float]] | None = None,
) -> dict[int, NuclideRec]:
    """Parse IAEA `decay_rads` CSVs (g, a, bm, bp, e) for one (Z, A) into ground + isomer records."""
    by_level: dict[tuple[float, str], dict] = {}

    def ensure_bucket(
        p_en: float,
        p_shift: str,
        hl_s: float,
        hl_err: float,
        authors: str,
        cutoff: str,
        d_mode: str,
        d_br: float,
        dz_s: str,
        dn_s: str,
    ) -> dict:
        if not math.isfinite(p_en) or p_en < 0.0:
            p_en = 0.0
        lvl_en = 0.0 if p_en < 0.01 else round(p_en, 1)
        shift = p_shift.strip().upper()
        # A ground state cannot undergo isomeric transition (IT) to itself;
        # if both p_energy and p_energy_shift are missing on an IT row, bucket it as an isomer.
        if lvl_en == 0.0 and not shift and d_mode.strip().upper() == "IT":
            shift = "IT"
        lvl_key = (lvl_en, shift)
        bucket = by_level.setdefault(
            lvl_key,
            {
                "hl_s": hl_s,
                "hl_err": hl_err,
                "authors": authors,
                "cutoff": cutoff,
                "branches": {},
                "emissions": [],
                "seen_ems": set(),
            },
        )
        if not math.isfinite(bucket["hl_s"]) and math.isfinite(hl_s):
            bucket["hl_s"] = hl_s
            bucket["hl_err"] = hl_err
        d_id = 0
        if dz_s.isdigit() and dn_s.isdigit():
            dz, dn = int(dz_s), int(dn_s)
            if 1 <= dz <= 118 and (dz + dn) >= dz:
                d_id = pack_nuclide_id(dz, dz + dn, 0)
        if d_mode and (d_mode, d_id) not in bucket["branches"]:
            bucket["branches"][(d_mode, d_id)] = max(d_br, 0.0) if math.isfinite(d_br) else 0.0
        return bucket

    def add_emission(bucket: dict, e: float, e_err: float, i: float, i_err: float, kind: int, origin: str) -> None:
        if not (math.isfinite(e) and e > 0.0 and math.isfinite(i) and i > 0.0):
            return
        dedup_key = (round(e, 4), round(i, 6), kind, origin)
        if dedup_key in bucket["seen_ems"]:
            return
        bucket["seen_ems"].add(dedup_key)
        bucket["emissions"].append(EmissionRec(e, e_err, i, i_err, kind, origin))

    def ingest_ga(text: str, is_alpha: bool) -> None:
        lines = text.splitlines()
        if len(lines) < 2 or "," not in lines[0]:
            return
        for row in csv.DictReader(io.StringIO(text)):
            e = parse_float(row.get("energy"))
            i = parse_float(row.get("intensity"))
            if not (math.isfinite(e) and e > 0.0 and math.isfinite(i) and i > 0.0):
                continue
            dz_s = (row.get("d_z") or "").strip()
            dn_s = (row.get("d_n") or "").strip()
            bucket = ensure_bucket(
                parse_float(row.get("p_energy"), 0.0),
                (row.get("p_energy_shift") or "").strip(),
                parse_float(row.get("half_life_sec")),
                clean_unc(parse_float(row.get("unc_hls"))),
                (row.get("ensdf_authors") or "").strip(),
                (row.get("ensdf_publication_cut-off") or "").strip(),
                (row.get("decay") or "").strip(),
                parse_float(row.get("decay_%"), 0.0),
                dz_s,
                dn_s,
            )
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
            add_emission(bucket, e, e_err, i, i_err, kind, origin)

    def ingest_beta(text: str, is_plus: bool) -> None:
        lines = text.splitlines()
        if len(lines) < 2 or "," not in lines[0]:
            return
        rows = list(csv.reader(io.StringIO(text)))
        hdr = rows[0]
        # Note: `unc_me` appears twice in IAEA bm/bp CSV headers, so map unique tail columns by last index
        col = {name: idx for idx, name in enumerate(hdr)}
        idx_mean = 0
        idx_unc_mean = 1
        idx_ib = col.get("intensity_beta", 2)
        idx_unc_ib = col.get("unc_ib", 3)
        idx_max = col.get("max_energy", -1)
        idx_eec = col.get("energy_ec", -1)
        idx_pe = col.get("p_energy", -1)
        idx_pes = col.get("p_energy_shift", -1)
        idx_hls = col.get("half_life_sec", -1)
        idx_uhls = col.get("unc_hls", -1)
        idx_dec = col.get("decay", -1)
        idx_dpct = col.get("decay_%", -1)
        idx_dz = col.get("d_z", -1)
        idx_dn = col.get("d_n", -1)
        idx_auth = col.get("ensdf_authors", -1)
        idx_cut = col.get("ensdf_publication_cut-off", -1)

        def cell(r: list[str], idx: int) -> str:
            return r[idx].strip() if 0 <= idx < len(r) else ""

        for r in rows[1:]:
            if len(r) < 6:
                continue
            i = parse_float(cell(r, idx_ib))
            if not (math.isfinite(i) and i > 0.0):
                continue
            # Use endpoint energy (max_energy for B-; energy_ec - 1022 keV for B+), falling back to mean_energy
            if not is_plus and idx_max >= 0:
                e = parse_float(cell(r, idx_max))
                e_err = clean_unc(parse_float(cell(r, idx_max + 1)))
                if not (math.isfinite(e) and e > 0.0):
                    e = parse_float(cell(r, idx_mean))
                    e_err = clean_unc(parse_float(cell(r, idx_unc_mean)))
            else:
                e_ec = parse_float(cell(r, idx_eec)) if idx_eec >= 0 else math.nan
                if math.isfinite(e_ec) and e_ec > 1022.0:
                    e = e_ec - 1021.9979
                    e_err = clean_unc(parse_float(cell(r, idx_eec + 1)))
                else:
                    e = parse_float(cell(r, idx_mean))
                    e_err = clean_unc(parse_float(cell(r, idx_unc_mean)))
            i_err = clean_unc(parse_float(cell(r, idx_unc_ib)))
            bucket = ensure_bucket(
                parse_float(cell(r, idx_pe), 0.0),
                cell(r, idx_pes),
                parse_float(cell(r, idx_hls)),
                clean_unc(parse_float(cell(r, idx_uhls))),
                cell(r, idx_auth),
                cell(r, idx_cut),
                cell(r, idx_dec),
                parse_float(cell(r, idx_dpct), 0.0),
                cell(r, idx_dz),
                cell(r, idx_dn),
            )
            add_emission(
                bucket,
                e,
                e_err,
                i,
                i_err,
                EM_BETA_PLUS if is_plus else EM_BETA_MINUS,
                f"{SYMBOLS[z - 1]}-{a}",
            )

    def ingest_electrons(text: str) -> None:
        lines = text.splitlines()
        if len(lines) < 2 or "," not in lines[0]:
            return
        for row in csv.DictReader(io.StringIO(text)):
            e = parse_float(row.get("energy"))
            i = parse_float(row.get("intensity"))
            if not (math.isfinite(e) and e > 0.0 and math.isfinite(i) and i > 0.0):
                continue
            dz_s = (row.get("d_z") or "").strip()
            dn_s = (row.get("d_n") or "").strip()
            bucket = ensure_bucket(
                parse_float(row.get("p_energy"), 0.0),
                (row.get("p_energy_shift") or "").strip(),
                parse_float(row.get("half_life_sec")),
                clean_unc(parse_float(row.get("unc_hls"))),
                (row.get("ensdf_authors") or "").strip(),
                (row.get("ensdf_publication_cut-off") or "").strip(),
                (row.get("decay") or "").strip(),
                parse_float(row.get("decay_%"), 0.0),
                dz_s,
                dn_s,
            )
            e_err = clean_unc(parse_float(row.get("unc_en")))
            i_err = clean_unc(parse_float(row.get("unc_i")))
            etype = (row.get("type") or "").strip().upper()
            shell = (row.get("shell") or "").strip()
            d_sym = (row.get("d_symbol") or "").strip() or SYMBOLS[z - 1]
            kind = EM_AUGER if etype == "AU" else EM_CONVERSION_ELECTRON
            origin = f"{d_sym} ({shell})" if shell else d_sym
            add_emission(bucket, e, e_err, i, i_err, kind, origin)

    ingest_ga(g_csv, is_alpha=False)
    if a_csv:
        ingest_ga(a_csv, is_alpha=True)
    if bm_csv:
        ingest_beta(bm_csv, is_plus=False)
    if bp_csv:
        ingest_beta(bp_csv, is_plus=True)
    if e_csv:
        ingest_electrons(e_csv)

    out: dict[int, NuclideRec] = {}
    isomer_levels = sorted(k for k in by_level.keys() if k != (0.0, ""))
    level_to_isomer: dict[tuple[float, str], int] = {(0.0, ""): 0}
    used_isomers: set[int] = set()

    # Match excited parent levels with known numerical energy to official NUBASE2020 isomer indices first
    if nubase_isomers:
        for lvl_key in isomer_levels:
            lvl, shift = lvl_key
            if shift or lvl <= 0.0:
                continue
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
                level_to_isomer[lvl_key] = best_iso
                used_isomers.add(best_iso)

    # Fallback sequential numbering for any unmatched or shifted (0+X, 0+Y) excited levels
    next_iso = 1
    for lvl_key in isomer_levels:
        if lvl_key in level_to_isomer:
            continue
        while next_iso in used_isomers:
            next_iso += 1
        if next_iso <= 255:
            level_to_isomer[lvl_key] = next_iso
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
            if d_id != nid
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


def apply_evaluated_isomer_branches(records: dict[int, NuclideRec]) -> None:
    """Fix ground-state-only decay links for isomer-feeding parents and unfold
    any metastable daughter emissions that DDEP pre-baked onto the parent.

    Ensures dynamic Bateman evolution (`DecayDb::evolve`) and decay-chain graphs
    model metastable daughter ingrowth accurately without double-counting photons.
    """

    def set_branches(parent_name: str, specs: list[tuple[str, float, str]]) -> NuclideRec | None:
        pid = parse_nuclide_name(parent_name)
        rec = records.get(pid) if pid is not None else None
        if rec is None:
            return None
        new_branches: list[BranchRec] = []
        for d_name, br_pct, mode in specs:
            did = parse_nuclide_name(d_name)
            if did is not None and did in records:
                new_branches.append(BranchRec(daughter_id=did, branching_pct=br_pct, mode=mode))
        if new_branches:
            rec.daughters = new_branches
        return rec

    # 1. Cs-137 -> Ba-137m (94.7% B-) + Ba-137 (5.3% B-).
    # Cs-137 itself is a pure beta- emitter; move Ba-137m IT CE/Auger lines onto Ba-137m
    # (rescaled by 1 / 0.947 per Ba-137m decay) and remove folded Ba-137m photons from Cs-137.
    cs137 = set_branches("Cs-137", [("Ba-137m", 94.7, "B-"), ("Ba-137", 5.3, "B-")])
    ba137m_id = parse_nuclide_name("Ba-137m")
    ba137m = records.get(ba137m_id) if ba137m_id is not None else None
    if cs137 is not None and ba137m is not None:
        ba_seen = {
            (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
            for em in ba137m.emissions
        }
        for em in cs137.emissions:
            if em.kind in (EM_CONVERSION_ELECTRON, EM_AUGER):
                scaled_i = em.intensity_pct / 0.947
                scaled_err = (em.intensity_err_pct / 0.947) if math.isfinite(em.intensity_err_pct) else math.nan
                key = (round(em.energy_kev, 4), round(scaled_i, 6), em.kind, em.origin)
                if key not in ba_seen:
                    ba_seen.add(key)
                    ba137m.emissions.append(
                        EmissionRec(em.energy_kev, em.energy_err_kev, scaled_i, scaled_err, em.kind, em.origin)
                    )
        ba137m.emissions.sort(key=lambda x: x.energy_kev)
        cs137.emissions = [em for em in cs137.emissions if em.kind == EM_BETA_MINUS]

    # 2. Parents whose prompt photon tables in DDEP/ENSDF do NOT fold the isomer's photons,
    #    but whose decay branch target omitted the metastable isomer.
    set_branches("Th-234", [("Pa-234m", 100.0, "B-")])
    set_branches("I-135", [("Xe-135m", 16.5, "B-"), ("Xe-135", 83.5, "B-")])
    set_branches("Ce-144", [("Pr-144m", 1.78, "B-"), ("Pr-144", 98.22, "B-")])

    # 3. Parents where DDEP folded specific metastable IT gamma lines onto the parent.
    zr95 = set_branches("Zr-95", [("Nb-95m", 1.08, "B-"), ("Nb-95", 98.92, "B-")])
    if zr95 is not None:
        zr95.emissions = [
            em for em in zr95.emissions if not (em.kind == EM_GAMMA and abs(em.energy_kev - 235.69) < 0.1)
        ]

    mo99 = set_branches("Mo-99", [("Tc-99m", 87.6, "B-"), ("Tc-99", 12.4, "B-")])
    tc99m_id = parse_nuclide_name("Tc-99m")
    tc99m = records.get(tc99m_id) if tc99m_id is not None else None
    if mo99 is not None:
        unfolded_mo99: list[EmissionRec] = []
        for em in mo99.emissions:
            if em.kind == EM_GAMMA and abs(em.energy_kev - 140.511) < 0.05:
                # Replace transient-equilibrium folded 89.6% with prompt Mo-99 direct feeding (4.72%)
                unfolded_mo99.append(EmissionRec(em.energy_kev, em.energy_err_kev, 4.72, 0.25, em.kind, em.origin))
            elif em.kind == EM_GAMMA and abs(em.energy_kev - 142.68) < 0.05:
                continue
            elif em.kind == EM_XRAY and tc99m is not None:
                # Subtract transient-equilibrium Tc-99m X-ray contribution (ratio = 0.876 * T1/(T1 - T2) = 0.9638)
                tc_x = next(
                    (tx.intensity_pct for tx in tc99m.emissions if tx.kind == EM_XRAY and abs(tx.energy_kev - em.energy_kev) < 0.05),
                    0.0,
                )
                rem = em.intensity_pct - 0.9638 * tc_x
                if rem > 0.02:
                    unfolded_mo99.append(EmissionRec(em.energy_kev, em.energy_err_kev, rem, em.intensity_err_pct, em.kind, em.origin))
            else:
                unfolded_mo99.append(em)
        mo99.emissions = unfolded_mo99

    cd109 = set_branches("Cd-109", [("Ag-109m", 100.0, "EC")])
    if cd109 is not None:
        cd109.emissions = [
            em for em in cd109.emissions if not (em.kind == EM_GAMMA and abs(em.energy_kev - 88.03) < 0.1)
        ]

    pd109 = set_branches("Pd-109", [("Ag-109m", 100.0, "B-")])
    if pd109 is not None:
        pd109.emissions = [
            em for em in pd109.emissions if not (em.kind == EM_GAMMA and abs(em.energy_kev - 88.03) < 0.1)
        ]

    sn113 = set_branches("Sn-113", [("In-113m", 100.0, "EC")])
    in113m_id = parse_nuclide_name("In-113m")
    in113m = records.get(in113m_id) if in113m_id is not None else None
    if sn113 is not None:
        unfolded_sn113: list[EmissionRec] = []
        for em in sn113.emissions:
            if em.kind == EM_GAMMA and abs(em.energy_kev - 391.70) < 0.1:
                continue
            if em.kind == EM_XRAY and in113m is not None:
                in_x = next(
                    (ix.intensity_pct for ix in in113m.emissions if ix.kind == EM_XRAY and abs(ix.energy_kev - em.energy_kev) < 0.06),
                    0.0,
                )
                rem = em.intensity_pct - in_x
                if rem > 0.02:
                    unfolded_sn113.append(EmissionRec(em.energy_kev, em.energy_err_kev, rem, em.intensity_err_pct, em.kind, em.origin))
            else:
                unfolded_sn113.append(em)
        sn113.emissions = unfolded_sn113

    zr89 = set_branches("Zr-89", [("Y-89m", 99.13, "B+EC"), ("Y-89", 0.87, "B+EC")])
    if zr89 is not None:
        zr89.emissions = [
            em for em in zr89.emissions if not (em.kind == EM_GAMMA and abs(em.energy_kev - 908.97) < 0.1)
        ]

    fe52 = set_branches("Fe-52", [("Mn-52m", 100.0, "B+EC")])
    if fe52 is not None:
        fe52.emissions = [
            em for em in fe52.emissions if not (em.kind == EM_GAMMA and abs(em.energy_kev - 377.75) < 0.1)
        ]


def populate_reverse_parents(records: dict[int, NuclideRec]) -> None:
    """Rebuild `parents` for every nuclide from all directed `daughters` links."""
    parent_map: dict[int, dict[int, float]] = {}
    for nid, rec in records.items():
        for br in rec.daughters:
            if br.daughter_id != 0 and br.daughter_id != nid:
                d_map = parent_map.setdefault(br.daughter_id, {})
                d_map[nid] = max(d_map.get(nid, 0.0), br.branching_pct)
    for nid, rec in records.items():
        pmap = parent_map.get(nid)
        rec.parents = (
            [ParentRec(parent_id=pid, branching_pct=br) for pid, br in sorted(pmap.items())]
            if pmap
            else []
        )


def serialize_nucdb(
    records: dict[int, NuclideRec],
    fission_yields: list[FissionYieldRec],
) -> bytes:
    """Serialize records and fission yields into zlib-compressed NUCDB002 binary format."""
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
    fy_buf = bytearray()

    branch_count = 0
    parent_count = 0
    em_count = 0

    for nid in sorted_ids:
        rec = records[nid]
        cit_off, cit_len = intern(rec.citation)
        jp_off, jp_len = intern(rec.spin_parity)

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
                "<IBBHIHI28dIHIHII",
                rec.id,
                rec.source,
                0,  # flags
                cit_len,
                cit_off,
                jp_len,
                jp_off,
                rec.half_life_s,
                rec.half_life_err_s,
                rec.atomic_mass_u,
                rec.atomic_mass_err_u,
                rec.specific_activity,
                rec.specific_activity_err,
                rec.excitation_kev,
                rec.excitation_err_kev,
                rec.mass_excess_kev,
                rec.mass_excess_err_kev,
                rec.binding_per_nucleon_kev,
                rec.binding_per_nucleon_err_kev,
                rec.natural_abundance_pct,
                rec.natural_abundance_err_pct,
                rec.q_beta_minus_kev,
                rec.q_beta_minus_err_kev,
                rec.q_alpha_kev,
                rec.q_alpha_err_kev,
                rec.q_ec_kev,
                rec.q_ec_err_kev,
                rec.s_n_kev,
                rec.s_n_err_kev,
                rec.s_p_kev,
                rec.s_p_err_kev,
                rec.thermal_abs_barns,
                rec.thermal_abs_err_barns,
                rec.thermal_scatt_barns,
                rec.thermal_scatt_err_barns,
                d_start,
                d_len,
                p_start,
                p_len,
                e_start,
                e_len,
            )
        )

    for fy in fission_yields:
        fy_buf.extend(
            struct.pack(
                "<IIBBdd",
                fy.parent_id,
                fy.product_id,
                fy.kind,
                fy.spectrum,
                fy.yield_fraction,
                fy.yield_err,
            )
        )

    header = MAGIC + struct.pack(
        "<IIIIII",
        len(sorted_ids),
        branch_count,
        parent_count,
        em_count,
        len(fission_yields),
        len(str_buf),
    )
    raw = (
        bytes(header)
        + bytes(str_buf)
        + bytes(nuc_buf)
        + bytes(branch_buf)
        + bytes(parent_buf)
        + bytes(em_buf)
        + bytes(fy_buf)
    )
    return zlib.compress(raw, level=9)


def sync_rust_tables(nuclide_src_dir: pathlib.Path, combined: dict[int, NuclideRec]) -> None:
    """Update Nuclide/src/nuclidedata/{half_life,atomic_mass}.rs from the combined dataset."""
    index_rs = (nuclide_src_dir / "nuclidedata" / "index.rs").read_text(encoding="utf-8")
    sym_idx_block = index_rs.split("pub const SYMBOL_INDEX")[1]
    tuples = [(int(s), int(lo), int(hi)) for s, lo, hi in re.findall(r"\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", sym_idx_block)]
    assert len(tuples) == 118, f"Expected 118 SYMBOL_INDEX entries, got {len(tuples)}"

    # Parse existing arrays so we preserve fallback values where IAEA/DDEP has NaN
    def parse_f64_array(path: pathlib.Path) -> list[float]:
        txt = path.read_text(encoding="utf-8")
        after_eq = txt[txt.index("=") + 1 :]
        body = after_eq[after_eq.index("[") + 1 : after_eq.rindex("]")]
        vals = []
        for tok in body.split(","):
            t = tok.strip().removesuffix("f64").strip()
            if not t:
                continue
            if t == "f64::INFINITY":
                vals.append(math.inf)
            else:
                vals.append(float(t))
        return vals

    hl_path = nuclide_src_dir / "nuclidedata" / "half_life.rs"
    am_path = nuclide_src_dir / "nuclidedata" / "atomic_mass.rs"
    hl_vals = parse_f64_array(hl_path)
    am_vals = parse_f64_array(am_path)
    assert len(hl_vals) == 3585 and len(am_vals) == 3585

    hl_updated = 0
    am_updated = 0
    for z_idx, (start, a_min, a_max) in enumerate(tuples):
        z = z_idx + 1
        for a in range(a_min, a_max + 1):
            slot = start + (a - a_min)
            nid = pack_nuclide_id(z, a, 0)
            rec = combined.get(nid)
            if rec is None:
                continue
            if math.isinf(rec.half_life_s) or (math.isfinite(rec.half_life_s) and rec.half_life_s > 0.0):
                hl_vals[slot] = rec.half_life_s
                hl_updated += 1
            if math.isfinite(rec.atomic_mass_u) and rec.atomic_mass_u > 0.0:
                am_vals[slot] = rec.atomic_mass_u
                am_updated += 1

    def format_f64_table(name: str, vals: list[float], per_line: int) -> str:
        lines = ["#[allow(clippy::approx_constant)]", "#[rustfmt::skip]", f"pub(crate) static {name}: [f64; {len(vals)}] = ["]
        for i in range(0, len(vals), per_line):
            chunk = vals[i : i + per_line]
            rendered = ", ".join("f64::INFINITY" if math.isinf(v) else f"{v!r}f64" for v in chunk)
            lines.append(f"    {rendered},")
        lines.append("];\n")
        return "\n".join(lines)

    hl_path.write_text(format_f64_table("HALF_LIFE", hl_vals, 6), encoding="utf-8")
    am_path.write_text(format_f64_table("ATOMIC_MASS", am_vals, 6), encoding="utf-8")
    print(f"    Synced Rust tables: updated {hl_updated}/3585 half-lives and {am_updated}/3585 atomic masses.", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Build .nucdb datasets for Iridium/Nuclide")
    parser.add_argument("--cache-dir", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent / ".cache" / "iaea")
    parser.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent.parent / "Nuclide" / "data")
    parser.add_argument("--lnhb-dir", type=pathlib.Path, default=None)
    parser.add_argument("--lnhb-git-repo", type=pathlib.Path, default=None)
    parser.add_argument("--lnhb-git-ref", type=str, default="testing")
    parser.add_argument("--ddep-nucdb", type=pathlib.Path, default=None, help="Existing NUCDB001 ddep.nucdb to preserve DDEP records from")
    parser.add_argument("--base-nucdb", type=pathlib.Path, default=None, help="Existing NUCDB002 all.nucdb to use as base (skips IAEA network fetches)")
    parser.add_argument("--ndata-dir", type=pathlib.Path, default=None, help="Directory with ndata/{ddep,ensdf,icrp107}/*.json evaluations to overlay")
    parser.add_argument("--ndata-only", action="store_true", help="Downsize all.nucdb to include ONLY nuclides present in --ndata-dir (filtering fission yields and reverse parents accordingly)")
    parser.add_argument("--endf-sfy-zip", type=pathlib.Path, default=None, help="Path to ENDF-B-VIII.0_sfy.zip to embed spontaneous fission product yields")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--skip-iaea-rads", action="store_true", help="Only build ground_states + DDEP (fast mode)")
    parser.add_argument("--sync-tables", action="store_true", help="Sync Nuclide/src/nuclidedata/{half_life,atomic_mass}.rs")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    if args.base_nucdb is not None:
        print(f"1/5 Loading base NUCDB002 from {args.base_nucdb}...", flush=True)
        combined, fission_yields = load_full_nucdb(args.base_nucdb)
        print(f"    Loaded {len(combined)} nuclides and {len(fission_yields):,} fission yields.", flush=True)
    else:
        print("1/5 Loading IAEA LiveChart ground_states & NUBASE2020 metadata...", flush=True)
        gs_records, query_list = load_iaea_ground_states(args.cache_dir)
        nubase_isomers, nubase_meta = fetch_nubase2020_metadata(args.cache_dir)
        print(f"    Loaded {len(gs_records)} ground states and {sum(len(v) for v in nubase_isomers.values())} NUBASE2020 isomer levels.", flush=True)

        print("2/5 Loading LNHB/DDEP records...", flush=True)
        if args.lnhb_dir is not None or args.lnhb_git_repo is not None:
            ddep_records = load_lnhb_records(args.lnhb_dir, args.lnhb_git_repo, args.lnhb_git_ref)
        elif args.ddep_nucdb is not None:
            ddep_records = load_ddep_from_nucdb(args.ddep_nucdb)
        else:
            existing_all = args.out_dir / "all.nucdb"
            ddep_records = load_ddep_from_nucdb(existing_all) if existing_all.is_file() else {}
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

        combined = dict(gs_records)
        iaea_supplement: dict[int, list[EmissionRec]] = {}

        if not args.skip_iaea_rads:
            print(f"3/5 Parsing IAEA decay_rads (g, a, bm, bp, e) for {len(query_list)} nuclides ({args.workers} workers)...", flush=True)
            t0 = time.monotonic()

            def fetch_one(item: tuple[int, int, str, bool, bool, bool, bool]) -> tuple[int, int, str, str, str, str, str]:
                z, a, code, f_a, f_bm, f_bp, f_e = item
                g_csv = fetch_iaea_cached(args.cache_dir / "g", code, f"fields=decay_rads&nuclides={code}&rad_types=g")
                a_csv = fetch_iaea_cached(args.cache_dir / "a", code, f"fields=decay_rads&nuclides={code}&rad_types=a") if f_a else ""
                bm_csv = fetch_iaea_cached(args.cache_dir / "bm", code, f"fields=decay_rads&nuclides={code}&rad_types=bm") if f_bm else ""
                bp_csv = fetch_iaea_cached(args.cache_dir / "bp", code, f"fields=decay_rads&nuclides={code}&rad_types=bp") if f_bp else ""
                e_csv = fetch_iaea_cached(args.cache_dir / "e", code, f"fields=decay_rads&nuclides={code}&rad_types=e") if f_e else ""
                return z, a, g_csv, a_csv, bm_csv, bp_csv, e_csv

            done = 0
            with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
                for z, a, g_csv, a_csv, bm_csv, bp_csv, e_csv in pool.map(fetch_one, query_list):
                    done += 1
                    if done % 400 == 0 or done == len(query_list):
                        dt = time.monotonic() - t0
                        print(f"    Progress: {done}/{len(query_list)} ({dt:.1f}s)", flush=True)
                    gs_id = pack_nuclide_id(z, a, 0)
                    gs = gs_records.get(gs_id)
                    mass_pair = (gs.atomic_mass_u, gs.atomic_mass_err_u) if gs else (math.nan, math.nan)
                    parsed = parse_iaea_decay_rads(
                        z, a, g_csv, a_csv, bm_csv, bp_csv, e_csv, mass_pair, nubase_isomers.get((z, a))
                    )
                    for nid, rec in parsed.items():
                        if nid in combined and not rec.daughters:
                            rec.daughters = combined[nid].daughters
                        if nid in combined and not math.isfinite(rec.half_life_s):
                            rec.half_life_s = combined[nid].half_life_s
                            rec.half_life_err_s = combined[nid].half_life_err_s
                        # Save beta/CE/Auger lines so DDEP nuclides also get supplemented with them
                        supp = [em for em in rec.emissions if em.kind in (EM_BETA_MINUS, EM_BETA_PLUS, EM_CONVERSION_ELECTRON, EM_AUGER)]
                        if supp:
                            iaea_supplement[nid] = supp
                        combined[nid] = rec

        # Overlay DDEP (highest priority for gamma/X-ray/alpha/annihilation), supplemented with IAEA bm/bp/e
        for nid, rec in ddep_records.items():
            if nid in iaea_supplement:
                seen_ems = {
                    (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
                    for em in rec.emissions
                }
                for em in iaea_supplement[nid]:
                    key = (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
                    if key not in seen_ems:
                        seen_ems.add(key)
                        rec.emissions.append(em)
                rec.emissions.sort(key=lambda x: x.energy_kev)
            combined[nid] = rec

        print("4/5 Enriching metadata, NIST thermal cross sections & IAEA fission yields...", flush=True)
        nist_cs = load_nist_thermal_cs(args.cache_dir, gs_records)
        fission_yields = load_iaea_fission_yields(args.cache_dir)

        for nid, rec in combined.items():
            gs = gs_records.get(nid)
            if gs is not None:
                rec.excitation_kev = 0.0
                rec.excitation_err_kev = math.nan
                rec.mass_excess_kev = gs.mass_excess_kev
                rec.mass_excess_err_kev = gs.mass_excess_err_kev
                rec.binding_per_nucleon_kev = gs.binding_per_nucleon_kev
                rec.binding_per_nucleon_err_kev = gs.binding_per_nucleon_err_kev
                rec.natural_abundance_pct = gs.natural_abundance_pct
                rec.natural_abundance_err_pct = gs.natural_abundance_err_pct
                rec.q_beta_minus_kev = gs.q_beta_minus_kev
                rec.q_beta_minus_err_kev = gs.q_beta_minus_err_kev
                rec.q_alpha_kev = gs.q_alpha_kev
                rec.q_alpha_err_kev = gs.q_alpha_err_kev
                rec.q_ec_kev = gs.q_ec_kev
                rec.q_ec_err_kev = gs.q_ec_err_kev
                rec.s_n_kev = gs.s_n_kev
                rec.s_n_err_kev = gs.s_n_err_kev
                rec.s_p_kev = gs.s_p_kev
                rec.s_p_err_kev = gs.s_p_err_kev
                if gs.spin_parity:
                    rec.spin_parity = gs.spin_parity
            nm = nubase_meta.get(nid)
            if nm is not None:
                if (nid & 0xFF) != 0 and math.isfinite(nm["ex_kev"]):
                    rec.excitation_kev = nm["ex_kev"]
                    rec.excitation_err_kev = nm["ex_err_kev"]
                if not math.isfinite(rec.mass_excess_kev) and math.isfinite(nm["me_kev"]):
                    rec.mass_excess_kev = nm["me_kev"]
                    rec.mass_excess_err_kev = nm["me_err_kev"]
                if not rec.spin_parity and nm["jp"]:
                    rec.spin_parity = nm["jp"]
            cs = nist_cs.get(nid)
            if cs is not None:
                rec.thermal_abs_barns, rec.thermal_abs_err_barns, rec.thermal_scatt_barns, rec.thermal_scatt_err_barns = cs

    if args.ndata_dir is not None:
        print(f"    Overlaying ndata evaluations from {args.ndata_dir}...", flush=True)
        ndata_records, provides_by_id = load_ndata_records(args.ndata_dir)
        replaced = 0
        added = 0
        for nid, nrec in ndata_records.items():
            prev = combined.get(nid)
            gs = combined.get(nid & ~0xFF)
            if prev is not None:
                replaced += 1
                # Preserve half-life if ndata omitted it
                if not (math.isinf(nrec.half_life_s) or (math.isfinite(nrec.half_life_s) and nrec.half_life_s > 0.0)):
                    nrec.half_life_s = prev.half_life_s
                    nrec.half_life_err_s = prev.half_life_err_s
                # Preserve enriched atomic/nuclear metadata & cross sections
                nrec.atomic_mass_u = prev.atomic_mass_u
                nrec.atomic_mass_err_u = prev.atomic_mass_err_u
                if not math.isfinite(nrec.excitation_kev):
                    nrec.excitation_kev = prev.excitation_kev
                    nrec.excitation_err_kev = prev.excitation_err_kev
                elif math.isfinite(prev.excitation_err_kev) and abs(nrec.excitation_kev - prev.excitation_kev) < 1.0:
                    nrec.excitation_err_kev = prev.excitation_err_kev
                nrec.mass_excess_kev = prev.mass_excess_kev
                nrec.mass_excess_err_kev = prev.mass_excess_err_kev
                nrec.binding_per_nucleon_kev = prev.binding_per_nucleon_kev
                nrec.binding_per_nucleon_err_kev = prev.binding_per_nucleon_err_kev
                nrec.natural_abundance_pct = prev.natural_abundance_pct
                nrec.natural_abundance_err_pct = prev.natural_abundance_err_pct
                nrec.q_beta_minus_kev = prev.q_beta_minus_kev
                nrec.q_beta_minus_err_kev = prev.q_beta_minus_err_kev
                nrec.q_alpha_kev = prev.q_alpha_kev
                nrec.q_alpha_err_kev = prev.q_alpha_err_kev
                nrec.q_ec_kev = prev.q_ec_kev
                nrec.q_ec_err_kev = prev.q_ec_err_kev
                nrec.s_n_kev = prev.s_n_kev
                nrec.s_n_err_kev = prev.s_n_err_kev
                nrec.s_p_kev = prev.s_p_kev
                nrec.s_p_err_kev = prev.s_p_err_kev
                nrec.thermal_abs_barns = prev.thermal_abs_barns
                nrec.thermal_abs_err_barns = prev.thermal_abs_err_barns
                nrec.thermal_scatt_barns = prev.thermal_scatt_barns
                nrec.thermal_scatt_err_barns = prev.thermal_scatt_err_barns
                nrec.spin_parity = prev.spin_parity
                # Preserve decay branches if ndata has none
                if not nrec.daughters and prev.daughters:
                    nrec.daughters = prev.daughters
                # For sources that don't provide charged-particle emissions (e.g. DDEP),
                # preserve beta-/beta+/CE/Auger emissions from the base record.
                prov = provides_by_id.get(nid, set())
                supp_kinds: set[int] = set()
                if "beta-" not in prov:
                    supp_kinds.add(EM_BETA_MINUS)
                if "beta+" not in prov:
                    supp_kinds.add(EM_BETA_PLUS)
                if "ce" not in prov:
                    supp_kinds.add(EM_CONVERSION_ELECTRON)
                if "auger" not in prov:
                    supp_kinds.add(EM_AUGER)
                if supp_kinds:
                    seen_ems = {
                        (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
                        for em in nrec.emissions
                    }
                    for em in prev.emissions:
                        if em.kind in supp_kinds:
                            key = (round(em.energy_kev, 4), round(em.intensity_pct, 6), em.kind, em.origin)
                            if key not in seen_ems:
                                seen_ems.add(key)
                                nrec.emissions.append(em)
                    nrec.emissions.sort(key=lambda x: x.energy_kev)
            else:
                added += 1
                if gs is not None:
                    nrec.atomic_mass_u = gs.atomic_mass_u
                    nrec.atomic_mass_err_u = gs.atomic_mass_err_u

            # Recompute specific activity from updated half-life and atomic mass
            nrec.specific_activity, nrec.specific_activity_err = compute_specific_activity(
                nrec.half_life_s, nrec.half_life_err_s, nrec.atomic_mass_u, nrec.atomic_mass_err_u
            )
            combined[nid] = nrec

        if args.ndata_only:
            ndata_ids = set(ndata_records.keys())
            dropped = len(combined) - len(ndata_ids)
            combined = {nid: rec for nid, rec in combined.items() if nid in ndata_ids}
            fission_yields = [
                fy for fy in fission_yields
                if fy.parent_id in ndata_ids and fy.product_id in ndata_ids
            ]
            print(f"    Downsized to ndata-only: kept {len(combined)} nuclides (dropped {dropped}), {len(fission_yields):,} fission yields.", flush=True)

        # Clear reverse parents so populate_reverse_parents rebuilds them from updated daughters
        for rec in combined.values():
            rec.parents = []
        print(f"    Overlaid {len(ndata_records)} ndata nuclides ({replaced} replaced, {added} added).", flush=True)

    apply_evaluated_isomer_branches(combined)
    populate_reverse_parents(combined)

    if args.endf_sfy_zip is not None:
        sfy_recs = load_endf_sfy_zip(args.endf_sfy_zip, set(combined.keys()))
        fission_yields = [fy for fy in fission_yields if fy.spectrum != SPEC_SPONTANEOUS]
        fission_yields.extend(sfy_recs)
        fission_yields.sort(key=lambda r: (r.parent_id, r.kind, r.spectrum, r.product_id))
        print(f"    Embedded {len(sfy_recs):,} ENDF/B-VIII.0 spontaneous fission yields.", flush=True)

    print("5/5 Serializing unified all.nucdb (NUCDB002)...", flush=True)
    all_blob = serialize_nucdb(combined, fission_yields)
    all_path = args.out_dir / "all.nucdb"
    all_path.write_bytes(all_blob)
    total_ems = sum(len(r.emissions) for r in combined.values())
    isomer_count = sum(1 for nid in combined if (nid & 0xFF) != 0)
    cs_count = sum(1 for r in combined.values() if math.isfinite(r.thermal_abs_barns))
    print(
        f"    Wrote {all_path} ({len(all_blob):,} bytes, {len(combined)} nuclides "
        f"[{isomer_count} isomers], {total_ems:,} emissions, {cs_count} thermal CS, {len(fission_yields):,} fission yields)",
        flush=True,
    )

    if args.sync_tables:
        sync_rust_tables(args.out_dir.parent / "src", combined)
    return 0


if __name__ == "__main__":
    sys.exit(main())
