#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pair_verdict.py - physical binary vs optical alignment for a Gaia DR4 pair.
Combines Nugent 2022 + the amateur 3-step filter + JDSO Vol 22 No 4 (Oct 2026),
with strict pass criteria: pairs must pass distance and proper-motion gates to
be kept (no PM rescue override, no RUWE veto over resolved depth separations,
and questionable/unconfirmed pairs are skipped).
Optional: triggered, point-lookup-only NSS / resolved-pair context from gaiadr4
(schema-grounded in dr4_schema_slice.md; see NSS_* constants). Diagnostics only.
"""

import sys
import math
import os
import threading
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.utils.exceptions import AstropyWarning
from astroquery.gaia import Gaia

warnings.filterwarnings("ignore", category=AstropyWarning)
warnings.filterwarnings("ignore", category=u.UnitsWarning)

TARGET_TABLE = "gaiadr4.gaia_source"
# DR4: teff_gspphot is now "teff" (aliased so the rest of the script is unchanged).
# non_single_star and duplicated_source are fetched separately (fetch_flags).
COLUMNS = (
    "source_id, ra, dec, parallax, parallax_error, "
    "pmra, pmdec, pmra_error, pmdec_error, "
    "radial_velocity, radial_velocity_error, "
    "phot_g_mean_mag, bp_rp, teff AS teff_gspphot, "
    "ruwe"
)

AU_PER_PC = 206265.0
KMS_PER_MASYR_PC = 4.74047e-3   # km/s per (mas/yr * pc)

PLX_PRECHECK_LOW_MAS = 0.5
PLX_PRECHECK_MID_MAS = 1.0
REGIME_3D_PC = 150.0
PLX_PCT_LIMIT = 15.0
PLX_ABS_FLOOR_MAS = 0.4
SEP_TIGHT_AU = 2000.0
SEP_CPM_AU = 15000.0
SEP_WIDE_AU = 20000.0
# JDSO 22(4)/El-Badry: absolute bound ceiling on projected separation = min(1 pc, Jacobi radius)
SEP_ABS_CEILING_AU = 206265.0   # 1 pc
JACOBI_COEF_PC = 1.35           # r_J = 1.35 * Mtot^(1/3) pc
# JDSO 22(4)/El-Badry: close pairs (<4") have underestimated parallax errors -> b=6 sigma, else b=3
SIGMA_B_FAR = 3.0
SIGMA_B_CLOSE = 6.0
SIGMA_CLOSE_SEP_ARCSEC = 4.0
# JDSO 22(4)/El-Badry 2025: inflate errors for 1.25 < RUWE <= 1.4 (future Gaia release redefines RUWE)
RUWE_INFLATE_LO = 1.25
RUWE_INFLATE_FACTOR = 2.0
# El-Badry Keplerian orbit allowance: dV_orb = 2.1 km/s * (s/1000 AU)^(-1/2)
DV_ORB_COEF = 2.1
VT_GOLD = 1.5
VT_CPM = 3.0
VT_KEEP = 5.0
VT_GATE = 4.0
VT_HARD_REJECT = 10.0
NUGENT_LARGE_ERR_PC = 2.5
RUWE_LIMIT = 1.4
RVS_BLEND_SEP = 5.0
CLOSE_PAIR_SEP = 1.5

# --- Optional NSS / resolved-pair lookups (grounded in dr4_schema_slice.md) ---
# Only tables/columns that appear verbatim in the attached schema slice are used.
# Deliberately NOT implemented (absent from the slice -> unverified / TODO):
#   - non_single_star / flags / subtype / physical_flags bit meanings
#   - *_supp vs main-table precedence (both origins reported, none adopted)
#   - gaiadr4.optical_pairs (slice returned 0 columns -> join key unverified)
#   - gaiadr4.nss_multiplicity, nss_masses(_supp), nss_vim_fl,
#     nss_acceleration_astro(_supp), nss_multiple_orbits(_supp),
#     nss_non_linear_spectro, nss_orbital_alternative_validation_criteria_*
#     (present in the slice but out of scope under the 2-query cap)
NSS_LOOKUP_ENV = "GAIA_PAIR_NSS_LOOKUP"
NSS_QUERY_SOFT_TIMEOUT_S = 60.0  # watchdog only; Gaia.launch_job has no per-call timeout
NSS_MAX_QUERIES = 2              # hard cap per pair/run
NSS_MAX_ROWS = 25                # client-side bound; point predicates already bound rows
NSS_PAIR_TABLES = ("gaiadr4.nss_resolved_pair", "gaiadr4.nss_resolved_pair_supp")
NSS_PAIR_COLUMNS = (
    "solution_id, solution_type, source_id, source_id_secondary, "
    "separation, separation_au, parallax, parallax_error, position_angle, "
    "total_mass_from_separation_au, chi2_with_astrometric_jitter, "
    "gof_with_astrometric_jitter, physical_flags, "
    "significance_of_additional_parameters, curvature_relative_motion_significance, "
    "delta_bic_not_retained_models, n_outliers"
)
# Table choice for the single-source solution probe is heuristic: the slice has
# no non_single_star-bit -> solution-table mapping, so this is NOT a precedence rule.
NSS_SOLUTION_TABLES = ("gaiadr4.nss_two_body_orbit", "gaiadr4.nss_two_body_orbit_supp")
NSS_SOLUTION_COLUMNS = (
    "solution_id, solution_type, subtype, source_id, period, period_error, "
    "eccentricity, semi_major_axis, semi_major_axis_error, inclination, "
    "arg_periastron, t_periastron, rv_used, astrometric_n_good_obs_al, "
    "astrometric_n_obs_al, significance, gof"
)
_NSS_CACHE = {}                  # keyed by (id1, id2); populated once per pair


def _valid(x):
    return x is not None and not (isinstance(x, float) and math.isnan(x))


def _v(x, default=0.0):
    return float(x) if _valid(x) else default


def get_user_input():
    if len(sys.argv) >= 3:
        p_id, s_id = sys.argv[1].strip(), sys.argv[2].strip()
    else:
        print("\n--- Gaia DR4 Pair Verdict (Nugent 2022 + 3-Step + JDSO 22(4)) ---")
        p_id = input("Enter PRIMARY DR4 source_id:   ").strip()
        s_id = input("Enter SECONDARY DR4 source_id: ").strip()
    if not p_id or not s_id:
        sys.exit("Error: Both IDs required.")
    if p_id == s_id:
        sys.exit("Error: Identical IDs entered.")
    try:
        return int(p_id), int(s_id)
    except ValueError:
        sys.exit("Error: Source IDs must be integers.")


def fetch_flags(id1, id2):
    """One indexed query for the NSS bit flag and duplicated_source (no nss_* scans)."""
    query = (
        "SELECT f.source_id, f.non_single_star, a.duplicated_source "
        "FROM gaiadr4.all_source_flags AS f "
        "JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = f.source_id "
        f"WHERE f.source_id IN ({id1}, {id2})"
    )
    try:
        flags = {}
        for row in Gaia.launch_job(query).get_results():
            nss, dup = row["non_single_star"], row["duplicated_source"]
            raw = 0 if np.ma.is_masked(nss) else int(nss)
            flags[int(row["source_id"])] = {
                # bits 1/2/4 = astrometric/spectroscopic/eclipsing, as in DR3
                "non_single_star": raw & 7,
                # higher bits (resolved pair) are NOT an inner companion
                "nss_resolved": bool(raw & 8),
                "duplicated_source": False if np.ma.is_masked(dup) else bool(dup),
            }
        return flags
    except Exception as e:
        print(f"Flag query failed, NSS/duplicate checks skipped: {e}")
        return {}


def _nss_lookup_enabled():
    return os.environ.get(NSS_LOOKUP_ENV, "1").strip().lower() not in ("0", "false", "no", "off")


def _nss_flagged(d):
    """non_single_star > 0 only; bit meanings are absent from the slice (unverified)."""
    val = d.get("non_single_star")
    return _valid(val) and int(val) > 0


def _clean_cell(val):
    if val is None or np.ma.is_masked(val):
        return None
    if isinstance(val, np.ndarray) and val.ndim > 0:
        return [_clean_cell(v) for v in val]
    if isinstance(val, u.Quantity):
        return float(val.value)
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if isinstance(val, (int, np.integer)):
        return int(val)
    if isinstance(val, bytes):
        return val.decode("utf-8", "replace")
    if isinstance(val, str):
        return val
    try:
        return float(val)
    except (TypeError, ValueError):
        return str(val)


def _run_nss_query(sql):
    """One guarded synchronous TAP query.

    Returns a list of row dicts ([] for a valid empty result) or None if the
    query errored or hit the soft watchdog. Never raises, never retries, never
    loops over tables. The watchdog thread cannot cancel the HTTP request, but it
    guarantees analyze_pair() is reached.
    """
    box = {}

    def _work():
        try:
            tbl = Gaia.launch_job(sql).get_results()
            rows = [{c: _clean_cell(r[c]) for c in tbl.colnames} for r in tbl]
            box["rows"] = rows[:NSS_MAX_ROWS]
        except Exception as exc:  # TAP timeouts / service errors degrade to "no NSS data"
            box["error"] = exc

    worker = threading.Thread(target=_work, daemon=True)
    worker.start()
    worker.join(NSS_QUERY_SOFT_TIMEOUT_S)
    if worker.is_alive():
        print(f"[!] NSS lookup exceeded {NSS_QUERY_SOFT_TIMEOUT_S:.0f}s soft deadline -> skipped.")
        return None
    if "error" in box:
        print(f"[!] NSS lookup failed -> skipped ({box['error']}).")
        return None
    return box.get("rows", [])


def _nss_pair_query(id1, id2):
    # table_origin is a query-local literal alias (0=main, 1=_supp), not a schema column.
    keys = f"source_id IN ({id1}, {id2}) OR source_id_secondary IN ({id1}, {id2})"
    return (
        f"SELECT 0 AS table_origin, {NSS_PAIR_COLUMNS} FROM {NSS_PAIR_TABLES[0]} WHERE {keys} "
        f"UNION ALL "
        f"SELECT 1 AS table_origin, {NSS_PAIR_COLUMNS} FROM {NSS_PAIR_TABLES[1]} WHERE {keys}"
    )


def _nss_solution_query(id1, id2):
    keys = f"source_id IN ({id1}, {id2})"
    return (
        f"SELECT 0 AS table_origin, {NSS_SOLUTION_COLUMNS} FROM {NSS_SOLUTION_TABLES[0]} WHERE {keys} "
        f"UNION ALL "
        f"SELECT 1 AS table_origin, {NSS_SOLUTION_COLUMNS} FROM {NSS_SOLUTION_TABLES[1]} WHERE {keys}"
    )


def nss_lookup_trigger(d1, d2, sep_arcsec):
    """Explicit triggers only; no queries here. Separation gate reuses SIGMA_CLOSE_SEP_ARCSEC."""
    trig = []
    if _nss_flagged(d1) or _nss_flagged(d2):
        trig.append("non_single_star>0")
    r1, r2 = _v(d1.get("ruwe"), 1.0), _v(d2.get("ruwe"), 1.0)
    if r1 > RUWE_LIMIT or r2 > RUWE_LIMIT:
        trig.append(f"RUWE>{RUWE_LIMIT:g}")
    if _valid(sep_arcsec) and sep_arcsec < SIGMA_CLOSE_SEP_ARCSEC:
        trig.append(f"rho<{SIGMA_CLOSE_SEP_ARCSEC:g}\"")
    return trig


def get_nss_context(id1, id2, d1, d2, sep_arcsec):
    """Optional NSS context: at most NSS_MAX_QUERIES point lookups, cached per (id1, id2).

    Always returns a dict (neutral on failure) so main() always reaches analyze_pair().
    """
    key = (int(id1), int(id2))
    if key in _NSS_CACHE:
        return _NSS_CACHE[key]
    ctx = {"enabled": False, "triggered_by": [], "queries": 0,
           "pair_rows": [], "solution_rows": [], "notes": []}
    _NSS_CACHE[key] = ctx
    if not _nss_lookup_enabled():
        ctx["notes"].append(f"disabled via {NSS_LOOKUP_ENV}=0")
        return ctx
    ctx["triggered_by"] = nss_lookup_trigger(d1, d2, sep_arcsec)
    if not ctx["triggered_by"]:
        ctx["notes"].append("no trigger (non_single_star=0, RUWE<=limit, rho>=4\") -> NSS queries skipped")
        return ctx
    ctx["enabled"] = True
    rows = _run_nss_query(_nss_pair_query(id1, id2))
    ctx["queries"] += 1
    if rows is None:
        ctx["notes"].append("resolved-pair lookup failed/skipped (TAP error or soft timeout)")
        return ctx
    ctx["pair_rows"] = rows
    # Second (final) query only when the pair tables are empty and a star is NSS-flagged.
    if not ctx["pair_rows"] and (_nss_flagged(d1) or _nss_flagged(d2)):
        rows = _run_nss_query(_nss_solution_query(id1, id2))
        ctx["queries"] += 1
        if rows is None:
            ctx["notes"].append("solution probe failed/skipped (TAP error or soft timeout)")
        else:
            ctx["solution_rows"] = rows
    return ctx

def _fmt(x, spec=".3f"):
    if isinstance(x, list):
        return "[" + ", ".join(_fmt(v, spec) for v in x) + "]"
    return "nan" if x is None else format(x, spec)

def print_nss_diagnostics(ctx, sep_arcsec):
    """Diagnostics/caveats only - never feeds or overrides the verdict branches."""
    nan = float("nan")
    print("\n" + "=" * 72)
    print("OPTIONAL NSS / RESOLVED-PAIR CONTEXT (gaiadr4; diagnostics only)")
    print("=" * 72)
    if not ctx.get("enabled"):
        for note in ctx.get("notes") or ["not triggered"]:
            print(f"  [i] {note}")
        return
    pair_origin = {0: NSS_PAIR_TABLES[0], 1: NSS_PAIR_TABLES[1]}
    sol_origin = {0: NSS_SOLUTION_TABLES[0], 1: NSS_SOLUTION_TABLES[1]}
    print(f"  triggers      : {', '.join(ctx.get('triggered_by', [])) or 'none'}")
    print(f"  queries issued: {ctx.get('queries', 0)} (cap {NSS_MAX_QUERIES})")
    if ctx.get("pair_rows"):
        print(f"\n  Resolved-pair rows ({len(ctx['pair_rows'])}):")
        for r in ctx["pair_rows"]:
            line = (f"    - {pair_origin.get(r.get('table_origin'), 'unknown table')} | "
                    f"solution_type={r.get('solution_type')} | "
                    f"ids {r.get('source_id')}/{r.get('source_id_secondary')}")
            if _valid(r.get("separation")):
                line += f" | separation={r['separation']:.4f} mas"
                if _valid(sep_arcsec):
                    line += f" (measured rho={sep_arcsec:.4f}\" = {1000.0 * sep_arcsec:.4f} mas)"
            print(line)
            print(f"      separation_au={_v(r.get('separation_au'), nan):,.0f} AU | "
                  f"parallax={_v(r.get('parallax'), nan):.5f} +/- {_v(r.get('parallax_error'), nan):.5f} mas | "
                  f"total_mass={_v(r.get('total_mass_from_separation_au'), nan):.2f} Msun | "
                  f"PA={_v(r.get('position_angle'), nan):.2f} deg")
            print(f"      chi2_jit={_fmt(r.get('chi2_with_astrometric_jitter'))} | "
                  f"gof_jit={_fmt(r.get('gof_with_astrometric_jitter'))} | "
                  f"delta_bic={_fmt(r.get('delta_bic_not_retained_models'))} | "
                  f"n_outliers={r.get('n_outliers')}")
            print(f"      physical_flags={r.get('physical_flags')} (raw) | "
                  f"sig_add_params={_fmt(r.get('significance_of_additional_parameters'))} | "
                  f"curvature_sig={_fmt(r.get('curvature_relative_motion_significance'))}")
    else:
        print("\n  Resolved-pair tables: no rows for this ID pair "
              "(checked source_id and source_id_secondary in main and _supp).")
    if ctx.get("solution_rows"):
        print(f"\n  Solution-probe rows ({len(ctx['solution_rows'])}):")
        for r in ctx["solution_rows"]:
            print(f"    - {sol_origin.get(r.get('table_origin'), 'unknown table')} | "
                  f"solution_type={r.get('solution_type')} | subtype={r.get('subtype')} (raw) | "
                  f"source_id={r.get('source_id')} | rv_used={r.get('rv_used')} (raw)")
            print(f"      period={_v(r.get('period'), nan):.6g} +/- {_v(r.get('period_error'), nan):.3g} d | "
                  f"e={_v(r.get('eccentricity'), nan):.3f} | "
                  f"a={_v(r.get('semi_major_axis'), nan):.4f} mas | "
                  f"i={_v(r.get('inclination'), nan):.2f} deg | "
                  f"n_AL={r.get('astrometric_n_good_obs_al')}/{r.get('astrometric_n_obs_al')}")
    for note in ctx.get("notes", []):
        print(f"  [!] {note}")
    print("  Caveats: raw values only; bit meanings of non_single_star/flags/subtype/physical_flags")
    print("  are NOT in the schema slice (unverified); *_supp vs main precedence is not documented")
    print("  there, so both origins are reported and none adopted; gaiadr4.optical_pairs returned")
    print("  0 columns in the slice (join key unverified) -> optical-pair lookup is TODO, not queried.")


def fetch_pair_data(id1, id2):
    print("\n... Fetching raw data from Gaia DR4 ...")
    query = f"SELECT {COLUMNS} FROM {TARGET_TABLE} WHERE source_id IN ({id1}, {id2})"
    try:
        job = Gaia.launch_job(query)
        results = job.get_results()
        if len(results) < 2:
            return None, None

        def clean_row(row):
            data = {}
            for col in results.colnames:
                val = row[col]
                if np.ma.is_masked(val):
                    data[col] = np.nan
                elif isinstance(val, u.Quantity):
                    data[col] = float(val.value)
                elif isinstance(val, (bool, np.bool_)):
                    data[col] = bool(val)
                elif isinstance(val, (int, np.integer)):
                    data[col] = int(val)
                else:
                    data[col] = float(val)
            return data

        rows_by_id = {int(row["source_id"]): row for row in results}
        if id1 not in rows_by_id or id2 not in rows_by_id:
            return None, None
        flags = fetch_flags(id1, id2)
        d1, d2 = clean_row(rows_by_id[id1]), clean_row(rows_by_id[id2])
        d1.update(flags.get(id1, {}))
        d2.update(flags.get(id2, {}))
        return d1, d2
    except Exception as e:
        print(f"Query Error: {e}")
        return None, None


def decode_nss(nss_val):
    if not _valid(nss_val) or int(nss_val) == 0:
        return "0 (single-star solution)"
    code = int(nss_val)
    labels = []
    if code & 1:
        labels.append("Astrometric Binary")
    if code & 2:
        labels.append("Spectroscopic Binary (SB)")
    if code & 4:
        labels.append("Eclipsing Binary")
    return f"{code} ({', '.join(labels)})"


def print_raw_data(label, s):
    print(f"\n--- {label} raw Gaia DR4 data ---")
    print(f"  source_id : {s['source_id']}")
    print(f"  RA/Dec    : {s['ra']:.6f}, {s['dec']:.6f} deg")
    print(f"  parallax  : {s['parallax']:.5f} +/- {_v(s['parallax_error']):.5f} mas")
    print(f"  pm        : RA {s['pmra']:.3f} +/- {_v(s['pmra_error']):.3f}, "
          f"Dec {s['pmdec']:.3f} +/- {_v(s['pmdec_error']):.3f} mas/yr")
    if _valid(s.get("radial_velocity")):
        print(f"  RV        : {s['radial_velocity']:.2f} +/- {_v(s.get('radial_velocity_error')):.2f} km/s")
    else:
        print("  RV        : not available")
    g = f"{s['phot_g_mean_mag']:.3f}" if _valid(s.get("phot_g_mean_mag")) else "N/A"
    t = f"{s['teff_gspphot']:.0f} K" if _valid(s.get("teff_gspphot")) else "N/A"
    print(f"  G mag/Teff: {g} / {t}")
    print(f"  RUWE      : {_v(s.get('ruwe'), 1.0):.3f}")
    if "non_single_star" in s:
        print(f"  non_single_star: {decode_nss(s['non_single_star'])}")
        if s.get("nss_resolved"):
            print("  [i] Also flagged in DR4 resolved-pair results (not counted as an inner companion).")
        if s["non_single_star"] and not _valid(s.get("parallax")):
            print("  [!] No parallax in gaia_source: known DR4 issue for some NSS solutions;")
            print("      the value may be in the nss_* tables.")
    else:
        print("  non_single_star: not checked (flag query failed)")
    if s.get("duplicated_source"):
        print("  duplicated_source: True (possible close-pair processing issue)")


def estimate_mass(gmag, d_pc):
    if not _valid(gmag) or d_pc <= 0:
        return 1.0
    M_G = gmag - 5.0 * math.log10(d_pc) + 5.0
    L = 10.0 ** (0.4 * (4.67 - M_G))
    if L < 0.03:
        m = (L / 0.23) ** (1.0 / 2.3)
    elif L < 16.0:
        m = L ** 0.25
    else:
        m = (L / 1.4) ** (1.0 / 3.5)
    return min(max(m, 0.08), 25.0)


def kepler_period_yr(a_au, m_tot):
    if a_au <= 0 or m_tot <= 0:
        return float("nan")
    return math.sqrt(a_au ** 3 / m_tot)


def escape_velocity_kms(a_au, m_tot):
    if a_au <= 0 or m_tot <= 0:
        return float("nan")
    return math.sqrt(1774.25 * m_tot / a_au)


def analyze_pair(s1, s2):
    print("\n" + "=" * 72)
    print("STEP-BY-STEP COMBINED ANALYSIS (Nugent 2022 + 3-Step + JDSO 22(4))")
    print("=" * 72)

    c1 = SkyCoord(ra=s1["ra"] * u.deg, dec=s1["dec"] * u.deg, frame="icrs")
    c2 = SkyCoord(ra=s2["ra"] * u.deg, dec=s2["dec"] * u.deg, frame="icrs")
    sep = c1.separation(c2).arcsec
    pa = c1.position_angle(c2).deg
    # JDSO 22(4)/El-Badry: parallax sigma gate is b=6 for rho<4", b=3 otherwise
    b_sig = SIGMA_B_CLOSE if sep < SIGMA_CLOSE_SEP_ARCSEC else SIGMA_B_FAR

    ruwe1, ruwe2 = _v(s1.get("ruwe"), 1.0), _v(s2.get("ruwe"), 1.0)
    high_ruwe = ruwe1 > RUWE_LIMIT or ruwe2 > RUWE_LIMIT
    dup_src = bool(s1.get("duplicated_source") or s2.get("duplicated_source"))
    astrom_corrupt = high_ruwe or sep < CLOSE_PAIR_SEP or dup_src
    # JDSO 22(4)/El-Badry 2025: inflate parallax/PM errors when 1.25 < RUWE <= 1.4 per star
    inf1 = RUWE_INFLATE_FACTOR if (RUWE_INFLATE_LO < ruwe1 <= RUWE_LIMIT) else 1.0
    inf2 = RUWE_INFLATE_FACTOR if (RUWE_INFLATE_LO < ruwe2 <= RUWE_LIMIT) else 1.0
    if inf1 > 1.0 or inf2 > 1.0:
        print(f"[i] RUWE in (1.25, 1.4] -> parallax/PM errors inflated (star1 x{inf1:g}, star2 x{inf2:g}).")
    nss1 = int(s1["non_single_star"]) if _valid(s1.get("non_single_star")) else 0
    nss2 = int(s2["non_single_star"]) if _valid(s2.get("non_single_star")) else 0
    has_nss = nss1 > 0 or nss2 > 0
    has_sb = bool((nss1 & 2) or (nss2 & 2))
    if high_ruwe:
        print(f"\n[!] RUWE > {RUWE_LIMIT} ({ruwe1:.2f}, {ruwe2:.2f}): possible inner subsystem;")
        print("    parallax/PM may be biased. (RUWE ~1 is NEUTRAL for wide pairs.)")
    if has_nss:
        print(f"[!] non_single_star flags: primary {decode_nss(nss1)} | secondary {decode_nss(nss2)}")
        print("    -> possible hierarchical multiple if the pair is physical.")
    if sep < CLOSE_PAIR_SEP:
        print(f"[!] rho = {sep:.3f}\" < 1.5\": close-pair astrometry caution (Nugent p.45).")

    p1, p2 = s1.get("parallax"), s2.get("parallax")
    has_plx = _valid(p1) and _valid(p2) and p1 > 0 and p2 > 0
    if not has_plx:
        print("\n[!] Missing/non-positive parallax -> distance tests impossible.")
        print("FINAL VERDICT: SKIP - INDETERMINATE (insufficient parallax data to confirm physical pair).")
        return "SKIP (indeterminate)"

    e1 = _v(s1.get("parallax_error"), float("nan")) * inf1
    e2 = _v(s2.get("parallax_error"), float("nan")) * inf2
    nsig_ok = _valid(e1) and _valid(e2) and (e1 > 0 or e2 > 0)

    noisy_plx = p1 < PLX_PRECHECK_LOW_MAS or p2 < PLX_PRECHECK_LOW_MAS
    if noisy_plx:
        print(f"\n[!] Pre-check: parallax < {PLX_PRECHECK_LOW_MAS} mas (d > ~2000 pc): Gaia")
        print("    parallaxes too noisy for simple filtering; treat distance tests cautiously.")
    elif p1 < PLX_PRECHECK_MID_MAS or p2 < PLX_PRECHECK_MID_MAS:
        print("\n[i] Pre-check: parallax 0.5-1.0 mas (1000-2000 pc); rely on sigma & PM gates.")

    d1 = 1000.0 / p1
    d2 = 1000.0 / p2
    d1e = d1 * e1 / p1 if _valid(e1) else 0.0
    d2e = d2 * e2 / p2 if _valid(e2) else 0.0
    mean_d = 0.5 * (d1 + d2)
    mean_p = 0.5 * (p1 + p2)

    dplx = abs(p1 - p2)
    pct = 100.0 * dplx / mean_p if mean_p > 0 else float("inf")
    nsig = dplx / math.hypot(e1, e2) if nsig_ok else float("nan")
    tol = max(PLX_ABS_FLOOR_MAS, 0.10 * mean_p)
    tol_pass = dplx < tol

    delta_d = abs(d1 - d2)
    combined_e = d1e + d2e
    overlap = delta_d <= combined_e
    large_err = (d1e >= NUGENT_LARGE_ERR_PC) or (d2e >= NUGENT_LARGE_ERR_PC)

    print("\n[Step 1] Distances (d = 1000/parallax[mas]) and parallax agreement")
    print(f"  Star 1: {d1:.4f} +/- {d1e:.4f} pc   Star 2: {d2:.4f} +/- {d2e:.4f} pc   mean {mean_d:.4f} pc")
    print(f"  |d_plx| = {dplx:.4f} mas = {pct:.2f}% of mean  (<{PLX_PCT_LIMIT:.0f}% rule: "
          f"{'PASS' if pct < PLX_PCT_LIMIT else 'FAIL'})")
    if nsig_ok:
        print(f"  sigma test: {nsig:.2f} sigma  (<{b_sig:.0f}: {'PASS' if nsig < b_sig else 'FAIL'})")
    print(f"  worked-example tolerance: {dplx:.4f} < max(0.4, 10%*mean) = {tol:.4f} mas: "
          f"{'PASS' if tol_pass else 'FAIL'})")
    print(f"  Nugent overlap: |d1-d2| = {delta_d:.4f} pc vs e1+e2 = {combined_e:.4f} pc -> {overlap}")
    if large_err:
        print(f"  [!] Nugent caution: distance uncertainty >= {NUGENT_LARGE_ERR_PC} pc "
              f"(HJ 4487 / STF 1652 / STF 2373 rule): equidistant assumption is weak alone.")
    print("  (never convert d_plx into a fixed AU depth cut at large distance - noise, not physics)")

    proj_au = sep * mean_d
    a_au, b_au = d1 * AU_PER_PC, d2 * AU_PER_PC
    th = math.radians(sep / 3600.0)
    spatial_au = math.sqrt((a_au - b_au) ** 2 + 4.0 * a_au * b_au * math.sin(0.5 * th) ** 2)
    if overlap:
        d_common = max(d1 - d1e, d2 - d2e)
        min_sep_au = sep * d_common
        min_note = "equidistant within parallax errors (Nugent Table 2)"
    else:
        gap_pc = max(0.0, delta_d - combined_e)
        min_sep_au = math.hypot(proj_au, gap_pc * AU_PER_PC)
        min_note = "closest 3D approach allowed by parallax errors (no overlap)"

    print("\n[Step 2] Separations")
    print(f"  rho = {sep:.4f}\"  (PA = {pa:.2f} deg)")
    print(f"  projected  rho*d_mean        : {proj_au:,.0f} AU")
    print(f"  law-of-cosines 3D (nominal) : {spatial_au:,.0f} AU")
    print(f"  minimum possible separation : {min_sep_au:,.0f} AU  [{min_note}]")
    # JDSO 22(4): tiny historical PA/rho change is inconclusive for wide pairs (periods ~1e4-1e6 yr)
    print('  Note: <1" PA/sep change over decades-centuries is inconclusive (wide orbits: P ~ 1e4-1e6 yr).')
    if mean_d > REGIME_3D_PC:
        sig_au = math.hypot(d1e, d2e) * AU_PER_PC
        print(f"  [!] >{REGIME_3D_PC:.0f} pc: parallax noise trap - line-of-sight 1-sigma is")
        print(f"      +/-{sig_au:,.0f} AU; nominal 3D separation is noise, not physics.")

    pm_ok = all(_valid(s.get(k)) for s in (s1, s2) for k in ("pmra", "pmdec"))
    if pm_ok:
        dpmra = s1["pmra"] - s2["pmra"]
        dpmdec = s1["pmdec"] - s2["pmdec"]
        dmu = math.hypot(dpmra, dpmdec)
        mu1 = math.hypot(s1["pmra"], s1["pmdec"])
        mu2 = math.hypot(s2["pmra"], s2["pmdec"])
        rpm = dmu / max(mu1, mu2) if max(mu1, mu2) > 0 else float("nan")
        pa1 = math.degrees(math.atan2(s1["pmra"], s1["pmdec"])) % 360.0
        pa2 = math.degrees(math.atan2(s2["pmra"], s2["pmdec"])) % 360.0
        dpa = min(abs(pa1 - pa2), 360.0 - abs(pa1 - pa2))
        vt = KMS_PER_MASYR_PC * dmu * mean_d
        sa2 = (_v(s1.get("pmra_error")) * inf1) ** 2 + (_v(s2.get("pmra_error")) * inf2) ** 2
        sd2 = (_v(s1.get("pmdec_error")) * inf1) ** 2 + (_v(s2.get("pmdec_error")) * inf2) ** 2
        sig_dmu = (math.sqrt((dpmra ** 2 * sa2 + dpmdec ** 2 * sd2) / dmu ** 2)
                   if dmu > 0 else math.sqrt(0.5 * (sa2 + sd2)))
        vt_err = KMS_PER_MASYR_PC * sig_dmu * mean_d
        print("\n[Step 3] Proper motion / tangential relative velocity (gatekeeper)")
        print(f"  |PM| = {mu1:.3f} / {mu2:.3f} mas/yr toward PA {pa1:.2f} / {pa2:.2f} deg")
        print(f"  vector dPM = {dmu:.4f} +/- {sig_dmu:.4f} mas/yr; rPM = {rpm:.3f}; dir diff = {dpa:.2f} deg")
        print(f"  v_t = 0.00474047 * dPM[mas/yr] * d_mean[pc] = {vt:.3f} +/- {vt_err:.3f} km/s")
        print(f"  tiers: gold <={VT_GOLD}, CPM <{VT_CPM}, keep <{VT_KEEP}, hard reject >{VT_HARD_REJECT} km/s")
    else:
        dmu = mu1 = mu2 = rpm = dpa = vt = float("nan")
        vt_err = 0.0
        print("\n[Step 3] Proper-motion data missing for one or both stars.")

    rv1, rv2 = s1.get("radial_velocity"), s2.get("radial_velocity")
    print("\n[Step 4] Radial velocities (supporting diagnostic ONLY)")
    if _valid(rv1) and _valid(rv2):
        drv = abs(rv1 - rv2)
        print(f"  RV = {rv1:.2f} / {rv2:.2f} km/s -> |dRV| = {drv:.2f} km/s")
        reasons_rv = []
        if has_sb or has_nss or high_ruwe:
            reasons_rv.append("non_single_star/SB/high RUWE (inner orbital wobble)")
        if sep < RVS_BLEND_SEP:
            reasons_rv.append(f"rho = {sep:.2f}\" < 5\" (slitless RVS spectral blending)")
        if reasons_rv:
            print("  [!] RV not trusted here: " + "; ".join(reasons_rv))
        print("  Per Nugent, similar PM/RV alone is NOT proof of binarity; RV never declares optical.")
    else:
        print("  RV not available for both stars (2D gates used).")

    m1 = estimate_mass(s1.get("phot_g_mean_mag"), mean_d)
    m2 = estimate_mass(s2.get("phot_g_mean_mag"), mean_d)
    mtot = m1 + m2
    m_pri = max(m1, m2)
    nouh_sharaf_au = 2500.0 * (m_pri ** 1.54)
    vesc_proj = escape_velocity_kms(proj_au, mtot)
    # JDSO 22(4)/El-Badry: absolute stability ceiling = min(1 pc, Jacobi radius 1.35*Mtot^(1/3) pc), projected only
    r_jacobi_au = JACOBI_COEF_PC * (mtot ** (1.0 / 3.0)) * AU_PER_PC
    sep_ceiling_au = min(SEP_ABS_CEILING_AU, r_jacobi_au)
    print("\n[Step 5] Masses / binding / period (Nugent Eq. [1] & [2])")
    print(f"  rough masses ~ {m1:.2f} + {m2:.2f} = {mtot:.2f} Msun (from absolute G mag)")
    print(f"  Nouh & Sharaf d_max = 2500*M_pri^1.54 ~ {nouh_sharaf_au:,.0f} AU  (Nugent uses 2,000 AU limit)")
    print(f"  v_esc at projected sep: {vesc_proj:.2f} km/s (vs v_t = {vt:.2f} km/s if PM available)")
    print(f"  absolute bound ceiling (projected): min(1 pc, r_J) = {sep_ceiling_au:,.0f} AU "
          f"(r_J = {r_jacobi_au:,.0f} AU)")
    print(f"  Kepler-3 period: {kepler_period_yr(proj_au, mtot):,.0f} yr (projected), "
          f"{kepler_period_yr(spatial_au, mtot):,.0f} yr (nominal 3D)")

    # JDSO 22(4): sigma gate b depends on separation (b_sig); clean resolution = b+2 sigma
    depth_consistent = overlap or (nsig < b_sig if nsig_ok else (pct < PLX_PCT_LIMIT or tol_pass))
    depth_diff = (not overlap) and (nsig >= b_sig if nsig_ok else (pct >= PLX_PCT_LIMIT and not tol_pass))
    clean_depth_diff = (not overlap) and nsig_ok and nsig >= b_sig + 2.0

    sep_tight = (min_sep_au <= SEP_TIGHT_AU) or (proj_au <= SEP_TIGHT_AU)
    sep_wide = (min_sep_au <= SEP_WIDE_AU) or (proj_au <= SEP_WIDE_AU)
    sep_plausible = proj_au <= sep_ceiling_au
    sep_cpm_tier = proj_au <= SEP_CPM_AU

    if pm_ok:
        gold = vt <= VT_GOLD
        cpm_pass = vt < VT_CPM
        keep_pass = vt < VT_KEEP
        # El-Badry/JDSO 22(4) orbit-aware PM gate: pass if v_t <= dV_orb + 2*sigma, dV_orb = 2.1*(s/1000AU)^-0.5 km/s
        dV_orb = DV_ORB_COEF * math.sqrt(1000.0 / proj_au) if proj_au > 0 else float("inf")
        orbital_ok = vt <= dV_orb + 2.0 * vt_err
        bound_like = _valid(vesc_proj) and ((vt <= vesc_proj) or (vt - 2 * vt_err <= vesc_proj))
        hard_fail = (vt > VT_HARD_REJECT) and (vt - 2 * vt_err > VT_KEEP) and (not orbital_ok)
        gate_fail = (vt >= VT_GATE) and (not orbital_ok) and (not bound_like)
    else:
        dV_orb = float("nan")
        gold = cpm_pass = keep_pass = orbital_ok = bound_like = hard_fail = gate_fail = False
    nugent_close = overlap and min_sep_au <= SEP_TIGHT_AU and not large_err

    print("\n" + "=" * 72)
    print("EVIDENCE SUMMARY")
    print("=" * 72)
    print(f"  Distance gate : {'PASS' if depth_consistent else 'FAIL'} "
          f"(overlap={overlap}, {nsig if nsig_ok else float('nan'):.2f} sigma vs b={b_sig:.0f}, {pct:.1f}%)")
    print(f"  Separation    : {'TIGHT <2000 AU' if sep_tight else ('WIDE <20000 AU' if sep_wide else '>20000 AU')} "
          f"(projected {proj_au:,.0f} AU, min {min_sep_au:,.0f} AU, ceiling {sep_ceiling_au:,.0f} AU)")
    if pm_ok:
        print(f"  PM gate       : v_t = {vt:.2f} +/- {vt_err:.2f} km/s, rPM = {rpm:.3f}, "
              f"dV_orb = {dV_orb:.2f} km/s -> "
              f"{'GOLD' if gold else ('KEEP' if keep_pass or orbital_ok else ('HARD FAIL' if hard_fail else 'marginal'))}")
    else:
        print("  PM gate       : no data")

    reasons = []
    # Note: min_sep_au > SEP_WIDE_AU checks Nugent's closest-allowed 3D separation when resolved (> b+2 sigma);
    # sep_ceiling_au is strictly a projected-separation ceiling (never applied to radial depth beyond 150 pc).
    if clean_depth_diff and (min_sep_au > SEP_WIDE_AU or mean_d > REGIME_3D_PC) and not noisy_plx:
        verdict = "SKIP - OPTICAL ALIGNMENT (resolved depth separation)"
        reasons.append(f"Parallaxes cleanly resolved at different depths ({nsig:.1f} sigma >= {b_sig+2:.0f}, {pct:.1f}%, no overlap; "
                       f"min 3D sep {min_sep_au:,.0f} AU). Nugent: distance is the key "
                       "factor - similar PMs do not bind stars parsecs apart (STF 1669AB/STF 1690 rule).")
    elif depth_diff and (min_sep_au > SEP_WIDE_AU or mean_d > REGIME_3D_PC) \
            and (hard_fail or gate_fail) and not noisy_plx:
        verdict = "SKIP - OPTICAL ALIGNMENT (depth + velocity mismatch)"
        reasons.append(f"Distances disagree ({nsig:.1f} sigma >= {b_sig:.0f}, {pct:.1f}%) with min separation {min_sep_au:,.0f} AU, "
                       f"and relative speed v_t = {vt:.2f} km/s fails orbit-aware PM gate.")
    elif pm_ok and hard_fail and not bound_like and not orbital_ok and not nugent_close:
        verdict = "SKIP - OPTICAL FLYBY (high relative velocity)"
        reasons.append(f"v_t = {vt:.2f} km/s > {VT_HARD_REJECT:.0f} km/s (and exceeds dV_orb + 2*sigma); "
                       f"random field stars pass at 20-60 km/s; far above v_esc = {vesc_proj:.2f} km/s at {proj_au:,.0f} AU.")
    elif not sep_plausible and not depth_consistent and pm_ok and (hard_fail or gate_fail) and not noisy_plx:
        verdict = "SKIP - OPTICAL ALIGNMENT (too wide + distances/PM disagree)"
        reasons.append(f"Projected separation {proj_au:,.0f} AU exceeds the bound ceiling min(1 pc, r_J) = {sep_ceiling_au:,.0f} AU, "
                       f"parallaxes disagree ({pct:.1f}%, {nsig:.1f} sigma), and v_t = {vt:.2f} km/s fails PM gate.")
    elif depth_consistent and sep_tight and pm_ok and (gold or keep_pass or orbital_ok or bound_like) \
            and not (large_err and not gold):
        verdict = "KEEP - HIGH PRIORITY (prime physical binary candidate, < 2,000 AU)"
        reasons.append(f"Consistent distance ({pct:.1f}%, {nsig:.2f} sigma), tight separation "
                       f"({min_sep_au:,.0f} AU min / {proj_au:,.0f} AU projected), bound-compatible v_t = {vt:.2f} km/s.")
    elif depth_consistent and sep_wide and pm_ok and (gold or cpm_pass or orbital_ok or bound_like) \
            and not (large_err and not gold):
        tier = "2,000-15,000 AU CPM tier" if sep_cpm_tier else "15,000-20,000 AU"
        verdict = f"KEEP - WIDE CPM / PHYSICAL PAIR ({tier})"
        reasons.append(f"Consistent distance, separation {proj_au:,.0f} AU (beyond Nugent's 2,000 AU orbital limit, "
                       f"so little PA/sep motion expected), co-moving v_t = {vt:.2f} km/s.")
        if large_err:
            reasons.append("Caution: large distance errors - classification rests mainly on co-motion.")
    elif depth_consistent and sep_plausible and not sep_wide and pm_ok and (gold or orbital_ok):
        verdict = "KEEP - ULTRA-WIDE CO-MOVING PAIR (> 20,000 AU)"
        reasons.append(f"Beyond the wide-binary gate but identical distance and v_t = {vt:.2f} km/s: common-origin "
                       "co-moving pair (Jimenez-Esteban regime), not a random optical alignment.")
    else:
        verdict = "SKIP - QUESTIONABLE / UNCONFIRMED (insufficient evidence for physical binarity)"
        if not depth_consistent:
            reasons.append(f"Parallaxes do not agree ({pct:.1f}%, {nsig:.2f} sigma, overlap={overlap}); "
                           "matching PM or elevated RUWE does not override a distance mismatch.")
        elif nugent_close and pm_ok and not gold:
            reasons.append(f"Tight overlap separation ({min_sep_au:,.0f} AU) but elevated v_t = {vt:.2f} km/s "
                           "(fails PM gate; possible flyby or unconfirmed subsystem).")
        elif large_err and overlap:
            reasons.append(f"Parallaxes overlap but distance errors are large (+/-{max(d1e, d2e):.1f} pc): "
                           "equidistant assumption too weak (Nugent HJ 4487 / STF 1652 / STF 2373 rule).")
        else:
            reasons.append("Mixed or insufficient evidence to confirm a physical binary.")

    if astrom_corrupt and verdict.startswith("SKIP"):
        reasons.append("Note: high RUWE / close-pair flag present; Gaia single-star parallax may carry extra uncertainty.")

    print("\n" + "=" * 72)
    print(f"FINAL VERDICT: {verdict}")
    for r in reasons:
        print(f"  - {r}")
    if has_nss or high_ruwe:
        print("  - Multiplicity note: possible hierarchical multiple if physical.")
    print("=" * 72)
    return verdict


def main():
    id1, id2 = get_user_input()
    data1, data2 = fetch_pair_data(id1, id2)
    if data1 and data2:
        print_raw_data("PRIMARY", data1)
        print_raw_data("SECONDARY", data2)
        sep_arcsec = float("nan")
        try:
            sep_arcsec = SkyCoord(
                ra=data1["ra"] * u.deg, dec=data1["dec"] * u.deg, frame="icrs"
            ).separation(
                SkyCoord(ra=data2["ra"] * u.deg, dec=data2["dec"] * u.deg, frame="icrs")
            ).arcsec
        except Exception:
            pass
        try:
            nss_ctx = get_nss_context(id1, id2, data1, data2, sep_arcsec)
        except Exception as exc:
            nss_ctx = {"enabled": False, "notes": [f"NSS context build failed: {exc}"]}
        try:
            print_nss_diagnostics(nss_ctx, sep_arcsec)
        except Exception as exc:
            print(f"  [!] NSS diagnostics failed (ignored): {exc}")
        analyze_pair(data1, data2)
    else:
        print("\nError: Could not retrieve Gaia DR4 data for one or both source IDs.")


if __name__ == "__main__":
    main()