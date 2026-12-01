import sys
import math
import warnings

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.gaia import Gaia
from astropy.utils.exceptions import AstropyWarning

# --- WARNING SUPPRESSION (keep) ---
warnings.filterwarnings("ignore", category=AstropyWarning)
warnings.filterwarnings("ignore", category=u.UnitsWarning)

# =====================================================================
# CONFIGURATION
# =====================================================================
TARGET_TABLE = "gaiadr3.gaia_source"

# Same idea as your original fetch, but with the extra DR3 columns that
# drive the quality flags and the (informational) RV check.
COLUMNS = (
    "source_id, ra, dec, parallax, parallax_error, "
    "pmra, pmdec, pmra_error, pmdec_error, "
    "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
    "ruwe, radial_velocity, radial_velocity_error, non_single_star, "
    "duplicated_source, astrometric_excess_noise, "
    "phot_g_mean_flux_over_error, visibility_periods_used"
)

# ---- Physical constants (unit-safe!) ---------------------------------
# 1 mas at 1 pc = 0.001 AU; 1 AU/yr = 4.74047 km/s  ->  with mu in mas/yr:
VT_MAS = 0.00474047          # km/s per (mas/yr * pc)   <-- NOT 4.74047
AU_PER_PC = 206264.806247    # 1 pc in AU
VESC_CONST = 42.1219         # km/s * sqrt(Msun/AU): escape from 1 Msun at 1 AU

# ---- Thresholds (from the document's 3-step method / cheat sheet) -----
PAR_Z_MAX        = 3.0       # parallax agreement in sigma (pass < 3 sigma)
PAR_PCT_MAX      = 15.0      # percent parallax difference (Test 1)
PAR_ABS_FLOOR    = 0.4       # mas floor in  max(0.4 mas, 10%*mean)  tolerance
PAR_PCT_FLOOR    = 0.10
PAR_SNR_HARD     = 10.0      # parallax/parallax_error below this -> distance unreliable
PAR_SNR_WARN     = 20.0
PAR_ABS_WARN_MAS = 0.5       # doc pre-check: P > 0.5..1.0 mas (beyond ~1000-2000 pc)

SEP_PRIME_AU     = 2000.0    # tight pairs, detectable orbital motion (WDS astrometry)
SEP_WIDE_AU      = 15000.0   # wide CPM physical pairs
SEP_MAX_AU       = 20000.0   # hard upper for "physical candidate"
JACOBI_PC_APPROX = 1.9       # rough tidal-stability scale (doc: 1.89 pc)

VT_STRONG        = 2.0       # km/s, gold standard for wide pairs
VT_KEEP          = 5.0       # km/s, keep threshold
VT_CLOSE_OK      = 8.0       # km/s, only if separation < 2000 AU (orbital speed)
VT_REJECT        = 10.0      # km/s, reject as optical above this
PM_Z_MAX         = 3.0
PM_ANGLE_STRONG  = 10.0      # deg, PM vector alignment for strong CPM
PM_ANGLE_REJECT  = 25.0      # deg, random directions -> optical
RHO_RVS_BLEND    = 5.0       # arcsec; below this Gaia RVS can be blended

RUWE_WARN        = 1.4


# =====================================================================
# HELPERS
# =====================================================================
def isnum(x):
    return x is not None and not (isinstance(x, float) and math.isnan(x))


def fmt(x, nd=3):
    if not isnum(x):
        return "nan"
    return f"{x:.{nd}f}"


def dist_from_parallax(p_mas, p_err_mas):
    """Inverse-parallax distance (pc) and 1-sigma error.
    sigma_d = d * (sigma_plx/plx)  (first order; fine for SNR >= ~10)."""
    if not isnum(p_mas) or p_mas <= 0:
        return float("nan"), float("nan")
    d = 1000.0 / p_mas
    sd = d * (p_err_mas / p_mas) if isnum(p_err_mas) and p_mas > 0 else float("nan")
    return d, sd


def mean_distance(p1, e1, p2, e2):
    """Distance from the mean parallax (more stable than mean of distances)."""
    if not (isnum(p1) and isnum(p2)) or (p1 + p2) <= 0:
        return float("nan"), float("nan")
    pm = 0.5 * (p1 + p2)
    spm = 0.5 * math.hypot(e1 if isnum(e1) else 0.0, e2 if isnum(e2) else 0.0)
    d = 1000.0 / pm
    sd = d * (spm / pm)
    return d, sd


def estimate_mass_solar(g_mag, d_pc):
    """Very rough main-sequence mass from absolute G magnitude.
    M_G = G - 5 log10(d/10);  log M = (4.68 - M_G)/8.75  (L ~ M^3.5).
    Clamped; fallback handled by caller. Only used for v_esc order-of-magnitude."""
    if not (isnum(g_mag) and isnum(d_pc)) or d_pc <= 0:
        return float("nan")
    Mg = g_mag - 5.0 * math.log10(d_pc / 10.0)
    logM = (4.68 - Mg) / 8.75
    M = 10.0 ** logM
    return min(max(M, 0.2), 20.0)


# =====================================================================
# INPUT / FETCH  (same basis as your original script)
# =====================================================================
def get_user_input():
    print("\n--- Gaia DR3 Binary Analyzer (3-gate 2D method, PM-primary) ---")
    p_id = input("Enter PRIMARY ID:   ").strip()
    s_id = input("Enter SECONDARY ID: ").strip()
    if not p_id or not s_id:
        sys.exit("Error: Both IDs required.")
    if p_id == s_id:
        sys.exit("Error: Identical IDs entered.")
    return int(p_id), int(s_id)


def fetch_pair_data(id1, id2):
    print("\n... Fetching raw data from Gaia DR3 ...")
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
                if np.ma.is_masked(val) or val is None:
                    data[col] = np.nan if col not in ("duplicated_source", "non_single_star") else None
                elif isinstance(val, u.Quantity):
                    data[col] = val.value
                else:
                    data[col] = val
            return data

        rows_by_id = {int(row["source_id"]): row for row in results}
        return clean_row(rows_by_id[id1]), clean_row(rows_by_id[id2])
    except Exception as e:
        print(f"Query Error: {e}")
        return None, None


def print_raw_data(label, s):
    print(f"\n--- {label} Raw Data ---")
    print(f"  ID:        {s['source_id']}")
    print(f"  RA/Dec:    {fmt(s['ra'],5)}, {fmt(s['dec'],5)} deg")
    print(f"  Parallax:  {fmt(s['parallax'],5)} +/- {fmt(s['parallax_error'],5)} mas")
    print(f"  PM:        RA {fmt(s['pmra'],3)}, Dec {fmt(s['pmdec'],3)} mas/yr "
          f"(err {fmt(s['pmra_error'],3)}, {fmt(s['pmdec_error'],3)})")
    print(f"  G mag:     {fmt(s['phot_g_mean_mag'],3)}   BP-RP: {fmt(s['bp_rp'],3)}")
    print(f"  RUWE:      {fmt(s['ruwe'],3)}")
    print(f"  RV:        {fmt(s['radial_velocity'],3)} +/- {fmt(s['radial_velocity_error'],3)} km/s   "
          f"non_single_star={s['non_single_star']}   duplicated={s['duplicated_source']}")


# =====================================================================
# GATES
# =====================================================================
def quality_flags(s1, s2, rho_arcsec):
    flags = []
    for lbl, s in (("Star1", s1), ("Star2", s2)):
        if isnum(s["ruwe"]) and s["ruwe"] > RUWE_WARN:
            flags.append(f"{lbl} RUWE={s['ruwe']:.2f}>1.4: possible inner subsystem; parallax may be biased")
        nss = s.get("non_single_star")
        if nss not in (None, 0) and not (isinstance(nss, float) and math.isnan(nss)):
            kind = {1: "astrometric binary", 2: "spectroscopic binary (SB1)",
                    3: "spectroscopic binary (SB2)", 4: "eclipsing binary"}.get(int(nss), "non-single")
            flags.append(f"{lbl} non_single_star={int(nss)} ({kind}): treat single-epoch RV as UNRELIABLE")
        if s.get("duplicated_source") in (True, np.True_):
            flags.append(f"{lbl} duplicated_source=True")
        if isnum(s["astrometric_excess_noise"]) and s["astrometric_excess_noise"] > 1.0:
            flags.append(f"{lbl} astrometric_excess_noise={s['astrometric_excess_noise']:.2f} mas (noisy astrometry)")
    if rho_arcsec is not None and isnum(rho_arcsec) and rho_arcsec < RHO_RVS_BLEND:
        flags.append(f"separation {rho_arcsec:.2f}'' < {RHO_RVS_BLEND:.0f}'' : Gaia RVS may be blended -> ignore RV for binding")
    return flags


def gate_parallax(s1, s2):
    p1, e1 = s1["parallax"], s1["parallax_error"]
    p2, e2 = s2["parallax"], s2["parallax_error"]
    out = {"ok": False, "strong": False, "reliable": True, "why": []}
    if not (isnum(p1) and isnum(p2)) or p1 <= 0 or p2 <= 0:
        out["reliable"] = False
        out["why"].append("non-positive/missing parallax -> distance unreliable")
        return out
    snr1, snr2 = (p1 / e1 if isnum(e1) and e1 > 0 else 0.0), (p2 / e2 if isnum(e2) and e2 > 0 else 0.0)
    if min(snr1, snr2) < PAR_SNR_HARD or min(p1, p2) < PAR_ABS_WARN_MAS:
        out["reliable"] = False
        out["why"].append(f"low parallax SNR ({min(snr1,snr2):.1f}) or parallax < {PAR_ABS_WARN_MAS} mas -> beyond ~1000-2000 pc; distance gates unreliable")
    elif min(snr1, snr2) < PAR_SNR_WARN:
        out["why"].append(f"parallax SNR {min(snr1,snr2):.1f} < {PAR_SNR_WARN}: use distance gates with caution")

    pm = 0.5 * (p1 + p2)
    dplx = abs(p1 - p2)
    splx = math.hypot(e1 if isnum(e1) else 0.0, e2 if isnum(e2) else 0.0)
    z = dplx / splx if splx > 0 else float("inf")
    pct = 100.0 * dplx / pm
    abs_tol = max(PAR_ABS_FLOOR, PAR_PCT_FLOOR * pm)
    out.update(dplx=dplx, splx=splx, z=z, pct=pct, abs_tol=abs_tol,
               snr1=snr1, snr2=snr2, mean_plx=pm)
    if z < PAR_Z_MAX:
        out["ok"], out["strong"] = True, True
        out["why"].append(f"parallaxes agree within {z:.2f} sigma (< {PAR_Z_MAX})")
    elif pct < PAR_PCT_MAX or dplx < abs_tol:
        out["ok"] = True
        out["why"].append(f"parallax %% diff {pct:.1f}% < {PAR_PCT_MAX}% (or |dplx|<{abs_tol:.2f} mas) -> pass")
    else:
        out["why"].append(f"parallaxes differ by z={z:.2f} sigma / {pct:.1f}% -> likely different distances")
    return out


def gate_separation(rho_arcsec, d_mean, sd_mean):
    out = {}
    if not (isnum(rho_arcsec) and isnum(d_mean)):
        out["s_au"] = float("nan")
        return out
    s = rho_arcsec * d_mean
    s_lo = max(0.0, rho_arcsec * (d_mean - sd_mean)) if isnum(sd_mean) else float("nan")
    s_hi = rho_arcsec * (d_mean + sd_mean) if isnum(sd_mean) else float("nan")
    out.update(s_au=s, s_lo=s_lo, s_hi=s_hi, s_pc=s / AU_PER_PC, rho=rho_arcsec)
    if s <= SEP_PRIME_AU:
        out["class"] = "PRIME (<2000 AU)"
    elif s <= SEP_WIDE_AU:
        out["class"] = "WIDE CPM (2000-15000 AU)"
    elif s <= SEP_MAX_AU:
        out["class"] = "VERY WIDE (15000-20000 AU)"
    else:
        out["class"] = "EXTREMELY WIDE (>20000 AU)"
    out["beyond_jacobi"] = (s / AU_PER_PC) > JACOBI_PC_APPROX
    return out


def gate_proper_motion(s1, s2, d_mean, sd_mean):
    a = s1["pmra"] - s2["pmra"]
    b = s1["pmdec"] - s2["pmdec"]
    dmu = math.hypot(a, b)
    sa = math.hypot(s1["pmra_error"] if isnum(s1["pmra_error"]) else 0.0,
                    s2["pmra_error"] if isnum(s2["pmra_error"]) else 0.0)
    sb = math.hypot(s1["pmdec_error"] if isnum(s1["pmdec_error"]) else 0.0,
                    s2["pmdec_error"] if isnum(s2["pmdec_error"]) else 0.0)
    sdmu = math.sqrt(sa * sa + sb * sb)          # conservative sigma on |Delta mu|
    z_pm = dmu / sdmu if sdmu > 0 else float("inf")

    mu1 = math.hypot(s1["pmra"], s1["pmdec"])
    mu2 = math.hypot(s2["pmra"], s2["pmdec"])
    if mu1 > 0 and mu2 > 0:
        c = (s1["pmra"] * s2["pmra"] + s1["pmdec"] * s2["pmdec"]) / (mu1 * mu2)
        theta = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        ratio = min(mu1, mu2) / max(mu1, mu2)
        frac = dmu / (0.5 * (mu1 + mu2))
    else:
        theta, ratio, frac = float("nan"), float("nan"), float("nan")

    vt = VT_MAS * dmu * d_mean if isnum(d_mean) else float("nan")
    svt = VT_MAS * math.sqrt((d_mean * sdmu) ** 2 + (dmu * sd_mean) ** 2) \
        if (isnum(d_mean) and isnum(sd_mean)) else float("nan")

    out = dict(dmu=dmu, sdmu=sdmu, z_pm=z_pm, mu1=mu1, mu2=mu2,
               theta=theta, ratio=ratio, frac=frac, vt=vt, svt=svt)
    # PM verdict
    if not isnum(vt):
        out["verdict"] = "NO-DISTANCE (use z_pm/angle only)"
    elif vt > VT_REJECT or (z_pm > PM_Z_MAX and isnum(theta) and theta > PM_ANGLE_REJECT and isnum(ratio) and ratio < 0.8):
        out["verdict"] = "PM_FAIL (optical indicator)"
    elif vt < VT_STRONG and (not isnum(theta) or theta < PM_ANGLE_STRONG):
        out["verdict"] = "PM_STRONG (CPM, v_t<2 km/s, same direction)"
    elif vt < VT_KEEP:
        out["verdict"] = "PM_KEEP (v_t<5 km/s)"
    elif vt < VT_CLOSE_OK:
        out["verdict"] = "PM_CLOSE (5-8 km/s; only OK for tight pairs)"
    else:
        out["verdict"] = "PM_WEAK (>8 km/s)"
    return out


def gate_rv_informational(s1, s2, rho_arcsec, vt):
    """RV is shown but NOT used to unbind unless clean (doc: ignore RVS for rho<5'' and SBs)."""
    rv1, rv2 = s1["radial_velocity"], s2["radial_velocity"]
    nss1 = s1.get("non_single_star"); nss2 = s2.get("non_single_star")
    trusted = True; notes = []
    if not (isnum(rv1) and isnum(rv2)):
        return {"trusted": False, "note": "RV missing for at least one star -> 3D speed not available (use v_t only)"}
    for lbl, nss in (("Star1", nss1), ("Star2", nss2)):
        if nss not in (None, 0) and not (isinstance(nss, float) and math.isnan(nss)) and int(nss) >= 2:
            trusted = False; notes.append(f"{lbl} flagged spectroscopic binary -> single-epoch RV is orbital wobble, not systemic")
    if isnum(rho_arcsec) and rho_arcsec < RHO_RVS_BLEND:
        trusted = False; notes.append(f"rho={rho_arcsec:.2f}'' < {RHO_RVS_BLEND:.0f}'' -> possible RVS blending")
    drv = abs(rv1 - rv2)
    srv = math.hypot(s1["radial_velocity_error"] if isnum(s1["radial_velocity_error"]) else 0.0,
                     s2["radial_velocity_error"] if isnum(s2["radial_velocity_error"]) else 0.0)
    z_rv = drv / srv if srv > 0 else float("inf")
    v3d = math.hypot(vt, drv) if isnum(vt) else float("nan")
    return {"trusted": trusted, "drv": drv, "srv": srv, "z_rv": z_rv, "v3d": v3d, "note": "; ".join(notes) or "RV looks usable (informational only)"}


def escape_velocity(s_au, m_tot):
    if not (isnum(s_au) and s_au > 0 and isnum(m_tot) and m_tot > 0):
        return float("nan")
    return VESC_CONST * math.sqrt(m_tot / s_au)


# =====================================================================
# MAIN ANALYSIS
# =====================================================================
def analyze(s1, s2):
    print(f"\n{'='*24} STEP-BY-STEP {'='*24}")

    # --- coordinates / separation ---
    c1 = SkyCoord(ra=s1["ra"] * u.deg, dec=s1["dec"] * u.deg, frame="icrs")
    c2 = SkyCoord(ra=s2["ra"] * u.deg, dec=s2["dec"] * u.deg, frame="icrs")
    rho = c1.separation(c2).arcsec
    pa = c1.position_angle(c2).deg
    print(f"\n[Pair geometry]  rho = {rho:.4f} arcsec   PA = {pa:.2f} deg")

    # --- distances ---
    d1, sd1 = dist_from_parallax(s1["parallax"], s1["parallax_error"])
    d2, sd2 = dist_from_parallax(s2["parallax"], s2["parallax_error"])
    d_mean, sd_mean = mean_distance(s1["parallax"], s1["parallax_error"],
                                    s2["parallax"], s2["parallax_error"])
    print(f"\n[Step 1: distances]")
    print(f"  Star1: {fmt(d1,3)} +/- {fmt(sd1,3)} pc   (parallax {fmt(s1['parallax'],4)} mas, SNR {fmt(s1['parallax']/s1['parallax_error'] if isnum(s1['parallax_error']) and s1['parallax_error']>0 else float('nan'),1)})")
    print(f"  Star2: {fmt(d2,3)} +/- {fmt(sd2,3)} pc   (parallax {fmt(s2['parallax'],4)} mas, SNR {fmt(s2['parallax']/s2['parallax_error'] if isnum(s2['parallax_error']) and s2['parallax_error']>0 else float('nan'),1)})")
    print(f"  Mean distance (from mean parallax): {fmt(d_mean,3)} +/- {fmt(sd_mean,3)} pc")

    # --- quality flags ---
    flags = quality_flags(s1, s2, rho)
    if flags:
        print("\n[Data-quality flags]")
        for f in flags:
            print("  ! " + f)

    # --- Gate 1: parallax ---
    gpar = gate_parallax(s1, s2)
    print(f"\n[Gate 1: common distance (parallax space, NEVER in AU)]")
    print(f"  |d_plx| = {fmt(gpar.get('dplx'),4)} mas, sigma = {fmt(gpar.get('splx'),4)} mas -> z = {fmt(gpar.get('z'),2)} sigma")
    print(f"  %% diff = {fmt(gpar.get('pct'),1)} %   (tolerance floor max(0.4 mas, 10%*mean) = {fmt(gpar.get('abs_tol'),3)} mas)")
    print(f"  distance reliable = {gpar['reliable']}   -> parallax gate: {'PASS' if gpar['ok'] else 'FAIL'} ({'; '.join(gpar['why'])})")

    # --- informational 3D separation (law of cosines) with significance ---
    if isnum(d1) and isnum(d2) and isnum(rho):
        a_au, b_au = d1 * AU_PER_PC, d2 * AU_PER_PC
        th = math.radians(rho / 3600.0)
        c2 = a_au**2 + b_au**2 - 2 * a_au * b_au * math.cos(th)
        sep3d = math.sqrt(max(c2, 0.0))
        dd = abs(d1 - d2)
        sdd = math.hypot(sd1 if isnum(sd1) else 0.0, sd2 if isnum(sd2) else 0.0)
        zdist = dd / sdd if sdd > 0 else float("inf")
        print(f"\n[Informational 3D separation - do NOT classify with this beyond ~150 pc]")
        print(f"  law-of-cosines 3D separation = {sep3d:,.0f} AU   radial gap z = {zdist:.2f} sigma")
        if zdist < 3:
            print("  radial gap < 3 sigma -> 3D distance resolved; OK to quote.")
        else:
            print("  radial gap NOT resolved (>3 sigma): 3D number is noise-dominated; use projected separation + PM only.")
    else:
        zdist = float("inf")

    # --- Gate 2: projected separation ---
    gsep = gate_separation(rho, d_mean, sd_mean)
    print(f"\n[Gate 2: projected separation = rho * d_mean]")
    if isnum(gsep.get("s_au")):
        print(f"  s_proj = {rho:.4f}'' x {fmt(d_mean,2)} pc = {gsep['s_au']:,.0f} AU "
              f"(1-sigma range {gsep['s_lo']:,.0f} .. {gsep['s_hi']:,.0f} AU)  = {gsep['s_pc']:.4f} pc")
        print(f"  class: {gsep['class']}   beyond ~{JACOBI_PC_APPROX} pc Jacobi-ish: {gsep['beyond_jacobi']}")
    else:
        print("  distance unavailable -> separation only known as arcsec")

    # --- Gate 3: proper motion / tangential velocity (PRIMARY) ---
    gpm = gate_proper_motion(s1, s2, d_mean, sd_mean)
    print(f"\n[Gate 3: proper motion (the gatekeeper)]")
    print(f"  mu1 = {fmt(gpm['mu1'],3)}, mu2 = {fmt(gpm['mu2'],3)} mas/yr")
    print(f"  |Delta mu| = {fmt(gpm['dmu'],4)} +/- {fmt(gpm['sdmu'],4)} mas/yr  -> z_pm = {fmt(gpm['z_pm'],2)}")
    print(f"  PM vector angle = {fmt(gpm['theta'],2)} deg   rPM ratio = {fmt(gpm['ratio'],3)}   frac = {fmt(gpm['frac'],4)}")
    if isnum(gpm["vt"]):
        print(f"  v_t = {VT_MAS:.5f} * {fmt(gpm['dmu'],4)} * {fmt(d_mean,2)} = {gpm['vt']:.3f} +/- {fmt(gpm['svt'],3)} km/s")
    print(f"  PM verdict: {gpm['verdict']}")

    # --- escape velocity / mass ---
    m1 = estimate_mass_solar(s1["phot_g_mean_mag"], d1)
    m2 = estimate_mass_solar(s2["phot_g_mean_mag"], d2)
    m_tot = (m1 if isnum(m1) else 1.0) + (m2 if isnum(m2) else 1.0)
    vesc = escape_velocity(gsep.get("s_au"), m_tot)
    print(f"\n[Bound check (2D)]  rough masses: {fmt(m1,2)} + {fmt(m2,2)} = {fmt(m_tot,2)} Msun (fallback 2 if phot bad)")
    if isnum(vesc) and isnum(gpm["vt"]):
        print(f"  v_esc at s_proj = 42.12*sqrt({fmt(m_tot,2)}/{gsep['s_au']:,.0f}) = {vesc:.3f} km/s")
        hi = gpm["vt"] + 3 * gpm["svt"] if isnum(gpm["svt"]) else float("nan")
        if isnum(hi) and hi < vesc:
            print(f"  v_t + 3sigma = {hi:.3f} km/s < v_esc -> CONSISTENT WITH BOUND (2D)")
        elif gpm["vt"] > vesc:
            print(f"  v_t = {gpm['vt']:.3f} km/s > v_esc -> exceeds escape: co-moving/unbound in 2D")
        else:
            print("  v_t near v_esc -> marginal; treat as co-moving, boundness undecided in 2D")

    # --- RV informational ---
    grv = gate_rv_informational(s1, s2, rho, gpm["vt"])
    print(f"\n[Radial velocity - informational only, NOT used to unbind]")
    print(f"  dRV = {fmt(grv.get('drv'),3)} +/- {fmt(grv.get('srv'),3)} km/s (z={fmt(grv.get('z_rv'),2)}), "
          f"nominal v_3D = {fmt(grv.get('v3d'),3)} km/s; trusted={grv['trusted']} ({grv['note']})")

    # ================= FINAL VERDICT =================
    print(f"\n{'='*20} FINAL VERDICT {'='*20}")

    pm = gpm["verdict"]
    par_ok = gpar["ok"]
    par_reliable = gpar["reliable"]
    par_strong = gpar["strong"]
    s_au = gsep.get("s_au", float("nan"))
    vt = gpm["vt"]
    theta = gpm["theta"]

    # rescue: strong CPM can rescue a marginal parallax (close doubles confuse parallax)
    rescued = False
    if (not par_ok) and par_reliable and isnum(vt) and vt < 1.5 and isnum(theta) and theta < PM_ANGLE_STRONG:
        rescued = True

    pm_fail = pm.startswith("PM_FAIL")
    pm_strong = pm.startswith("PM_STRONG")
    pm_keep = pm.startswith(("PM_STRONG", "PM_KEEP", "PM_CLOSE"))

    category = None
    reasons = []

    if pm_fail and not (par_ok and par_strong):
        category = "OPTICAL (chance alignment) - SKIP"
        reasons.append("proper motions differ (v_t>10 km/s or large z_pm with random direction)")
    elif not par_reliable and not pm_keep:
        category = "UNCERTAIN - distance unreliable and PM not decisive"
        reasons.append("parallax too noisy/far and PM gate not passed")
    elif not par_reliable and pm_keep:
        category = "CPM PAIR, distance unconstrained (likely physical) - use PM only"
        reasons.append(f"parallax beyond reliable range; PM gate passed ({pm})")
    elif (par_ok or rescued) and pm_keep and isnum(s_au):
        if rescued:
            reasons.append("strong CPM rescued a marginal parallax test")
        if s_au <= SEP_PRIME_AU and (isnum(vt) and vt < VT_CLOSE_OK):
            category = "PRIME ORBITAL TARGET - MEASURE! (physical, <2000 AU)"
        elif s_au <= SEP_WIDE_AU and (isnum(vt) and vt < VT_KEEP):
            category = "WIDE PHYSICAL / CPM - optional WDS baseline (2000-15000 AU)"
        elif s_au <= SEP_MAX_AU:
            category = "VERY WIDE PHYSICAL - baseline only (15000-20000 AU)"
        else:
            category = "VERY WIDE / CO-MOVING, possibly unbound (>20000 AU)"
        reasons.append(f"parallax gate {'PASS' if par_ok else 'rescued'}; PM gate {pm}; s_proj={s_au:,.0f} AU")
        if isnum(vesc) and isnum(vt):
            reasons.append(f"v_t={vt:.2f} km/s vs v_esc~{vesc:.2f} km/s")
    elif (par_ok or rescued) and not pm_keep:
        category = "SAME DISTANCE BUT DIFFERENT MOTION - likely optical/foreground-background"
        reasons.append(f"parallax ok but PM verdict = {pm}")
    else:
        category = "UNCERTAIN - mixed gates"
        reasons.append(f"parallax ok={par_ok}, PM={pm}")

    if isnum(s_au) and gsep.get("beyond_jacobi"):
        reasons.append(f"s_proj={s_au/AU_PER_PC:.2f} pc exceeds ~{JACOBI_PC_APPROX} pc tidal scale -> not expected bound")

    print(f"\n  CATEGORY: {category}")
    for r in reasons:
        print(f"    - {r}")
    if flags:
        print("    - data-quality caveats: " + "; ".join(flags))
    if grv and not grv["trusted"] and "dRV" in grv:
        print(f"    - RV ignored for binding ({grv['note']})")

    # cheat-sheet style line
    print(f"\n  Cheat sheet: parallax {'PASS' if par_ok else 'FAIL'}"
          f" ({'reliable' if par_reliable else 'UNRELIABLE'}) | "
          f"s_AU={fmt(s_au,0)} | v_t={fmt(vt,2)} km/s | PM={pm}")
    print(f"  Recommendation: "
          + ("MEASURE (high priority)" if category and category.startswith("PRIME")
             else "OPTIONAL BASELINE (wide CPM)" if category and "WIDE PHYSICAL" in category
             else "KEEP IF PM STRONG (CPM, distance unconstrained)" if category and category.startswith("CPM PAIR")
             else "SKIP (optical)" if category and category.startswith("OPTICAL")
             else "REVIEW MANUALLY"))


# =====================================================================
if __name__ == "__main__":
    id1, id2 = get_user_input()
    data1, data2 = fetch_pair_data(id1, id2)
    if data1 and data2:
        print_raw_data("Primary", data1)
        print_raw_data("Secondary", data2)
        analyze(data1, data2)
    else:
        print("\nError: Could not retrieve data (check the two source_ids).")