import sys
import math
import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.gaia import Gaia
from astropy.utils.exceptions import AstropyWarning
import warnings

# --- WARNING SUPPRESSION ---
warnings.filterwarnings("ignore", category=AstropyWarning)
warnings.filterwarnings("ignore", category=u.UnitsWarning)

# --- CONFIGURATION ---
TARGET_TABLE = "gaiadr3.gaia_source"
COLUMNS = (
    "source_id, ra, dec, parallax, parallax_error, "
    "pmra, pmdec, pmra_error, pmdec_error, "
    "phot_g_mean_mag, bp_rp, ruwe, non_single_star, "
    "radial_velocity, radial_velocity_error"
)

# --- ASTROMETRIC CONSTANTS & THRESHOLDS ---
KM_S_FACTOR = 0.00474047      # Converts (mas/yr * pc) -> km/s (exact: 4.74047 / 1000)
AU_PER_PC = 206264.806        # AU in 1 parsec
MIN_SAFE_PLX_MAS = 0.5        # Pre-check: < 0.5 mas (> 2000 pc) is very noisy
CLOSE_ORBITAL_AU = 2000.0     # Sweet spot for WDS orbital curvature / active binaries
WIDE_PHYSICAL_AU = 20000.0    # Upper bound for typical wide bound binaries


def get_user_input():
    print("\n=== Gaia DR3 Physical Double Star Analyzer (3-Gate Pipeline) ===")
    p_id = input("Enter PRIMARY Gaia DR3 ID:   ").strip()
    s_id = input("Enter SECONDARY Gaia DR3 ID: ").strip()

    if not p_id or not s_id:
        sys.exit("Error: Both IDs are required.")
    if p_id == s_id:
        sys.exit("Error: Identical IDs entered.")

    try:
        return int(p_id), int(s_id)
    except ValueError:
        sys.exit("Error: Gaia DR3 source_ids must be integers.")


def fetch_pair_data(id1, id2):
    print(f"\n... Fetching data from {TARGET_TABLE} ...")
    query = f"SELECT {COLUMNS} FROM {TARGET_TABLE} WHERE source_id IN ({id1}, {id2})"

    try:
        job = Gaia.launch_job(query)
        results = job.get_results()

        if len(results) < 2:
            print("Error: One or both stars were not found in Gaia DR3.")
            return None, None

        def clean_row(row):
            data = {}
            for col in results.colnames:
                val = row[col]
                if np.ma.is_masked(val):
                    data[col] = np.nan
                elif isinstance(val, u.Quantity):
                    data[col] = val.value
                else:
                    data[col] = val
            return data

        rows_by_id = {int(row["source_id"]): row for row in results}
        if id1 not in rows_by_id or id2 not in rows_by_id:
            return None, None

        return clean_row(rows_by_id[id1]), clean_row(rows_by_id[id2])

    except Exception as e:
        print(f"Query Error: {e}")
        return None, None


def decode_nss(nss_val):
    """Decodes Gaia DR3 non_single_star bitmask into human-readable flags."""
    if np.isnan(nss_val) or int(nss_val) == 0:
        return "Single (0)"
    val = int(nss_val)
    flags = []
    if val & 1:
        flags.append("Astrometric Binary")
    if val & 2:
        flags.append("Spectroscopic Binary")
    if val & 4:
        flags.append("Eclipsing Binary")
    return f"YES ({', '.join(flags)} [code={val}])"


def estimate_mass_from_abs_g(abs_g):
    """
    Rough main-sequence mass estimate (in Solar Masses) from Absolute G mag
    used solely to calculate an approximate escape velocity benchmark.
    """
    if np.isnan(abs_g):
        return 1.0
    # Approximate empirical piecewise relation for main-sequence stars
    if abs_g < 0.0:
        return 3.0
    elif abs_g < 4.8:
        # Brighter than Sun (F/A stars)
        return 1.0 + (4.8 - abs_g) * 0.28
    else:
        # Cooler than Sun (G/K/M dwarfs)
        return max(0.15, 1.0 - (abs_g - 4.8) * 0.09)


def print_raw_data(label, s):
    """Prints raw Gaia DR3 astrometry, photometry, and multiplicity indicators."""
    print(f"\n--- {label} Raw Gaia DR3 Data ---")
    print(f"  Source ID: {s['source_id']}")
    print(f"  RA / Dec:  {s['ra']:.6f}, {s['dec']:.6f} deg")
    print(f"  G Mag:     {s['phot_g_mean_mag']:.3f}  (BP-RP: {s['bp_rp']:.3f})")
    print(f"  Parallax:  {s['parallax']:.4f} ± {s['parallax_error']:.4f} mas")
    print(
        f"  PM (RA):   {s['pmra']:.3f} ± {s['pmra_error']:.3f} mas/yr | "
        f"PM (Dec): {s['pmdec']:.3f} ± {s['pmdec_error']:.3f} mas/yr"
    )
    rv_str = (
        f"{s['radial_velocity']:.2f} ± {s['radial_velocity_error']:.2f} km/s"
        if not np.isnan(s["radial_velocity"])
        else "Not available"
    )
    print(f"  Radial V:  {rv_str}")
    print(f"  RUWE:      {s['ruwe']:.3f}  |  Non-Single Star: {decode_nss(s['non_single_star'])}")


def analyze_pair(s1, s2):
    print(f"\n{'='*22} 3-GATE ASTROMETRIC ANALYSIS {'='*22}")

    # --- 0. DATA VALIDITY & PRE-CHECKS ---
    required = ["parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error"]
    for col in required:
        if np.isnan(s1[col]) or np.isnan(s2[col]):
            print(f"\n[ERROR] Missing critical Gaia astrometry ('{col}'). Cannot run 5-parameter analysis.")
            return

    if s1["parallax"] <= 0 or s2["parallax"] <= 0:
        print("\n[ERROR] Non-positive parallax detected. Cannot compute physical distances.")
        return

    # Sky coordinates, separation (rho), and Position Angle (theta)
    c1 = SkyCoord(ra=s1["ra"] * u.deg, dec=s1["dec"] * u.deg, frame="icrs")
    c2 = SkyCoord(ra=s2["ra"] * u.deg, dec=s2["dec"] * u.deg, frame="icrs")
    sep_arcsec = c1.separation(c2).arcsec
    pa_deg = c1.position_angle(c2).deg

    print(f"\n[Sky Geometry (Epoch J2016.0)]")
    print(f"  Angular Separation (rho): {sep_arcsec:.3f} arcsec")
    print(f"  Position Angle (PA):      {pa_deg:.2f} deg")

    # Multiplicity / Subsystem Flags
    high_ruwe = (s1["ruwe"] > 1.4) or (s2["ruwe"] > 1.4)
    has_nss = (not np.isnan(s1["non_single_star"]) and int(s1["non_single_star"]) > 0) or (
        not np.isnan(s2["non_single_star"]) and int(s2["non_single_star"]) > 0
    )
    low_plx_warning = (s1["parallax"] < MIN_SAFE_PLX_MAS) or (s2["parallax"] < MIN_SAFE_PLX_MAS)

    if low_plx_warning:
        print(f"\n  [!] CAUTION: Parallax < {MIN_SAFE_PLX_MAS} mas (> 2,000 pc). Distance noise is very high.")
    if high_ruwe or has_nss:
        print("\n  [!] SUBSYSTEM DETECTED: High RUWE (>1.4) or Non-Single-Star flag is active!")
        print("      One or both components may be an unresolved inner binary (making this a")
        print("      Hierarchical Triple/Quadruple). Inner orbits can slightly bias Gaia")
        print("      parallaxes and heavily skew single-epoch Radial Velocities.")

    # --- WORKING DISTANCE CALCULATION ---
    p1, pe1 = s1["parallax"], s1["parallax_error"]
    p2, pe2 = s2["parallax"], s2["parallax_error"]

    d1_pc = 1000.0 / p1
    d2_pc = 1000.0 / p2
    d1_err = d1_pc * (pe1 / p1)
    d2_err = d2_pc * (pe2 / p2)

    # Inverse-variance weighted mean parallax gives the best system distance estimate
    w1, w2 = 1.0 / (pe1**2), 1.0 / (pe2**2)
    mean_plx_weighted = (p1 * w1 + p2 * w2) / (w1 + w2)
    mean_plx_simple = 0.5 * (p1 + p2)
    d_sys_pc = 1000.0 / mean_plx_weighted

    # --- GATE 1: PROPER MOTION & TANGENTIAL VELOCITY (THE GATEKEEPER) ---
    d_pmra = s1["pmra"] - s2["pmra"]
    d_pmdec = s1["pmdec"] - s2["pmdec"]
    delta_mu = math.hypot(d_pmra, d_pmdec)

    # Error propagation on vector proper motion difference
    var_dpmra = s1["pmra_error"] ** 2 + s2["pmra_error"] ** 2
    var_dpmdec = s1["pmdec_error"] ** 2 + s2["pmdec_error"] ** 2
    if delta_mu > 0:
        delta_mu_err = math.sqrt((d_pmra**2 * var_dpmra + d_pmdec**2 * var_dpmdec) / (delta_mu**2))
    else:
        delta_mu_err = math.sqrt(var_dpmra + var_dpmdec)

    # Total proper motion of each star & Harshaw's rPM metric
    mu1 = math.hypot(s1["pmra"], s1["pmdec"])
    mu2 = math.hypot(s2["pmra"], s2["pmdec"])
    max_mu = max(mu1, mu2)
    r_pm = (delta_mu / max_mu) if max_mu > 0 else np.nan

    # Proper motion Position Angles (direction of travel)
    pm_pa1 = math.degrees(math.atan2(s1["pmra"], s1["pmdec"])) % 360.0
    pm_pa2 = math.degrees(math.atan2(s2["pmra"], s2["pmdec"])) % 360.0
    d_pm_angle = abs(pm_pa1 - pm_pa2)
    if d_pm_angle > 180.0:
        d_pm_angle = 360.0 - d_pm_angle

    # Convert angular PM difference to physical sky-plane velocity at single system distance!
    # (Avoids injecting parallax noise into tangential speed)
    v_tan_diff = KM_S_FACTOR * delta_mu * d_sys_pc
    v_tan_err = KM_S_FACTOR * delta_mu_err * d_sys_pc

    # Projected separation (needed here to contextualize orbital speed)
    proj_sep_au = sep_arcsec * d_sys_pc

    # Estimate masses & approximate Newtonian escape velocity at d_proj
    abs_g1 = s1["phot_g_mean_mag"] - 5.0 * math.log10(d_sys_pc) + 5.0
    abs_g2 = s2["phot_g_mean_mag"] - 5.0 * math.log10(d_sys_pc) + 5.0
    m1_est = estimate_mass_from_abs_g(abs_g1)
    m2_est = estimate_mass_from_abs_g(abs_g2)
    m_tot_est = m1_est + m2_est
    # v_esc (km/s) = 42.1219 * sqrt(M_tot [M_sun] / r [AU])
    v_esc_proj = 42.1219 * math.sqrt(m_tot_est / max(proj_sep_au, 1.0))

    print("\n[Gate 1: Common Proper Motion & Relative Sky Speed]")
    print(f"  Star 1 Total PM:          {mu1:.2f} mas/yr (toward PA {pm_pa1:.1f}°)")
    print(f"  Star 2 Total PM:          {mu2:.2f} mas/yr (toward PA {pm_pa2:.1f}°)")
    print(f"  Vector PM Diff (Δμ):      {delta_mu:.3f} ± {delta_mu_err:.3f} mas/yr (ΔAngle: {d_pm_angle:.2f}°)")
    print(f"  Harshaw rPM Metric:       {r_pm:.3f}  (<0.20 = CPM, 0.20-0.60 = Similar, >0.60 = Diff)")
    print(f"  Tangential Speed (Δv_t):  {v_tan_diff:.2f} ± {v_tan_err:.2f} km/s (at d_sys = {d_sys_pc:.1f} pc)")
    print(f"  Est. Escape Speed Benchmark (at {proj_sep_au:.0f} AU, ~{m_tot_est:.1f} M☉): ~{v_esc_proj:.2f} km/s")

    # Gate 1 Evaluation (Dynamic threshold: tighter for wide pairs, higher allowance for close orbital motion)
    allowed_v_bound = max(2.0, v_esc_proj + 2.0 * v_tan_err)
    if proj_sep_au < CLOSE_ORBITAL_AU:
        allowed_v_loose = max(5.0, allowed_v_bound)  # Allows inner/close orbital motion up to 5-8 km/s
    else:
        allowed_v_loose = max(3.0, allowed_v_bound)

    if v_tan_diff <= min(1.5, allowed_v_bound) or (v_tan_diff - 2.0 * v_tan_err <= v_esc_proj):
        gate1_status = "STRONG_PASS"
        print("  -> Gate 1 Result: STRONG PASS (Consistent with gravitationally bound motion)")
    elif v_tan_diff <= allowed_v_loose:
        gate1_status = "PASS"
        print("  -> Gate 1 Result: PASS (Low relative velocity; plausible orbital/co-moving motion)")
    elif v_tan_diff <= 10.0:
        gate1_status = "MARGINAL"
        print("  -> Gate 1 Result: MARGINAL (5-10 km/s: exceeds typical bound speed unless hierarchical/close)")
    else:
        gate1_status = "FAIL"
        print("  -> Gate 1 Result: FAIL (> 10 km/s: Unrelated field stars flying past each other)")

    # --- GATE 2: PARALLAX / DISTANCE CONSISTENCY (NO FIXED AU CUT!) ---
    delta_plx = abs(p1 - p2)
    comb_plx_err = math.hypot(pe1, pe2)
    plx_sigma = delta_plx / comb_plx_err
    plx_pct_diff = (delta_plx / mean_plx_simple) * 100.0
    amateur_tol_mas = max(0.4, 0.15 * mean_plx_simple)

    print("\n[Gate 2: Parallax & Distance Consistency]")
    print(f"  Star 1 Distance:          {d1_pc:.2f} ± {d1_err:.2f} pc")
    print(f"  Star 2 Distance:          {d2_pc:.2f} ± {d2_err:.2f} pc")
    print(f"  System Working Distance:  {d_sys_pc:.2f} pc ({d_sys_pc * 3.26156:.0f} ly)")
    print(f"  Parallax Diff (|Δϖ|):     {delta_plx:.4f} ± {comb_plx_err:.4f} mas ({plx_sigma:.2f} σ)")
    print(f"  Parallax % Difference:    {plx_pct_diff:.2f}%  (Simple Rule Cutoff: < 15% or < 0.40 mas)")

    # Gate 2 Evaluation: Primary DR3 statistical test (< 3 sigma) + Amateur % rule + CPM Rescue
    strong_cpm_rescue = (gate1_status == "STRONG_PASS") and (max_mu >= 15.0) and (r_pm < 0.10)

    if plx_sigma <= 3.0:
        gate2_status = "PASS"
        print(f"  -> Gate 2 Result: PASS (Parallaxes match within {plx_sigma:.2f}σ statistical noise)")
    elif delta_plx <= amateur_tol_mas:
        gate2_status = "MARGINAL_PASS"
        print(
            f"  -> Gate 2 Result: MARGINAL PASS (>3σ formally [{plx_sigma:.1f}σ], likely due to "
            f"underestimated DR3 errors or subsystem wobble, but within {plx_pct_diff:.1f}% tolerance)"
        )
    elif (high_ruwe or has_nss or sep_arcsec < 2.0) and strong_cpm_rescue and plx_pct_diff < 25.0:
        gate2_status = "RESCUED"
        print(
            "  -> Gate 2 Result: RESCUED BY CPM! Parallax exceeds 15%/3σ, but close double/subsystem "
            "wobble biases Gaia parallaxes, and matching high proper motion proves association."
        )
    else:
        gate2_status = "FAIL"
        print(f"  -> Gate 2 Result: FAIL (Stars sit at significantly different distances: {plx_sigma:.1f}σ / {plx_pct_diff:.1f}%)")

    # --- GATE 3: PROJECTED SKY SEPARATION (IN AU) ---
    # Approximate Keplerian period for context: P (yr) = sqrt(a^3 / M_tot)
    # Using statistical average deprojection factor a ≈ 1.26 * d_proj
    est_semi_major_au = 1.26 * proj_sep_au
    est_period_yr = math.sqrt((est_semi_major_au**3) / m_tot_est)

    print("\n[Gate 3: Projected Physical Separation]")
    print(f"  Projected Sep (d_proj):   {proj_sep_au:,.0f} AU  ({proj_sep_au / AU_PER_PC:.4f} pc)")
    print(f"  Rough Orbital Period:     ~{est_period_yr:,.0f} years (assuming a ≈ 1.26 * d_proj)")

    if proj_sep_au <= CLOSE_ORBITAL_AU:
        gate3_status = "PRIME_ORBITAL"
        print(f"  -> Gate 3 Result: PASS - TIGHT/MEDIUM PAIR (< {CLOSE_ORBITAL_AU:,.0f} AU)")
    elif proj_sep_au <= WIDE_PHYSICAL_AU:
        gate3_status = "WIDE_BINARY"
        print(f"  -> Gate 3 Result: PASS - WIDE PAIR ({CLOSE_ORBITAL_AU:,.0f} – {WIDE_PHYSICAL_AU:,.0f} AU)")
    elif proj_sep_au <= 100000.0:
        gate3_status = "ULTRA_WIDE"
        print("  -> Gate 3 Result: ULTRA-WIDE (> 20,000 AU; weakly bound or co-moving siblings)")
    else:
        gate3_status = "UNBOUND_SEP"
        print("  -> Gate 3 Result: EXCEEDS TIDAL LIMIT (> 100,000 AU; unbound in Galactic field)")

    # --- DIAGNOSTIC NOTE: RADIAL VELOCITY (VETTED, NEVER BLIND!) ---
    has_both_rv = not np.isnan(s1["radial_velocity"]) and not np.isnan(s2["radial_velocity"])
    if has_both_rv:
        drv = abs(s1["radial_velocity"] - s2["radial_velocity"])
        drv_err = math.hypot(s1["radial_velocity_error"], s2["radial_velocity_error"])
        drv_sigma = drv / drv_err if drv_err > 0 else np.nan
        rv_contaminated = has_nss or high_ruwe or (sep_arcsec < 5.0)

        print("\n[Diagnostic Only: Gaia DR3 Radial Velocity Check]")
        print(f"  |ΔRV| (Line-of-Sight):    {drv:.2f} ± {drv_err:.2f} km/s ({drv_sigma:.1f} σ)")
        if rv_contaminated:
            reasons = []
            if has_nss:
                reasons.append("Spectroscopic/NSS Binary flag")
            if high_ruwe:
                reasons.append("High RUWE (>1.4)")
            if sep_arcsec < 5.0:
                reasons.append(f"Close separation ({sep_arcsec:.2f}\" < 5\" RVS blending window)")
            print(f"  -> RV VETTING: IGNORED FOR BINDING! Reason: {'; '.join(reasons)}.")
            if drv > 3.0 and has_nss:
                print("     (A several-km/s ΔRV here is a classic signature of an inner spectroscopic")
                print("      orbit in a Hierarchical Triple system, NOT an unbound optical pair!)")
        else:
            if drv <= max(3.0, 2.5 * drv_err):
                print("  -> RV VETTING: Clean RVs agree! Confirms 3D common space motion.")
            else:
                print("  -> RV VETTING: CAUTION! Clean RVs differ significantly. Possible unflagged")
                print("     spectroscopic binary (hierarchical triple) or unbound co-moving pair.")

    # --- FINAL PIPELINE VERDICT ---
    print(f"\n{'='*24} FINAL VERDICT {'='*24}")

    if gate1_status == "FAIL" or gate2_status == "FAIL":
        print(">> VERDICT: OPTICAL PAIR (Chance Alignment)")
        print("   Recommendation: SKIP. Unrelated stars at different distances or velocities.")
    elif gate1_status in ("STRONG_PASS", "PASS") and gate2_status in ("PASS", "MARGINAL_PASS", "RESCUED"):
        if gate3_status == "PRIME_ORBITAL":
            triple_tag = " [Likely Hierarchical Multiple!]" if (has_nss or high_ruwe) else ""
            print(f">> VERDICT: HIGH-PRIORITY PHYSICAL BINARY (< 2,000 AU){triple_tag}")
            print("   Recommendation: MEASURE! Prime target for WDS astrometry & long-term orbital baseline.")
        elif gate3_status == "WIDE_BINARY":
            triple_tag = " [Likely Hierarchical Multiple!]" if (has_nss or high_ruwe) else ""
            print(f">> VERDICT: WIDE PHYSICAL / CPM BINARY (2,000 – 20,000 AU){triple_tag}")
            print("   Recommendation: WORTH MEASURING (Optional/Anchor). Gravitationally bound,")
            print("   though orbital motion is very slow; useful for anchoring WDS baselines.")
        else:
            print(">> VERDICT: CO-MOVING PAIR / ULTRA-WIDE ASSOCIATION (> 20,000 AU)")
            print("   Recommendation: LOW PRIORITY. Common origin/motion, likely tidally unbound.")
    else:
        print(">> VERDICT: INDETERMINATE / CO-MOVING CANDIDATE")
        print("   Recommendation: Borderline kinematics (5–10 km/s) or noisy astrometry. Inspect manually.")
    print("=" * 63 + "\n")


if __name__ == "__main__":
    id1, id2 = get_user_input()
    data1, data2 = fetch_pair_data(id1, id2)

    if data1 and data2:
        print_raw_data("Primary (Star A)", data1)
        print_raw_data("Secondary (Star B)", data2)
        analyze_pair(data1, data2)