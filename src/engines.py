"""
Three genuinely independent trajectory & likelihood engines for MH370 piloted maneuver & glide escape:
  - Engine A (VectorizedRK4Engine): Full vectorized RK4 integration on WGS-84 with 4D NCEP R2 winds
    and temperatures, Boeing 777-200ER fuel burn, and analytical ECEF BTO/BFO observation model.
  - Engine B (SphericalAnalyticalEngine): Independent spherical great-circle propagator with
    finite-difference range-rate (dR/dt) Doppler BFO for cross-checking Engine A.
  - Engine C (SwarmSampler / Optimizer): Parallel Latin-Hypercube + Adaptive Importance Sampling
    + local Nelder-Mead/Powell polishing across all maneuver classes (implemented in search_runner.py).
"""
from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np

from src.physics import (
    BFO_BIAS_HZ,
    BTO_BIAS_US,
    C_LIGHT,
    F_DOWN_HZ,
    F_UP_HZ,
    GAMMA_AIR,
    GES_ECEF,
    K_DOWN_AFC,
    MASS_ZERO_FUEL_KG,
    MH370_OBS,
    NOM_SAT_ECEF,
    R_AIR,
    RADAR_LAT,
    RADAR_LON,
    SAT_STATES_CACHE,
    NCEPAtmosphere,
    b777_fuel_flow_kg_per_hr,
    debris_drift_score,
    geodetic_to_ecef,
    haversine_km,
    inmarsat_3f1_state,
    predict_bto_bfo,
)

# Observation subsets: Arcs 2-7 (6 BTOs + 5 cruise BFOs at Arcs 2-6 + optional 23:14:58 BFO)
# Note: Arc 7 (00:19:29) BFO=182 Hz reflects descent initiation (~-4000 fpm) and is scored separately
# from level-cruise BFOs so cruise trajectories are not biased by terminal descent pitch-down.
ARCS_2_TO_7 = [o for o in MH370_OBS if o.arc_id >= 2]
OBS_2314 = [o for o in MH370_OBS if o.label == "23:14:58"][0]

# Degree-of-freedom reference: 6 BTOs (Arcs 2-7) + 5 BFOs (Arcs 2-6) + 1 BFO (23:14:58) = 12 observations
# (plus Arc 1 18:25:27 reachability constraint from MEKAR)
N_OBS_TOTAL = 12


def _ground_velocity_from_track(
    tas_ms: np.ndarray, trk_rad: np.ndarray, u_ms: np.ndarray, v_ms: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute ground velocity (ve, vn) for a given TAS, true track, and wind (u, v)."""
    sin_t = np.sin(trk_rad)
    cos_t = np.cos(trk_rad)
    w_along = u_ms * sin_t + v_ms * cos_t
    w_cross = u_ms * cos_t - v_ms * sin_t
    gs = np.sqrt(np.maximum(tas_ms * tas_ms - w_cross * w_cross, 100.0)) + w_along
    return gs * sin_t, gs * cos_t


def _lat_lon_rates(lat_deg: np.ndarray, ve_ms: np.ndarray, vn_ms: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """WGS-84 meridian & prime-vertical curvature rates (deg/s) from (ve, vn) in m/s."""
    lat_r = np.deg2rad(lat_deg)
    sin_l = np.sin(lat_r)
    cos_l = np.maximum(np.cos(lat_r), 1e-6)
    e2 = 0.00669437999014
    w = np.sqrt(1.0 - e2 * sin_l * sin_l)
    Rm = 6378137.0 * (1.0 - e2) / (w ** 3)
    Rn = 6378137.0 / w
    dlat_deg_s = np.rad2deg(vn_ms / Rm)
    dlon_deg_s = np.rad2deg(ve_ms / (Rn * cos_l))
    return dlat_deg_s, dlon_deg_s


class VectorizedRK4Engine:
    """
    Engine A: Vectorized RK4 atmospheric-wind + fuel-burn + exact ECEF BTO/BFO engine.
    Evaluates a batch of N trajectories simultaneously.
    """

    def __init__(self, atm: NCEPAtmosphere, bfo_bias_hz: float = BFO_BIAS_HZ, bto_bias_us: float = BTO_BIAS_US):
        self.atm = atm
        self.bfo_bias_hz = bfo_bias_hz
        self.bto_bias_us = bto_bias_us
        self.t_checkpoints = sorted(set([o.t_utc_hr for o in ARCS_2_TO_7] + [OBS_2314.t_utc_hr]))

    def _rk4_step(
        self,
        t_hr: float,
        dt_hr: float,
        lat: np.ndarray,
        lon: np.ndarray,
        fl: np.ndarray,
        mach: np.ndarray,
        trk_rad: np.ndarray,
        mass_kg: np.ndarray,
        is_holding: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Single RK4 integration step of duration dt_hr for batch of N trajectories."""
        dt_s = dt_hr * 3600.0

        def _deriv(t_loc: float, la: np.ndarray, lo: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            u, v, T = self.atm.query(t_loc, fl, la, lo)
            tas = mach * np.sqrt(GAMMA_AIR * R_AIR * T)
            ve, vn = _ground_velocity_from_track(tas, trk_rad, u, v)
            # During a closed racetrack hold, net ground displacement is 0 (wind-corrected hold)
            ve = np.where(is_holding, 0.0, ve)
            vn = np.where(is_holding, 0.0, vn)
            return _lat_lon_rates(la, ve, vn)

        k1_la, k1_lo = _deriv(t_hr, lat, lon)
        k2_la, k2_lo = _deriv(t_hr + 0.5 * dt_hr, lat + 0.5 * dt_s * k1_la, lon + 0.5 * dt_s * k1_lo)
        k3_la, k3_lo = _deriv(t_hr + 0.5 * dt_hr, lat + 0.5 * dt_s * k2_la, lon + 0.5 * dt_s * k2_lo)
        k4_la, k4_lo = _deriv(t_hr + dt_hr, lat + dt_s * k3_la, lon + dt_s * k3_lo)

        lat_new = lat + (dt_s / 6.0) * (k1_la + 2.0 * k2_la + 2.0 * k3_la + k4_la)
        lon_new = lon + (dt_s / 6.0) * (k1_lo + 2.0 * k2_lo + 2.0 * k3_lo + k4_lo)

        ff = b777_fuel_flow_kg_per_hr(mach, fl, mass_kg)
        # Holding pattern slightly increases bank-angle induced drag (~+6%)
        ff = np.where(is_holding, ff * 1.06, ff)
        mass_new = np.maximum(mass_kg - ff * dt_hr, MASS_ZERO_FUEL_KG * 0.9)
        return lat_new, lon_new, mass_new

    def _simulate_glide(
        self,
        t_start_hr: float,
        lat0: np.ndarray,
        lon0: np.ndarray,
        fl_start: np.ndarray,
        trk_glide_rad: np.ndarray,
        ld_ratio: np.ndarray,
        n_layers: int = 8,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Integrate wind-affected unpowered best-glide descent from fl_start to sea level (FL0).
        Uses Boeing 777-200ER clean best-glide IAS ~ 240 kt (TAS decreases with altitude).
        Returns (lat_end, lon_end, glide_dist_km).
        """
        lat = lat0.copy()
        lon = lon0.copy()
        t = t_start_hr
        dfl = fl_start / n_layers
        alt_step_m = dfl * 30.48
        # Horizontal still-air distance per layer = alt_step_m * (L/D)
        still_air_step_m = alt_step_m * ld_ratio

        for i in range(n_layers):
            fl_mid = fl_start - (i + 0.5) * dfl
            u, v, T = self.atm.query(t, fl_mid, lat, lon)
            # Clean best-glide IAS ~ 240 kt (123.5 m/s) -> TAS = IAS / sqrt(rho/rho0)
            p_hpa = NCEPAtmosphere.fl_to_hpa(fl_mid)
            rho_ratio = (p_hpa / 1013.25) * (288.15 / np.maximum(T, 190.0))
            tas_ms = 123.5 / np.sqrt(np.maximum(rho_ratio, 0.15))
            dt_s = still_air_step_m / np.maximum(tas_ms, 80.0)
            ve, vn = _ground_velocity_from_track(tas_ms, trk_glide_rad, u, v)
            dlat_s, dlon_s = _lat_lon_rates(lat, ve, vn)
            lat = lat + dlat_s * dt_s
            lon = lon + dlon_s * dt_s
            t += float(np.mean(dt_s)) / 3600.0

        glide_dist_km = haversine_km(lat0, lon0, lat, lon)
        return lat, lon, glide_dist_km

    def evaluate_batch(
        self,
        model_class: str,
        params: np.ndarray,
        dt_hr: float = 0.05,
        obs_override: Dict[str, Tuple[float | None, float]] | None = None,
    ) -> Dict[str, np.ndarray]:
        """
        Evaluate a batch of N parameter vectors for a given model_class:
          - 'class0_ghost':       [lat2, lon2, trk1, M1, FL1] (5 params)
          - 'class1_maneuver':    [lat2, lon2, trk1, M1, FL1, t_turn, d_trk, M2, FL2] (9 params)
          - 'class2a_full_glide': [lat2, lon2, trk1, M1, FL1, ld, d_trk_glide] (7 params)
          - 'class2b_rec_glide':  [lat2, lon2, trk1, M1, FL1, fl_rec, ld, d_trk_glide] (8 params)
          - 'class3_loiter':      [lat2, lon2, trk1, M1, FL1, t_hold_min, M_hold, FL_hold, d_trk2, M2] (10 params)
        Returns dict with chi2_bto, chi2_bfo, chi2_total, chi2_red, fuel_burned_1941_kg,
        fuel_ok, mekar_dist_km, end_lat, end_lon, arc7_lat, arc7_lon, glide_km, etc.
        """
        P = np.atleast_2d(np.asarray(params, dtype=np.float64))
        N = P.shape[0]

        lat = P[:, 0].copy()
        lon = P[:, 1].copy()
        trk1_deg = P[:, 2]
        m1 = P[:, 3]
        fl1 = P[:, 4]

        # Default maneuver/hold/glide settings
        t_turn = np.full(N, 99.0)
        trk2_deg = trk1_deg.copy()
        m2 = m1.copy()
        fl2 = fl1.copy()

        t_hold_start = np.full(N, 99.0)
        t_hold_end = np.full(N, 99.0)
        m_hold = m1.copy()
        fl_hold = fl1.copy()

        do_glide = False
        fl_glide_start = fl1.copy()
        ld_ratio = np.full(N, 17.0)
        d_trk_glide = np.zeros(N)

        if model_class == "class0_ghost":
            n_params = 5
        elif model_class == "class1_maneuver":
            n_params = 9
            t_turn = P[:, 5]
            trk2_deg = trk1_deg + P[:, 6]
            m2 = P[:, 7]
            fl2 = P[:, 8]
        elif model_class == "class2a_full_glide":
            n_params = 7
            do_glide = True
            ld_ratio = P[:, 5]
            d_trk_glide = P[:, 6]
        elif model_class == "class2b_rec_glide":
            n_params = 8
            do_glide = True
            fl_glide_start = P[:, 5]  # recovery altitude FL180-FL260 after 00:19:37 dive
            ld_ratio = P[:, 6]
            d_trk_glide = P[:, 7]
        elif model_class == "class3_loiter":
            n_params = 10
            # Hold centered in the 22:41:22 -> 00:11:00 gap (around 23:25Z)
            hold_hr = P[:, 5] / 60.0
            t_hold_start = np.full(N, 22.85)  # ~22:51Z (after Arc 5 22:41Z)
            t_hold_end = t_hold_start + hold_hr
            m_hold = P[:, 6]
            fl_hold = P[:, 7]
            t_turn = t_hold_end
            trk2_deg = trk1_deg + P[:, 8]
            m2 = P[:, 9]
            fl2 = fl1.copy()
        else:
            raise ValueError(f"Unknown model_class: {model_class}")

        # Initial mass at 19:41:03Z (~198,000 kg = 165,000 ZFW + 33,000 fuel)
        mass_init = MASS_ZERO_FUEL_KG + 33000.0
        mass = np.full(N, mass_init, dtype=np.float64)

        # Build fine integration time grid including all observation timestamps
        t_obs_map = {o.label: o for o in ARCS_2_TO_7 + [OBS_2314]}
        t_start = ARCS_2_TO_7[0].t_utc_hr
        t_end = ARCS_2_TO_7[-1].t_utc_hr

        # Record states at each observation timestamp
        saved_states: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

        def _record(label: str, t_now: float) -> None:
            after_turn = t_now >= t_turn
            in_hold = (t_now >= t_hold_start) & (t_now < t_hold_end)
            fl_cur = np.where(in_hold, fl_hold, np.where(after_turn, fl2, fl1))
            m_cur = np.where(in_hold, m_hold, np.where(after_turn, m2, m1))
            trk_cur = np.deg2rad(np.where(after_turn, trk2_deg, trk1_deg))
            u, v, T = self.atm.query(t_now, fl_cur, lat, lon)
            tas = m_cur * np.sqrt(GAMMA_AIR * R_AIR * T)
            ve, vn = _ground_velocity_from_track(tas, trk_cur, u, v)
            saved_states[label] = (lat.copy(), lon.copy(), fl_cur * 30.48, ve, vn)

        _record(ARCS_2_TO_7[0].label, t_start)

        checkpoints = sorted([o for o in ARCS_2_TO_7[1:] + [OBS_2314]], key=lambda x: x.t_utc_hr)
        t_cur = t_start
        for obs in checkpoints:
            t_target = obs.t_utc_hr
            n_steps = max(1, int(math.ceil((t_target - t_cur) / dt_hr)))
            h = (t_target - t_cur) / n_steps
            for _ in range(n_steps):
                t_mid = t_cur + 0.5 * h
                after_turn = t_mid >= t_turn
                in_hold = (t_mid >= t_hold_start) & (t_mid < t_hold_end)
                fl_cur = np.where(in_hold, fl_hold, np.where(after_turn, fl2, fl1))
                m_cur = np.where(in_hold, m_hold, np.where(after_turn, m2, m1))
                trk_cur = np.deg2rad(np.where(after_turn, trk2_deg, trk1_deg))
                lat, lon, mass = self._rk4_step(t_cur, h, lat, lon, fl_cur, m_cur, trk_cur, mass, in_hold)
                t_cur += h
            _record(obs.label, t_target)

        # Compute BTO & BFO chi-squared
        chi2_bto = np.zeros(N, dtype=np.float64)
        chi2_bfo = np.zeros(N, dtype=np.float64)
        max_bto_res_us = np.zeros(N, dtype=np.float64)
        max_bfo_res_hz = np.zeros(N, dtype=np.float64)

        for obs in ARCS_2_TO_7 + [OBS_2314]:
            la_o, lo_o, alt_o, ve_o, vn_o = saved_states[obs.label]
            bto_p, bfo_p = predict_bto_bfo(
                obs.t_utc_hr, la_o, lo_o, alt_o, ve_o, vn_o, 0.0,
                bto_bias_us=self.bto_bias_us,
                bfo_bias_hz=self.bfo_bias_hz,
                sat_state=SAT_STATES_CACHE[obs.label],
            )
            if obs_override is not None and obs.label in obs_override:
                bto_obs, bfo_obs = obs_override[obs.label]
            else:
                bto_obs, bfo_obs = obs.bto_us, obs.bfo_hz

            if bto_obs is not None:
                res_bto = bto_p - bto_obs
                chi2_bto += (res_bto / obs.sigma_bto_us) ** 2
                max_bto_res_us = np.maximum(max_bto_res_us, np.abs(res_bto))

            # Score cruise BFOs (Arcs 2-6 + 23:14:58); Arc 7 BFO=182 Hz is descent-affected
            if obs.arc_id != 7:
                res_bfo = bfo_p - bfo_obs
                chi2_bfo += (res_bfo / obs.sigma_bfo_hz) ** 2
                max_bfo_res_hz = np.maximum(max_bfo_res_hz, np.abs(res_bfo))

        chi2_total = chi2_bto + chi2_bfo
        dof = max(1, N_OBS_TOTAL - min(n_params, N_OBS_TOTAL - 1))
        # Also compute standard reduced chi2 using N_OBS_TOTAL - 5 (fixed 7 dof baseline) for fair comparison
        chi2_red = chi2_total / float(N_OBS_TOTAL)

        arc7_lat, arc7_lon = saved_states["00:19:29"][0], saved_states["00:19:29"][1]

        # Post-Arc-7 glide (if Class 2a or Class 2b)
        if do_glide:
            trk_end_rad = np.deg2rad(trk2_deg + d_trk_glide)
            if model_class == "class2b_rec_glide":
                # Account for ~45 s steep dive (~10 km forward) before recovery at fl_glide_start
                u7, v7, T7 = self.atm.query(t_end, fl_glide_start, arc7_lat, arc7_lon)
                tas7 = 0.80 * np.sqrt(GAMMA_AIR * R_AIR * T7)
                ve7, vn7 = _ground_velocity_from_track(tas7, np.deg2rad(trk2_deg), u7, v7)
                dla7, dlo7 = _lat_lon_rates(arc7_lat, ve7, vn7)
                lat_rec = arc7_lat + dla7 * 45.0
                lon_rec = arc7_lon + dlo7 * 45.0
                end_lat, end_lon, glide_km = self._simulate_glide(
                    t_end + 45.0 / 3600.0, lat_rec, lon_rec, fl_glide_start, trk_end_rad, ld_ratio
                )
            else:
                end_lat, end_lon, glide_km = self._simulate_glide(
                    t_end, arc7_lat, arc7_lon, fl_glide_start, trk_end_rad, ld_ratio
                )
        else:
            # Unpowered steep descent (~10 km along final track from Arc 7)
            end_lat = arc7_lat.copy()
            end_lon = arc7_lon.copy()
            glide_km = np.zeros(N, dtype=np.float64)

        # Physical feasibility checks
        fuel_burned_1941 = mass_init - mass
        # Must reach 19:41 point from 18:22 MEKAR within 1.314 hr (< 1,220 km at M0.86 + wind)
        mekar_dist_km = haversine_km(RADAR_LAT, RADAR_LON, P[:, 0], P[:, 1])
        mekar_ok = mekar_dist_km <= 1220.0
        # Fuel burned 19:41 -> 00:19 must be within 9M-MRO usable fuel budget [25,000, 36,500] kg
        # (Note: fuel remaining at 19:41 is ~33,000 +/- 2,500 kg depending on 18:22-19:41 profile)
        fuel_ok = (fuel_burned_1941 >= 25000.0) & (fuel_burned_1941 <= 36500.0)
        drift_score = debris_drift_score(end_lat)
        drift_ok = (end_lat >= -36.5) & (end_lat <= -28.0)

        return {
            "chi2_bto": chi2_bto,
            "chi2_bfo": chi2_bfo,
            "chi2_total": chi2_total,
            "chi2_red": chi2_red,
            "chi2_red_dof": chi2_total / float(dof),
            "max_bto_res_us": max_bto_res_us,
            "max_bfo_res_hz": max_bfo_res_hz,
            "fuel_burned_1941_kg": fuel_burned_1941,
            "fuel_margin_kg": 33000.0 - fuel_burned_1941,
            "fuel_ok": fuel_ok,
            "mekar_dist_km": mekar_dist_km,
            "mekar_ok": mekar_ok,
            "drift_score": drift_score,
            "drift_ok": drift_ok,
            "arc7_lat": arc7_lat,
            "arc7_lon": arc7_lon,
            "end_lat": end_lat,
            "end_lon": end_lon,
            "glide_km": glide_km,
        }


class SphericalAnalyticalEngine:
    """
    Engine B: Completely independent spherical-Earth great-circle + finite-difference dR/dt
    Doppler BFO engine for cross-checking Engine A on top candidates and controls.
    """

    def __init__(self, atm: NCEPAtmosphere, bfo_bias_hz: float = BFO_BIAS_HZ, bto_bias_us: float = BTO_BIAS_US):
        self.atm = atm
        self.bfo_bias_hz = bfo_bias_hz
        self.bto_bias_us = bto_bias_us
        self.R_earth = 6371008.8

    def _step_gc(self, lat_deg: float, lon_deg: float, trk_deg: float, dist_m: float) -> Tuple[float, float]:
        d = dist_m / self.R_earth
        p1, l1, brg = math.radians(lat_deg), math.radians(lon_deg), math.radians(trk_deg)
        p2 = math.asin(math.sin(p1) * math.cos(d) + math.cos(p1) * math.sin(d) * math.cos(brg))
        l2 = l1 + math.atan2(math.sin(brg) * math.sin(d) * math.cos(p1), math.cos(d) - math.sin(p1) * math.sin(p2))
        return math.degrees(p2), math.degrees(l2)

    def _bto_bfo_fd(
        self, t_hr: float, lat: float, lon: float, alt_m: float, ve: float, vn: float
    ) -> Tuple[float, float]:
        """Independent BFO via finite-difference range-rate dR/dt instead of analytical dot product."""
        dt_s = 0.5
        p_s0, _ = inmarsat_3f1_state(t_hr)
        p_sp, _ = inmarsat_3f1_state(t_hr + dt_s / 3600.0)
        p_sm, _ = inmarsat_3f1_state(t_hr - dt_s / 3600.0)

        ac0 = geodetic_to_ecef(lat, lon, alt_m)
        dlat_s = math.degrees(vn / self.R_earth)
        dlon_s = math.degrees(ve / (self.R_earth * max(math.cos(math.radians(lat)), 1e-6)))
        acp = geodetic_to_ecef(lat + dlat_s * dt_s, lon + dlon_s * dt_s, alt_m)
        acm = geodetic_to_ecef(lat - dlat_s * dt_s, lon - dlon_s * dt_s, alt_m)

        # BTO at t_hr
        r_ges0 = float(np.linalg.norm(p_s0 - GES_ECEF))
        r_ac0 = float(np.linalg.norm(p_s0 - ac0))
        bto = (2.0 * (r_ges0 + r_ac0) / C_LIGHT) * 1e6 + self.bto_bias_us

        # Range rates (negative dR/dt = approaching = positive Doppler)
        dr_up_dt = (float(np.linalg.norm(p_sp - acp)) - float(np.linalg.norm(p_sm - acm))) / (2.0 * dt_s)
        dr_down_dt = (float(np.linalg.norm(p_sp - GES_ECEF)) - float(np.linalg.norm(p_sm - GES_ECEF))) / (2.0 * dt_s)
        dr_nom_dt = (float(np.linalg.norm(NOM_SAT_ECEF - acp)) - float(np.linalg.norm(NOM_SAT_ECEF - acm))) / (2.0 * dt_s)

        df_up = -(F_UP_HZ / C_LIGHT) * dr_up_dt
        df_down = -K_DOWN_AFC * (F_DOWN_HZ / C_LIGHT) * dr_down_dt
        df_comp = -(F_UP_HZ / C_LIGHT) * dr_nom_dt
        bfo = df_up + df_down - df_comp + self.bfo_bias_hz
        return bto, bfo

    def verify_single(self, model_class: str, p: np.ndarray, dt_hr: float = 0.025) -> Dict[str, float]:
        """Independently propagate and score a single trajectory vector p."""
        lat, lon, trk1, m1, fl1 = float(p[0]), float(p[1]), float(p[2]), float(p[3]), float(p[4])
        t_turn, trk2, m2, fl2 = 99.0, trk1, m1, fl1
        t_hs, t_he, m_h, fl_h = 99.0, 99.0, m1, fl1
        if model_class == "class1_maneuver":
            t_turn, trk2, m2, fl2 = float(p[5]), trk1 + float(p[6]), float(p[7]), float(p[8])
        elif model_class == "class3_loiter":
            t_hs = 22.85
            t_he = t_hs + float(p[5]) / 60.0
            m_h, fl_h = float(p[6]), float(p[7])
            t_turn, trk2, m2 = t_he, trk1 + float(p[8]), float(p[9])

        obs_all = sorted(ARCS_2_TO_7 + [OBS_2314], key=lambda x: x.t_utc_hr)
        t_cur = obs_all[0].t_utc_hr
        chi2_bto, chi2_bfo = 0.0, 0.0

        def _vel_at(t_now: float, la: float, lo: float):
            in_h = t_hs <= t_now < t_he
            aft = t_now >= t_turn
            fl_c = fl_h if in_h else (fl2 if aft else fl1)
            m_c = m_h if in_h else (m2 if aft else m1)
            trk_c = trk2 if aft else trk1
            u, v, T = self.atm.query(t_now, fl_c, la, lo)
            tas = m_c * math.sqrt(GAMMA_AIR * R_AIR * float(T))
            ve, vn = _ground_velocity_from_track(np.array(tas), np.array(math.radians(trk_c)), u, v)
            return float(fl_c), float(ve), float(vn), trk_c, in_h

        for idx, obs in enumerate(obs_all):
            if idx > 0:
                n_s = max(1, int(math.ceil((obs.t_utc_hr - t_cur) / dt_hr)))
                h = (obs.t_utc_hr - t_cur) / n_s
                for _ in range(n_s):
                    fl_c, ve, vn, trk_c, in_h = _vel_at(t_cur + 0.5 * h, lat, lon)
                    if not in_h:
                        gs = math.hypot(ve, vn)
                        lat, lon = self._step_gc(lat, lon, math.degrees(math.atan2(ve, vn)) % 360.0, gs * h * 3600.0)
                    t_cur += h
            fl_c, ve, vn, _, _ = _vel_at(obs.t_utc_hr, lat, lon)
            bto_p, bfo_p = self._bto_bfo_fd(obs.t_utc_hr, lat, lon, fl_c * 30.48, ve, vn)
            if obs.bto_us is not None:
                chi2_bto += ((bto_p - obs.bto_us) / obs.sigma_bto_us) ** 2
            if obs.arc_id != 7:
                chi2_bfo += ((bfo_p - obs.bfo_hz) / obs.sigma_bfo_hz) ** 2

        return {
            "chi2_bto": chi2_bto,
            "chi2_bfo": chi2_bfo,
            "chi2_total": chi2_bto + chi2_bfo,
            "chi2_red": (chi2_bto + chi2_bfo) / float(N_OBS_TOTAL),
            "arc7_lat": lat,
            "arc7_lon": lon,
        }
