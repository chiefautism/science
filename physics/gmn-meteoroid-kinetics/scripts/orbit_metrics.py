#!/usr/bin/env python3
"""Vectorized meteoroid orbital similarity criteria: D_SH, D_D (Drummond), and D_H (Jopek)."""
import numpy as np

DEG2RAD = np.pi / 180.0

def _sin_half_I(i1, om1, i2, om2):
    """sin(I/2) where I is the angle between orbital planes (all inputs in radians)."""
    di = i2 - i1
    dom = om2 - om1
    s2 = np.sin(0.5 * di) ** 2 + np.sin(i1) * np.sin(i2) * (np.sin(0.5 * dom) ** 2)
    return np.sqrt(np.clip(s2, 0.0, 1.0))

def _I_angle(i1, om1, i2, om2):
    return 2.0 * np.arcsin(_sin_half_I(i1, om1, i2, om2))

def _pi_diff(i1, w1, om1, i2, w2, om2):
    """Angle Pi_21 between perihelion directions (Southworth-Hawkins 1963), radians."""
    # Exact vector dot product of eccentricity unit vectors P1 . P2
    # P = (cos(om)cos(w) - sin(om)sin(w)cos(i),
    #      sin(om)cos(w) + cos(om)sin(w)cos(i),
    #      sin(w)sin(i))
    c_om1, s_om1 = np.cos(om1), np.sin(om1)
    c_w1, s_w1 = np.cos(w1), np.sin(w1)
    c_i1, s_i1 = np.cos(i1), np.sin(i1)

    c_om2, s_om2 = np.cos(om2), np.sin(om2)
    c_w2, s_w2 = np.cos(w2), np.sin(w2)
    c_i2, s_i2 = np.cos(i2), np.sin(i2)

    px1 = c_om1 * c_w1 - s_om1 * s_w1 * c_i1
    py1 = s_om1 * c_w1 + c_om1 * s_w1 * c_i1
    pz1 = s_w1 * s_i1

    px2 = c_om2 * c_w2 - s_om2 * s_w2 * c_i2
    py2 = s_om2 * c_w2 + c_om2 * s_w2 * c_i2
    pz2 = s_w2 * s_i2

    dot = np.clip(px1 * px2 + py1 * py2 + pz1 * pz2, -1.0, 1.0)
    return np.arccos(dot)

def d_sh(q1, e1, i1_deg, w1_deg, om1_deg, q2, e2, i2_deg, w2_deg, om2_deg):
    """Southworth & Hawkins (1963) D_SH metric. Inputs in AU, unitless, degrees."""
    i1, w1, om1 = i1_deg * DEG2RAD, w1_deg * DEG2RAD, om1_deg * DEG2RAD
    i2, w2, om2 = i2_deg * DEG2RAD, w2_deg * DEG2RAD, om2_deg * DEG2RAD

    I = _I_angle(i1, om1, i2, om2)
    # Southworth-Hawkins pi_21 approximation vs exact angle between perihelia (using exact theta for stability)
    pi_21 = _pi_diff(i1, w1, om1, i2, w2, om2)

    d2 = (e2 - e1) ** 2 + (q2 - q1) ** 2 + (2.0 * np.sin(0.5 * I)) ** 2 + (((e1 + e2) / 2.0) * 2.0 * np.sin(0.5 * pi_21)) ** 2
    return np.sqrt(np.maximum(d2, 0.0))

def d_drummond(q1, e1, i1_deg, w1_deg, om1_deg, q2, e2, i2_deg, w2_deg, om2_deg):
    """Drummond (1981) D_D metric. Inputs in AU, unitless, degrees."""
    i1, w1, om1 = i1_deg * DEG2RAD, w1_deg * DEG2RAD, om1_deg * DEG2RAD
    i2, w2, om2 = i2_deg * DEG2RAD, w2_deg * DEG2RAD, om2_deg * DEG2RAD

    I = _I_angle(i1, om1, i2, om2)
    theta = _pi_diff(i1, w1, om1, i2, w2, om2)

    t1 = ((e2 - e1) / np.maximum(e1 + e2, 1e-9)) ** 2
    t2 = ((q2 - q1) / np.maximum(q1 + q2, 1e-9)) ** 2
    t3 = (I / np.pi) ** 2
    t4 = (((e1 + e2) / 2.0) * (theta / np.pi)) ** 2
    return np.sqrt(np.maximum(t1 + t2 + t3 + t4, 0.0))

def d_jopek(q1, e1, i1_deg, w1_deg, om1_deg, q2, e2, i2_deg, w2_deg, om2_deg):
    """Jopek (1993) D_H hybrid metric."""
    i1, w1, om1 = i1_deg * DEG2RAD, w1_deg * DEG2RAD, om1_deg * DEG2RAD
    i2, w2, om2 = i2_deg * DEG2RAD, w2_deg * DEG2RAD, om2_deg * DEG2RAD

    I = _I_angle(i1, om1, i2, om2)
    pi_21 = _pi_diff(i1, w1, om1, i2, w2, om2)

    d2 = (e2 - e1) ** 2 + ((q2 - q1) / np.maximum(q1 + q2, 1e-9)) ** 2 + (2.0 * np.sin(0.5 * I)) ** 2 + (((e1 + e2) / 2.0) * 2.0 * np.sin(0.5 * pi_21)) ** 2
    return np.sqrt(np.maximum(d2, 0.0))
