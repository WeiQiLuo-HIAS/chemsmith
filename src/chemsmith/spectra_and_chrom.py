"""ChemSmith Pro v0.8.9 Core 2: Publication-Grade HRMS Isotope Cluster, Chiral HPLC/GC & UV-Vis/IR/FL Vector Engine.

Agent-First Design (zero Origin font mismatches, zero manual curve math, direct CSV/TXT data support):
1. `add_hrms_isotope_plot`: Offline exact natural-abundance isotopic envelope convolution for any
   canvas molecule (auto-expanding abbreviations!), SMILES, or formula (including Cl 3:1, Br 1:1,
   Pd, Pt, Ru, S, B patterns), computes `[M+H]+` / `[M+Na]+` / `[M-H]-` / `[M]+` exact m/z,
   optionally overlays experimental `measured_mz` with exact `ppm` error readout.
2. `add_chiral_hplc_trace`: Generates publication-ready chiral HPLC / GC chromatograms from semantic
   parameters (`rt_major`, `rt_minor`, `ee_pct`, `racemic=True`) OR raw 2-column CSV/TXT experimental
   data, automatically annotating retention times (`t_R`), area percentages, and `ee %`.
3. `add_spectrum_plot`: Unified pure-vector `uv_vis`, `fluorescence`, and `ir` (authentic reversed
   4000 -> 400 cm^-1 wavenumber axis with downward %T transmittance peaks!) plotter accepting either
   semantic peak lists or real experimental CSV/TXT files.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem

from .electrochem_and_thermo import _polyline_segments
from .labware_and_tlc import _resolve_center
from .reaction_workflow import _unique_name
from .surgical import _build_expanded_rdkit_from_mol, _get_mol_item
from .top_journal_primitives import make_vector_text, register_canvas_item, style_metrics
from .workbench.canvas import Canvas, _VectorDrawingItem
from .workbench.mol import _DEFAULT_BL
from .workbench.rich import normalize_hex_color

__all__ = [
    "simulate_hrms_isotope_cluster",
    "add_hrms_isotope_plot",
    "add_chiral_hplc_trace",
    "add_spectrum_plot",
]

_ELECTRON_MASS = 0.00054858

# Exact isotopic masses & natural abundances for common organic + catalytic elements
_ISOTOPE_TABLE: Dict[str, Tuple[Tuple[float, float], ...]] = {
    "H": ((1.00782503, 0.999885), (2.01410178, 0.000115)),
    "B": ((10.0129369, 0.199), (11.0093054, 0.801)),
    "C": ((12.0000000, 0.9893), (13.0033548, 0.0107)),
    "N": ((14.0030740, 0.99636), (15.0001089, 0.00364)),
    "O": ((15.9949146, 0.99757), (16.9991317, 0.00038), (17.9991596, 0.00205)),
    "F": ((18.9984032, 1.0),),
    "Na": ((22.9897693, 1.0),),
    "Si": ((27.9769265, 0.92223), (28.9764947, 0.04685), (29.9737702, 0.03092)),
    "P": ((30.9737616, 1.0),),
    "S": ((31.9720710, 0.9499), (32.9714588, 0.0075), (33.9678669, 0.0425)),
    "Cl": ((34.9688527, 0.7576), (36.9659026, 0.2424)),
    "K": ((38.9637067, 0.93258), (40.9618258, 0.06730)),
    "Br": ((78.9183371, 0.5069), (80.9162906, 0.4931)),
    "I": ((126.904473, 1.0),),
    "Fe": ((53.939609, 0.05845), (55.934936, 0.91754), (56.935393, 0.02119)),
    "Cu": ((62.929597, 0.6915), (64.927789, 0.3085)),
    "Pd": ((101.905609, 0.0102), (103.904036, 0.1114), (104.905085, 0.2233), (105.903486, 0.2733), (107.903892, 0.2646), (109.905153, 0.1172)),
    "Pt": ((193.962680, 0.3286), (194.964791, 0.3378), (195.964951, 0.2521), (197.967893, 0.0736)),
    "Ru": ((95.907598, 0.0554), (98.905939, 0.1276), (99.904219, 0.1260), (100.905582, 0.1706), (101.904349, 0.3155), (103.905433, 0.1862)),
}

_FORMULA_TOKEN_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def _parse_formula_counts(formula: str) -> Counter:
    cnt: Counter = Counter()
    for sym, num in _FORMULA_TOKEN_RE.findall(str(formula or "").strip()):
        cnt[sym] += int(num) if num else 1
    return cnt


def _counts_from_target(target: str, wb: Optional[Canvas] = None) -> Tuple[Counter, str]:
    s = str(target or "").strip()
    rmol = None
    if wb is not None:
        try:
            _, live_m = _get_mol_item(wb, s)
            rmol = _build_expanded_rdkit_from_mol(live_m)
        except Exception:
            rmol = None
    if rmol is None:
        try:
            rmol = Chem.MolFromSmiles(s)
        except Exception:
            rmol = None
    if rmol is not None:
        mh = Chem.AddHs(rmol)
        cnt: Counter = Counter()
        for a in mh.GetAtoms():
            if a.GetAtomicNum() > 0:
                cnt[a.GetSymbol()] += 1
        return cnt, s
    # Fallback: treat as molecular formula like "C12H10BrClO"
    cnt = _parse_formula_counts(s)
    if not cnt:
        raise ValueError(f"Could not resolve '{target}' as canvas molecule, SMILES, or formula.")
    return cnt, s


def _convolve_dist(
    dist_a: Dict[int, Tuple[float, float]],
    dist_b: Dict[int, Tuple[float, float]],
    *,
    prune: float = 1e-5,
) -> Dict[int, Tuple[float, float]]:
    """Convolve two discrete mass-offset distributions keyed by nominal integer mass bin."""
    out: Dict[int, Tuple[float, float]] = {}
    for k1, (m1, p1) in dist_a.items():
        if p1 < prune:
            continue
        for k2, (m2, p2) in dist_b.items():
            p = p1 * p2
            if p < prune:
                continue
            k = k1 + k2
            m = m1 + m2
            if k in out:
                om, op = out[k]
                np = op + p
                out[k] = ((om * op + m * p) / np, np)
            else:
                out[k] = (m, p)
    return out


def _pow_dist(base: Dict[int, Tuple[float, float]], n: int) -> Dict[int, Tuple[float, float]]:
    res: Dict[int, Tuple[float, float]] = {0: (0.0, 1.0)}
    cur = dict(base)
    exp = int(n)
    while exp > 0:
        if exp & 1:
            res = _convolve_dist(res, cur)
        exp >>= 1
        if exp > 0:
            cur = _convolve_dist(cur, cur)
    return res


def simulate_hrms_isotope_cluster(
    target: str,
    *,
    wb: Optional[Canvas] = None,
    adduct: str = "M+H",
    max_peaks: int = 8,
) -> Dict[str, Any]:
    """Simulate exact HRMS isotopic distribution for a canvas molecule, SMILES, or formula."""
    cnt, label = _counts_from_target(target, wb=wb)
    ion_cnt = Counter(cnt)
    ad = str(adduct or "M+H").strip().upper().replace(" ", "")
    charge = 1
    charge_sign = +1
    if ad in ("M+H", "[M+H]+", "MH+"):
        ion_cnt["H"] += 1
        ad_disp = "[M+H]+"
    elif ad in ("M+NA", "[M+NA]+"):
        ion_cnt["Na"] += 1
        ad_disp = "[M+Na]+"
    elif ad in ("M+K", "[M+K]+"):
        ion_cnt["K"] += 1
        ad_disp = "[M+K]+"
    elif ad in ("M-H", "[M-H]-"):
        ion_cnt["H"] = max(0, ion_cnt["H"] - 1)
        charge_sign = -1
        ad_disp = "[M-H]-"
    elif ad in ("M+", "[M]+", "M"):
        ad_disp = "[M]+"
    elif ad in ("M+2H", "[M+2H]2+"):
        ion_cnt["H"] += 2
        charge = 2
        ad_disp = "[M+2H]2+"
    else:
        ion_cnt["H"] += 1
        ad_disp = "[M+H]+"

    pt = Chem.GetPeriodicTable()
    dist: Dict[int, Tuple[float, float]] = {0: (0.0, 1.0)}
    for el, n_el in ion_cnt.items():
        if n_el <= 0:
            continue
        if el in _ISOTOPE_TABLE:
            iso_list = _ISOTOPE_TABLE[el]
        else:
            z = int(pt.GetAtomicNumber(el))
            m0 = float(pt.GetMostCommonIsotopeMass(z)) if z > 0 else 12.0
            iso_list = ((m0, 1.0),)
        base_d: Dict[int, Tuple[float, float]] = {}
        for m_val, prob in iso_list:
            k_nom = int(round(m_val))
            base_d[k_nom] = (m_val, prob)
        dist = _convolve_dist(dist, _pow_dist(base_d, n_el))

    peaks_raw = []
    for _k, (mass, prob) in sorted(dist.items(), key=lambda kv: kv[1][0]):
        mz = (mass - charge_sign * charge * _ELECTRON_MASS) / float(charge)
        peaks_raw.append((mz, prob))
    if not peaks_raw:
        raise ValueError("Isotope simulation returned empty peak list.")

    max_p = max(p for _, p in peaks_raw)
    peaks = [
        {"mz": round(mz, 4), "rel_intensity": round((p / max_p) * 100.0, 2)}
        for mz, p in peaks_raw
        if (p / max_p) >= 0.008
    ][: max(3, int(max_peaks))]

    base_peak = max(peaks, key=lambda d: d["rel_intensity"])
    mono_peak = peaks[0]
    return {
        "ok": True,
        "source": label,
        "adduct": ad_disp,
        "monoisotopic_mz": mono_peak["mz"],
        "base_peak_mz": base_peak["mz"],
        "peaks": peaks,
    }


def add_hrms_isotope_plot(
    wb: Canvas,
    target: str,
    *,
    adduct: str = "M+H",
    measured_mz: Optional[float] = None,
    title: Optional[str] = None,
    color: str = "#1D4ED8",
    target_anchor: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 6.8,
    height_bl: float = 4.6,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Plot publication-grade simulated HRMS isotopic cluster with optional measured m/z & ppm error overlay."""
    sim = simulate_hrms_isotope_cluster(target, wb=wb, adduct=adduct)
    peaks = sim["peaks"]
    mzs = [p["mz"] for p in peaks]
    x_lo = min(mzs) - 0.8
    x_hi = max(mzs) + 0.8
    if measured_mz is not None:
        x_lo = min(x_lo, float(measured_mz) - 0.6)
        x_hi = max(x_hi, float(measured_mz) + 0.6)

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(5.2, float(width_bl)) * bl
    h_pt = max(3.6, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target_anchor, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    col_hex = normalize_hex_color(color, default="#1D4ED8")
    lsz = max(5.6, min(sm["label_size"] * 0.74, bl * 0.42))
    px0, px1 = x0 + 0.45 * bl, x1 - 0.28 * bl
    py0, py1 = y0 + 0.98 * bl, y1 - 0.92 * bl
    pw, ph = max(20.0, px1 - px0), max(20.0, py1 - py0)

    def map_x(v: float) -> float:
        return px0 + ((v - x_lo) / max(1e-4, x_hi - x_lo)) * pw

    def map_y(pct: float) -> float:
        return py1 - (max(0.0, min(100.0, pct)) / 100.0) * (0.66 * ph)

    rects = [{"x0": px0, "y0": py0, "x1": px1, "y1": py1, "fill": "#FFFFFF", "stroke": "#334155", "line_width": lw * 0.95, "rx": 1.2, "layer": "bg"}]
    lines: List[Dict[str, Any]] = []
    texts: List[Any] = []

    labeled_xs: List[float] = []
    min_lbl_dx = max(18.0, 1.55 * bl)
    # Sort peaks highest-first so the most prominent peaks (e.g. Br M and M+2) win label slots without overlapping
    for pk in sorted(peaks, key=lambda d: -d["rel_intensity"]):
        xp = map_x(pk["mz"])
        yp = map_y(pk["rel_intensity"])
        lines.append({"x0": xp, "y0": py1, "x1": xp, "y1": yp, "color": col_hex, "line_width": max(1.1, lw * 1.6), "layer": "foreground"})
        if pk["rel_intensity"] >= 25.0 and all(abs(xp - ox) >= min_lbl_dx for ox in labeled_xs):
            texts.append(make_vector_text(f"{pk['mz']:.4f}", xp, yp - 0.30 * bl, size=lsz * 0.80, color=col_hex, bold=(pk["rel_intensity"] >= 99.0)))
            labeled_xs.append(xp)

    error_ppm: Optional[float] = None
    if measured_mz is not None:
        m_val = float(measured_mz)
        ref_pk = min(peaks, key=lambda c: abs(c["mz"] - m_val))
        ref_mz = ref_pk["mz"]
        error_ppm = round(((m_val - ref_mz) / max(1.0, ref_mz)) * 1e6, 2)
        xm = map_x(m_val)
        # Keep measured red dashed guide neatly terminating at the reference peak top (NEVER stabbing through peak m/z label!)
        y_top_red = map_y(ref_pk["rel_intensity"])
        lines.append({"x0": xm, "y0": y_top_red, "x1": xm, "y1": py1, "color": "#DC2626", "line_width": lw * 1.0, "dashed": True, "layer": "foreground"})
        # Place Found + ppm badge cleanly above top-right plot border (mirroring Rel. Int. (%) on top-left)
        texts.append(make_vector_text(f"Found {m_val:.4f} ({error_ppm:+.1f} ppm)", px1, py0 - 0.28 * bl, size=lsz * 0.80, color="#DC2626", bold=True, just="right"))

    for tv in (peaks[0]["mz"], peaks[-1]["mz"]):
        tx = map_x(tv)
        lines.append({"x0": tx, "y0": py1, "x1": tx, "y1": py1 + 0.18 * bl, "color": "#334155", "line_width": lw * 0.85, "layer": "foreground"})
        texts.append(make_vector_text(f"{tv:.1f}", tx, py1 + 0.42 * bl, size=lsz * 0.82, color="#475569"))

    texts.append(make_vector_text("m/z", 0.5 * (px0 + px1), py1 + 0.82 * bl, size=lsz * 0.92, color="#0F172A", bold=True, italic=True))
    texts.append(make_vector_text("Rel. Int. (%)", px0, py0 - 0.28 * bl, size=lsz * 0.80, color="#475569", bold=True, just="left"))
    ad_pretty = sim["adduct"].replace("]+", "]⁺").replace("]-", "]⁻").replace("]2+", "]²⁺")
    hdr = title or f"HRMS {ad_pretty} (Calcd {sim['base_peak_mz']:.4f})"
    texts.append(make_vector_text(hdr, 0.5 * (px0 + px1), y0 + 0.24 * bl, size=lsz * 0.98, color="#0F172A", bold=True))

    pname = _unique_name(wb, str(name or "hrms_cluster"))
    vi = _VectorDrawingItem(name=pname, semantic_role="hrms_plot", rects=rects, lines=lines, texts=texts)
    register_canvas_item(wb, vi)

    sim.update({"name": pname, "measured_mz": measured_mz, "error_ppm": error_ppm, "bbox": list(vi.bbox())})
    return sim


# ---------------------------------------------------------------------------
# 2. Chiral HPLC / GC Chromatogram (`add_chiral_hplc_trace`)
# ---------------------------------------------------------------------------

def _load_xy_csv(data_path: Union[str, Path]) -> List[Tuple[float, float]]:
    p = Path(data_path).expanduser().resolve()
    pts: List[Tuple[float, float]] = []
    for ln in p.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = re.split(r"[\s,;]+", s)
        if len(parts) >= 2:
            try:
                pts.append((float(parts[0]), float(parts[1])))
            except Exception:
                continue
    if len(pts) < 4:
        raise ValueError(f"CSV/TXT data file '{p.name}' has fewer than 4 numeric (x, y) rows.")
    return pts


def _downsample_xy(pts: Sequence[Tuple[float, float]], max_pts: int = 120) -> List[Tuple[float, float]]:
    if len(pts) <= max_pts:
        return list(pts)
    step = (len(pts) - 1) / float(max_pts - 1)
    return [pts[int(round(i * step))] for i in range(max_pts)]


def add_chiral_hplc_trace(
    wb: Canvas,
    *,
    rt_major: float = 12.4,
    rt_minor: float = 15.8,
    ee_pct: float = 94.0,
    racemic: bool = False,
    peak_width: float = 0.42,
    t_min: Optional[float] = None,
    t_max: Optional[float] = None,
    data_path: Optional[Union[str, Path]] = None,
    points: Optional[Sequence[Sequence[float]]] = None,
    title: Optional[str] = None,
    x_label: str = "Retention Time (min)",
    y_label: str = "UV (mAU)",
    color: str = "#1D4ED8",
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 7.2,
    height_bl: float = 4.4,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate a publication-grade Chiral HPLC / GC chromatogram from semantic ee%/t_R OR raw CSV data."""
    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(5.2, float(width_bl)) * bl
    h_pt = max(3.4, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    col_hex = normalize_hex_color(color, default="#1D4ED8")
    lsz = max(5.6, min(sm["label_size"] * 0.74, bl * 0.42))
    px0, px1 = x0 + 0.45 * bl, x1 - 0.28 * bl
    py0, py1 = y0 + 0.98 * bl, y1 - 0.92 * bl
    pw, ph = max(20.0, px1 - px0), max(20.0, py1 - py0)

    ee = 0.0 if racemic else max(0.0, min(99.9, float(ee_pct)))
    area_maj = 50.0 + 0.5 * ee
    area_min = 50.0 - 0.5 * ee

    if data_path is not None:
        raw_xy = _downsample_xy(_load_xy_csv(data_path), 110)
    elif points is not None and len(points) >= 4:
        raw_xy = _downsample_xy([(float(p[0]), float(p[1])) for p in points], 110)
    else:
        lo_t = float(t_min) if t_min is not None else max(0.0, min(rt_major, rt_minor) - 4.5)
        hi_t = float(t_max) if t_max is not None else max(rt_major, rt_minor) + 4.5
        sig = max(0.12, float(peak_width))
        n_s = 100
        raw_xy = []
        for k in range(n_s + 1):
            t = lo_t + (hi_t - lo_t) * (k / float(n_s))
            s_maj = sig * (1.18 if t > rt_major else 0.92)
            s_min = sig * (1.18 if t > rt_minor else 0.92)
            y = area_maj * math.exp(-0.5 * ((t - rt_major) / s_maj) ** 2) + area_min * math.exp(-0.5 * ((t - rt_minor) / s_min) ** 2)
            raw_xy.append((t, y))

    xs = [p[0] for p in raw_xy]
    ys = [p[1] for p in raw_xy]
    x_lo, x_hi = min(xs), max(xs)
    y_lo, y_hi = min(0.0, min(ys)), max(1e-4, max(ys))

    def map_x(v: float) -> float:
        return px0 + ((v - x_lo) / max(1e-4, x_hi - x_lo)) * pw

    def map_y(v: float) -> float:
        return py1 - ((v - y_lo) / max(1e-4, y_hi - y_lo)) * (0.52 * ph) - 0.04 * ph

    curve_pts = [(map_x(x), map_y(y)) for x, y in raw_xy]
    rects = [{"x0": px0, "y0": py0, "x1": px1, "y1": py1, "fill": "#FFFFFF", "stroke": "#334155", "line_width": lw * 0.95, "rx": 1.2, "layer": "bg"}]
    lines = _polyline_segments(curve_pts, color=col_hex, line_width=max(1.0, lw * 1.45))
    for ln in lines:
        ln["layer"] = "foreground"
    texts: List[Any] = []

    if data_path is None and points is None:
        xm1 = map_x(rt_major)
        ym1 = map_y(area_maj)
        xm2 = map_x(rt_minor)
        ym2 = map_y(area_min)
        close_peaks = abs(xm2 - xm1) < 3.4 * bl
        if close_peaks and abs(ym1 - ym2) < 0.75 * bl:
            # Close near-equal peaks (e.g. racemic 50:50): fan labels cleanly outward left/right so they NEVER overlap!
            left_is_1 = xm1 <= xm2
            j1 = "right" if left_is_1 else "left"
            j2 = "left" if left_is_1 else "right"
            x1_lbl = xm1 + (0.14 * bl if j1 == "right" else -0.14 * bl)
            x2_lbl = xm2 + (-0.14 * bl if j2 == "left" else 0.14 * bl)
            texts.append(make_vector_text(f"{rt_major:.1f} min\n({area_maj:.1f}%)", x1_lbl, ym1 - 0.56 * bl, size=lsz * 0.76, color=col_hex, bold=True, just=j1))
            texts.append(make_vector_text(f"{rt_minor:.1f} min\n({area_min:.1f}%)", x2_lbl, ym2 - 0.56 * bl, size=lsz * 0.76, color="#475569", just=j2))
        else:
            j1 = "left" if xm1 < px0 + 0.25 * pw else ("right" if xm1 > px1 - 0.25 * pw else "center")
            texts.append(make_vector_text(f"{rt_major:.1f} min ({area_maj:.1f}%)", xm1, ym1 - 0.34 * bl, size=lsz * 0.80, color=col_hex, bold=True, just=j1))
            j2 = "left" if (xm2 > xm1 and close_peaks) else ("right" if (xm2 < xm1 and close_peaks) else ("left" if xm2 < px0 + 0.25 * pw else ("right" if xm2 > px1 - 0.25 * pw else "center")))
            x2_lbl = xm2 + (0.12 * bl if j2 == "left" else (-0.12 * bl if j2 == "right" else 0.0))
            texts.append(make_vector_text(f"{rt_minor:.1f} min ({area_min:.1f}%)", x2_lbl, ym2 - 0.36 * bl, size=lsz * 0.78, color="#475569", just=j2))
        # Place ee% / Racemic badge cleanly above top-right plot border (zero collision with peak labels!)
        ee_badge = "Racemic (50 : 50)" if racemic else f"{ee:.1f}% ee"
        texts.append(make_vector_text(ee_badge, px1, py0 - 0.28 * bl, size=lsz * 0.84, color="#DC2626" if not racemic else "#334155", bold=True, just="right"))

    for tv in (x_lo, 0.5 * (x_lo + x_hi), x_hi):
        tx = map_x(tv)
        lines.append({"x0": tx, "y0": py1, "x1": tx, "y1": py1 + 0.18 * bl, "color": "#334155", "line_width": lw * 0.85, "layer": "foreground"})
        texts.append(make_vector_text(f"{tv:.1f}", tx, py1 + 0.42 * bl, size=lsz * 0.80, color="#475569"))

    texts.append(make_vector_text(str(x_label), 0.5 * (px0 + px1), py1 + 0.82 * bl, size=lsz * 0.90, color="#0F172A", bold=True))
    texts.append(make_vector_text(str(y_label), px0, py0 - 0.28 * bl, size=lsz * 0.80, color="#475569", bold=True, just="left"))
    if title:
        texts.append(make_vector_text(str(title), 0.5 * (px0 + px1), y0 + 0.24 * bl, size=lsz * 0.98, color="#0F172A", bold=True))

    cname = _unique_name(wb, str(name or "hplc_trace"))
    vi = _VectorDrawingItem(name=cname, semantic_role="hplc_trace", rects=rects, lines=lines, texts=texts)
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": cname,
        "racemic": bool(racemic),
        "ee_pct": round(ee, 2),
        "area_major_pct": round(area_maj, 2),
        "area_minor_pct": round(area_min, 2),
        "rt_major": rt_major,
        "rt_minor": rt_minor,
        "bbox": list(vi.bbox()),
    }


# ---------------------------------------------------------------------------
# 3. Unified UV-Vis / IR / Fluorescence Pure-Vector Spectrum Plotter
# ---------------------------------------------------------------------------

def add_spectrum_plot(
    wb: Canvas,
    kind: str = "uv_vis",
    *,
    peaks: Optional[Sequence[Dict[str, Any]]] = None,
    data_path: Optional[Union[str, Path]] = None,
    points: Optional[Sequence[Sequence[float]]] = None,
    x_min: Optional[float] = None,
    x_max: Optional[float] = None,
    x_label: Optional[str] = None,
    y_label: Optional[str] = None,
    title: Optional[str] = None,
    color: Optional[str] = None,
    target: Optional[str] = None,
    side: str = "right",
    at_bl: Optional[Sequence[float]] = None,
    width_bl: float = 7.2,
    height_bl: float = 4.6,
    name: Optional[str] = None,
) -> Dict[str, Any]:
    """Generate publication-grade pure-vector `uv_vis`, `ir`, or `fluorescence` spectra from peak lists or CSV files."""
    kd = str(kind or "uv_vis").strip().lower().replace("-", "_")
    is_ir = kd in ("ir", "ftir", "infrared")
    is_fl = kd in ("fl", "fluorescence", "emission", "pl")

    if is_ir:
        def_lo, def_hi = 400.0, 4000.0
        def_xl, def_yl = "Wavenumber (cm⁻¹)", "Transmittance (%)"
        def_col = "#0F172A"
        def_peaks = [
            {"pos": 3350, "intensity": 0.55, "width": 140, "label": "O–H"},
            {"pos": 1715, "intensity": 0.88, "width": 45, "label": "C=O"},
            {"pos": 1240, "intensity": 0.62, "width": 65, "label": "C–O"},
        ]
    elif is_fl:
        def_lo, def_hi = 350.0, 700.0
        def_xl, def_yl = "Wavelength (nm)", "Emission (a.u.)"
        def_col = "#7C3AED"
        def_peaks = [{"pos": 512, "intensity": 0.95, "width": 26, "label": "512 nm"}]
    else:
        def_lo, def_hi = 220.0, 700.0
        def_xl, def_yl = "Wavelength (nm)", "Absorbance (a.u.)"
        def_col = "#0284C7"
        def_peaks = [
            {"pos": 285, "intensity": 0.92, "width": 24, "label": "285 nm"},
            {"pos": 430, "intensity": 0.45, "width": 38, "label": "430 nm"},
        ]

    col_hex = normalize_hex_color(color or def_col, default=def_col)
    used_peaks = list(peaks) if peaks else def_peaks

    if data_path is not None:
        raw_xy = _downsample_xy(_load_xy_csv(data_path), 120)
        xs = [p[0] for p in raw_xy]
        x_lo = float(x_min) if x_min is not None else min(xs)
        x_hi = float(x_max) if x_max is not None else max(xs)
    elif points is not None and len(points) >= 4:
        raw_xy = _downsample_xy([(float(p[0]), float(p[1])) for p in points], 120)
        xs = [p[0] for p in raw_xy]
        x_lo = float(x_min) if x_min is not None else min(xs)
        x_hi = float(x_max) if x_max is not None else max(xs)
    else:
        x_lo = float(x_min) if x_min is not None else def_lo
        x_hi = float(x_max) if x_max is not None else def_hi
        n_s = 220 if is_ir else 140
        raw_xy = []
        for k in range(n_s + 1):
            xv = x_lo + (x_hi - x_lo) * (k / float(n_s))
            val = 0.0
            for pk in used_peaks:
                pos = float(pk.get("pos", pk.get("x", 0.5 * (x_lo + x_hi))))
                amp = float(pk.get("intensity", pk.get("amp", 0.8)))
                if "width" in pk:
                    wd = max(5.0, float(pk["width"]))
                elif is_ir:
                    # Physical IR physics: H-bonded O-H/N-H (>3100 cm-1) are broad (~105 cm-1); C=O & Ar fingerprint bands are sharp (~36 cm-1)!
                    wd = 105.0 if pos >= 3100.0 else 36.0
                else:
                    wd = max(5.0, (x_hi - x_lo) * 0.045)
                val += amp * math.exp(-0.5 * ((xv - pos) / wd) ** 2)
            # True Beer-Lambert transmittance curve T = base + span * exp(-k*A): never flat-clips bottoms!
            yv = (0.20 + 0.76 * math.exp(-1.75 * val)) if is_ir else min(1.05, val)
            raw_xy.append((xv, yv))

    ys = [p[1] for p in raw_xy]
    y_lo, y_hi = (0.0, 1.05) if is_ir else (min(0.0, min(ys)), max(1e-4, max(ys) * 1.34))

    sm = style_metrics(wb)
    bl = sm["bl"]
    lw = sm["lw"]
    w_pt = max(5.2, float(width_bl)) * bl
    h_pt = max(3.6, float(height_bl)) * bl
    cx, cy = _resolve_center(wb, target=target, at_bl=at_bl, side=side, w_pt=w_pt, h_pt=h_pt, bl=bl)
    x0, y0, x1, y1 = cx - 0.5 * w_pt, cy - 0.5 * h_pt, cx + 0.5 * w_pt, cy + 0.5 * h_pt

    lsz = max(5.6, min(sm["label_size"] * 0.74, bl * 0.42))
    px0, px1 = x0 + 0.45 * bl, x1 - 0.28 * bl
    py0, py1 = y0 + (0.98 * bl if title else 0.60 * bl), y1 - 0.92 * bl
    pw, ph = max(20.0, px1 - px0), max(20.0, py1 - py0)

    def map_x(v: float) -> float:
        t = (v - x_lo) / max(1e-4, x_hi - x_lo)
        if is_ir:
            t = 1.0 - t
        return px0 + max(0.0, min(1.0, t)) * pw

    def map_y(v: float) -> float:
        t = (v - y_lo) / max(1e-4, y_hi - y_lo)
        return py1 - max(0.0, min(1.0, t)) * ph

    curve_pts = [(map_x(x), map_y(y)) for x, y in raw_xy]
    rects = [{"x0": px0, "y0": py0, "x1": px1, "y1": py1, "fill": "#FFFFFF", "stroke": "#334155", "line_width": lw * 0.95, "rx": 1.2, "layer": "bg"}]
    lines = _polyline_segments(curve_pts, color=col_hex, line_width=max(1.0, lw * 1.45))
    for ln in lines:
        ln["layer"] = "foreground"
    texts: List[Any] = []

    if data_path is None and points is None:
        # Sort peaks left-to-right in screen X so adjacent peak labels spread cleanly away from each other
        pk_screen: List[Tuple[float, float, str]] = []
        for pk in used_peaks:
            lbl = str(pk.get("label") or "").strip()
            if not lbl:
                continue
            pos = float(pk.get("pos", pk.get("x", 0.5 * (x_lo + x_hi))))
            amp = float(pk.get("intensity", pk.get("amp", 0.8)))
            xp = map_x(pos)
            # Sample true curve height at pos for accurate vertical placement
            if is_ir:
                yv_p = 0.20 + 0.76 * math.exp(-1.75 * amp)
            else:
                yv_p = min(1.05, amp)
            yp = map_y(yv_p)
            pk_screen.append((xp, yp, lbl))
        pk_screen.sort(key=lambda t: t[0])
        for idx_p, (xp, yp, lbl) in enumerate(pk_screen):
            near_left = idx_p > 0 and abs(xp - pk_screen[idx_p - 1][0]) < 1.55 * bl
            near_right = idx_p + 1 < len(pk_screen) and abs(pk_screen[idx_p + 1][0] - xp) < 1.55 * bl
            if near_right and not near_left and xp > px0 + 0.28 * pw:
                j_p, dx_p = "right", -0.06 * bl
            elif near_left and not near_right and xp < px1 - 0.28 * pw:
                j_p, dx_p = "left", 0.14 * bl
            elif xp < px0 + 0.16 * pw:
                j_p, dx_p = "left", 0.06 * bl
            elif xp > px1 - 0.16 * pw:
                j_p, dx_p = "right", -0.06 * bl
            else:
                j_p, dx_p = "center", 0.0
            dy_lbl = 0.36 * bl if is_ir else -0.34 * bl
            ly_clamped = min(py1 - 0.22 * bl, yp + dy_lbl) if is_ir else max(py0 + 0.32 * bl, yp + dy_lbl)
            texts.append(make_vector_text(lbl, xp + dx_p, ly_clamped, size=lsz * 0.80, color=col_hex, bold=True, just=j_p))

    ticks_x = (x_hi, 0.5 * (x_lo + x_hi), x_lo) if is_ir else (x_lo, 0.5 * (x_lo + x_hi), x_hi)
    for tv in ticks_x:
        tx = map_x(tv)
        lines.append({"x0": tx, "y0": py1, "x1": tx, "y1": py1 + 0.18 * bl, "color": "#334155", "line_width": lw * 0.85, "layer": "foreground"})
        texts.append(make_vector_text(f"{int(round(tv))}", tx, py1 + 0.42 * bl, size=lsz * 0.80, color="#475569"))

    xl_s = str(x_label or def_xl).replace("cm^-1", "cm⁻¹")
    texts.append(make_vector_text(xl_s, 0.5 * (px0 + px1), py1 + 0.82 * bl, size=lsz * 0.90, color="#0F172A", bold=True))
    texts.append(make_vector_text(str(y_label or def_yl), px0, py0 - 0.28 * bl, size=lsz * 0.80, color="#475569", bold=True, just="left"))
    if title:
        texts.append(make_vector_text(str(title), 0.5 * (px0 + px1), y0 + 0.24 * bl, size=lsz * 0.98, color="#0F172A", bold=True))

    sname = _unique_name(wb, str(name or f"spectrum_{kd}"))
    vi = _VectorDrawingItem(name=sname, semantic_role=f"spectrum_{kd}", rects=rects, lines=lines, texts=texts)
    register_canvas_item(wb, vi)

    return {
        "ok": True,
        "name": sname,
        "kind": kd,
        "reversed_x_axis": is_ir,
        "point_count": len(raw_xy),
        "bbox": list(vi.bbox()),
    }
