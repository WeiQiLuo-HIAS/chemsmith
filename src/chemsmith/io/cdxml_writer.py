"""Strict UTF-8 CDXML DTD serializer."""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from xml.sax.saxutils import escape

from ..canvas.vector_doc import (
    _SOFT_HIGHLIGHT_COLORS,
    expand_scene_arrow_specs,
    resolve_lone_pair_geometry,
)
from ..core.label_truth import label_runs_to_spans, resolve_node_label
from ..core.rich_text import parse_rich_text
from ..layout.models import (
    AssembledMolecule,
    AssembledScene,
    ensure_builtin_colors,
    is_sshaded_sphere,
    resolve_ring_double_position,
    resolve_scene_color_table,
)
from ..layout.scene_primitives import (
    ensure_failed_arrow_label_clearance,
    scene_bbox,
    scene_heteroatom_label_bounds,
)


def _format_sshaded_orbital_xml(
    id_val: int,
    z_val: int,
    color_idx: int,
    cx_s: str,
    cy_s: str,
    cx_r_s: str,
    cy_r_s: str,
    orbital_type: str = "sShaded",
) -> str:
    otype = str(orbital_type or "sShaded").strip() or "sShaded"
    olow = otype.lower()
    oval_type = "Circle Shaded" if "shaded" in olow else ("Circle Filled" if "filled" in olow else "Circle")
    return (
        f'  <graphic id="{id_val}" Z="{z_val}" color="{color_idx}" '
        f'GraphicType="Orbital" OvalType="{oval_type}" OrbitalType="{escape(otype)}" '
        f'BoundingBox="{cx_r_s} {cy_s} {cx_s} {cy_s}" '
        f'Center3D="{cx_s} {cy_s} 0.0" '
        f'MajorAxisEnd3D="{cx_r_s} {cy_s} 0.0" '
        f'MinorAxisEnd3D="{cx_s} {cy_r_s} 0.0"/>'
    )


def _hex_to_rgb01(hx: str) -> Tuple[float, float, float]:
    s = hx.lstrip("#")
    r = int(s[0:2], 16) / 255.0
    g = int(s[2:4], 16) / 255.0
    b = int(s[4:6], 16) / 255.0
    return (r, g, b)


def _format_num(v: float) -> str:
    return f"{v:.2f}"


def _spans_to_s_xml(spans: List[Dict[str, Any]]) -> str:
    parts: List[str] = []
    for sp in spans:
        f_attr = f' face="{int(sp["face"])}"' if int(sp.get("face", 0)) else ""
        parts.append(
            f'<s font="{int(sp["font"])}" size="{float(sp["size"]):.1f}"{f_attr} '
            f'color="{int(sp["color_idx"])}">{escape(sp["text"])}</s>'
        )
    return "".join(parts)


def _text_has_cjk(s: str) -> bool:
    for ch in str(s or ""):
        o = ord(ch)
        if (0x3000 <= o <= 0x9FFF) or (0xF900 <= o <= 0xFAFF) or (0xFF00 <= o <= 0xFFEF):
            return True
    return False


class _IdGen:
    def __init__(self, start: int = 100) -> None:
        self._id = start
        self._z = 1

    def next_id(self) -> int:
        val = self._id
        self._id += 1
        return val

    def next_z(self) -> int:
        val = self._z
        self._z += 1
        return val


def scene_to_cdxml_text(scene: AssembledScene) -> str:
    """Serialize an AssembledScene (one or more molecules, spheres, boxes, arrows, captions) to CDXML."""
    style = scene.style
    bond_len = float(style.get("bond_length", 25.2))
    label_size = float(style.get("label_size", 14.0))
    caption_size = float(style.get("caption_size", label_size))
    line_width = float(style.get("line_width", 1.59))
    bold_width = float(style.get("bold_width", 3.66))
    bond_spacing = float(style.get("bond_spacing", 16))
    hash_spacing = float(style.get("hash_spacing", 5.05))
    margin_width = float(style.get("margin_width", 2.01))
    chain_angle = float(style.get("chain_angle", 120))
    label_face = int(style.get("label_face", 96))
    label_font_id = int(style.get("label_font_id", 3))
    label_font_name = str(style.get("label_font_name", "Arial"))
    symbol_font_id = int(style.get("symbol_font_id", 7))
    symbol_font_name = str(style.get("symbol_font_name", "Symbol"))

    # Pre-normalize soft highlight fill/color presets into color_hex before building <colortable>
    def _prep_highlight_colors(gr_list: List[Dict[str, Any]]) -> None:
        for gr_h in gr_list:
            gk_h = str(gr_h.get("kind", "")).lower()
            if gk_h in ("highlight_circle", "highlight_oval", "soft_highlight", "highlight_poly", "highlight_polygon", "highlight_ring", "highlight_rect"):
                if not gr_h.get("color_hex"):
                    raw_c = gr_h.get("fill") or gr_h.get("color")
                    if isinstance(raw_c, str) and raw_c.strip():
                        rc_low = raw_c.strip().lower()
                        if rc_low in _SOFT_HIGHLIGHT_COLORS:
                            gr_h["color_hex"] = _SOFT_HIGHLIGHT_COLORS[rc_low]
                        elif raw_c.strip().startswith("#"):
                            gr_h["color_hex"] = raw_c.strip().upper()
                    if not gr_h.get("color_hex") and (gr_h.get("color_idx") is None or gr_h.get("color_idx") == 3):
                        gr_h["color_hex"] = "#FDE68A"

    _prep_highlight_colors(getattr(scene, "graphics", []))
    for _m_prep in scene.molecules:
        _prep_highlight_colors(getattr(_m_prep, "graphics", []))

    colors_dict, cidx_map = resolve_scene_color_table(scene)

    ensure_failed_arrow_label_clearance(scene, style)

    scene_meta = getattr(scene, "meta", {}) or {}
    has_slide_frame = bool(scene_meta.get("has_slide_frame"))
    tight_canvas = bool(scene_meta.get("tight_canvas", style.get("tight_canvas", False))) and not has_slide_frame
    if tight_canvas:
        min_x, min_y, max_x, max_y = scene_bbox(scene, style, pad=0.0)
        pad_pt = float(scene_meta.get("canvas_pad_pt", style.get("canvas_pad_pt", 14.0)))
        pad_m = max(6.0, pad_pt - 6.0)
        hb = scene_heteroatom_label_bounds(scene, style)
        if hb is not None:
            lbl_margin = min(pad_m, 4.0)
            min_x = min(min_x, hb[0] + (pad_m - lbl_margin))
            min_y = min(min_y, hb[1] + (pad_m - lbl_margin))
            max_x = max(max_x, hb[2] - (pad_m - lbl_margin))
            max_y = max(max_y, hb[3] - (pad_m - lbl_margin))
        shift_x = pad_m - min_x
        shift_y = pad_m - min_y
        page_w = max(80.0, (max_x - min_x) + 2.0 * pad_m)
        page_h = max(60.0, (max_y - min_y) + 2.0 * pad_m)
        cdxml_bbox = f"0.00 0.00 {_format_num(page_w)} {_format_num(page_h)}"
        drawing_space = "pages"
    else:
        # Compute overall bounding box + shift everything into comfortable positive page coordinates (margin 60pt)
        min_x, min_y, max_x, max_y = scene_bbox(scene, style, pad=24.0)
        shift_x = 60.0 - min_x
        shift_y = 60.0 - min_y
        page_w = max(540.0, (max_x - min_x) + 120.0)
        page_h = max(720.0, (max_y - min_y) + 120.0)
        cdxml_bbox = f"{_format_num(40)} {_format_num(40)} {_format_num(page_w - 40)} {_format_num(page_h - 40)}"
        drawing_space = "poster"

    def sx(x: float) -> str:
        return _format_num(x + shift_x)

    def sy(y: float) -> str:
        return _format_num(y + shift_y)

    idg = _IdGen(100)
    lines: List[str] = [
        '<?xml version="1.0" encoding="UTF-8" ?>',
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >',
        (
            f'<CDXML CreationProgram="chemsmith" '
            f'BondLength="{bond_len:.2f}" '
            f'LabelFont="{label_font_id}" LabelSize="{label_size:.1f}" LabelFace="{label_face}" '
            f'CaptionFont="{label_font_id}" CaptionSize="{caption_size:.1f}" '
            f'LineWidth="{line_width:.2f}" BoldWidth="{bold_width:.2f}" '
            f'BondSpacing="{bond_spacing:g}" HashSpacing="{hash_spacing:.2f}" MarginWidth="{margin_width:.2f}" '
            f'ChainAngle="{chain_angle:g}" '
            f'color="3" bgcolor="2" '
            f'BoundingBox="{cdxml_bbox}">'
        ),
        "<colortable>",
    ]

    # Color index 0 = bg (#FFFFFF -> color="2"), index 1 = fg (#000000 -> color="3"), etc.
    ordered_colors = sorted(cidx_map.items(), key=lambda kv: kv[1])
    for name, cidx in ordered_colors:
        r, g, b = _hex_to_rgb01(colors_dict.get(name, "#000000"))
        lines.append(f'  <color r="{r:.4f}" g="{g:.4f}" b="{b:.4f}"/>')
    lines.append("</colortable>")

    lines.extend([
        "<fonttable>",
        f'  <font id="{label_font_id}" charset="iso-8859-1" name="{escape(label_font_name)}"/>',
        f'  <font id="{symbol_font_id}" charset="x-mac-roman" name="{escape(symbol_font_name)}"/>',
        "</fonttable>",
        f'<page id="{idg.next_id()}" BoundingBox="0 0 {_format_num(page_w)} {_format_num(page_h)}" '
        f'Width="{_format_num(page_w)}" Height="{_format_num(page_h)}" '
        f'HeaderPosition="36" FooterPosition="36" DrawingSpace="{drawing_space}">',
    ])
    cjk_font_id = int(style.get("cjk_font_id", 8))
    cjk_font_name = str(style.get("cjk_font_name", "Microsoft YaHei"))
    fonttable_close_idx = len(lines) - 2

    # Emit outer frame first (lowest Z), then panel dividers, then white banner pill (higher Z than border!)
    for fr in sorted(scene.frames, key=lambda x: int(x.get("z_layer", 1 if x.get("fill_solid") else 0))):
        if fr.get("layout_only"):
            continue
        rtype = fr.get("rect_type", "")
        rtype_attr = f' RectangleType="{rtype}"' if rtype else ""
        shad_attr = f' ShadowSize="{int(fr["shadow_size"])}"' if fr.get("shadow_size") else ""
        crad_attr = f' CornerRadius="{int(fr["corner_radius"])}"' if fr.get("corner_radius") else ""
        lw = float(fr.get("line_width", 1.2))
        lw_attr = f' LineWidth="{lw:.2f}"' if lw > 0 else ' LineWidth="0.00"'
        fill_attr = ' FillType="Solid"' if fr.get("fill_solid") else ""
        lines.append(
            f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
            f'GraphicType="Rectangle"{rtype_attr}{shad_attr}{fill_attr}{crad_attr} '
            f'BoundingBox="{sx(fr["x0"])} {sy(fr["y0"])} {sx(fr["x1"])} {sy(fr["y1"])}" '
            f'color="{int(fr.get("color_idx", 3))}"{lw_attr}/>'
        )
    for dv in scene.dividers:
        p1, p2 = dv["p1"], dv["p2"]
        lw = float(dv.get("line_width", 1.4))
        lt_attr = f' LineType="{dv["line_type"]}"' if dv.get("line_type") else ""
        lines.append(
            f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Line"{lt_attr} '
            f'BoundingBox="{sx(p1[0])} {sy(p1[1])} {sx(p2[0])} {sy(p2[1])}" '
            f'color="{int(dv.get("color_idx", 3))}" LineWidth="{lw:.2f}"/>'
        )
    deferred_scene_spheres: List[Dict[str, Any]] = []
    for gr in getattr(scene, "graphics", []):
        gkind = gr.get("kind", "")
        if gkind in ("orbital_sphere", "sphere"):
            deferred_scene_spheres.append(gr)
            continue
        gcol = int(gr.get("color_idx", 3))
        glw = float(gr.get("line_width", 1.2))
        if gkind == "orbital_lobe":
            cx, cy = gr["center"]
            tx_o, ty_o = gr["tip"]
            otype = gr.get("orbital_type", "pFilled")
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Orbital" '
                f'OrbitalType="{escape(str(otype))}" '
                f'Center3D="{sx(cx)} {sy(cy)} 0" MajorAxisEnd3D="{sx(tx_o)} {sy(ty_o)} 0" '
                f'BoundingBox="{sx(tx_o)} {sy(ty_o)} {sx(cx)} {sy(cy)}" '
                f'color="{gcol}" LineWidth="{glw:.2f}"/>'
            )
        elif gkind == "bracket":
            p1, p2 = gr["p1"], gr["p2"]
            btype = gr.get("bracket_type", "Square")
            lip = float(gr.get("lip_size", 60.0))
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Bracket" '
                f'BracketType="{escape(str(btype))}" LipSize="{lip:.0f}" '
                f'BoundingBox="{sx(p1[0])} {sy(p1[1])} {sx(p2[0])} {sy(p2[1])}" '
                f'color="{gcol}" LineWidth="{glw:.2f}"/>'
            )
        elif gkind == "arc":
            p1, p2 = gr["p1"], gr["p2"]
            ang = float(gr.get("angular_size", 180.0))
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Arc" '
                f'AngularSize="{ang:.1f}" '
                f'BoundingBox="{sx(p1[0])} {sy(p1[1])} {sx(p2[0])} {sy(p2[1])}" '
                f'color="{gcol}" LineWidth="{glw:.2f}"/>'
            )
        elif gkind == "symbol":
            cx_s, cy_s = gr["center"]
            stype = str(gr.get("symbol_type", "Electron"))
            if "lonepair" in stype.lower() or "lone_pair" in stype.lower():
                (lpcx, lpcy), lp1, lp2, _, _ = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                dx_lp, dy_lp = lp2[0] - lp1[0], lp2[1] - lp1[1]
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                    f'SymbolType="LonePair" '
                    f'BoundingBox="{sx(lpcx)} {sy(lpcy)} {sx(lpcx + dx_lp)} {sy(lpcy + dy_lp)}" '
                    f'color="{gcol}"/>'
                )
            else:
                sz_s = float(gr.get("radius", 10.0))
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                    f'SymbolType="{escape(stype)}" '
                    f'BoundingBox="{sx(cx_s)} {sy(cy_s)} {sx(cx_s + sz_s)} {sy(cy_s)}" '
                    f'color="{gcol}"/>'
                )
        elif gkind == "lone_pair":
            (lpcx, lpcy), lp1, lp2, _, _ = resolve_lone_pair_geometry(gr, bond_len=bond_len)
            dx_lp, dy_lp = lp2[0] - lp1[0], lp2[1] - lp1[1]
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                f'SymbolType="LonePair" '
                f'BoundingBox="{sx(lpcx)} {sy(lpcy)} {sx(lpcx + dx_lp)} {sy(lpcy + dy_lp)}" '
                f'color="{gcol}"/>'
            )
        elif gkind in ("highlight_circle", "highlight_oval", "soft_highlight"):
            cx_h, cy_h = gr["center"]
            r_h = float(gr.get("radius", 0.48 * bond_len))
            rx_h = float(gr.get("rx", r_h))
            ry_h = float(gr.get("ry", r_h))
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'GraphicType="Oval" OvalType="Circle Filled" FillType="Solid" '
                f'BoundingBox="{sx(cx_h - rx_h)} {sy(cy_h - ry_h)} {sx(cx_h + rx_h)} {sy(cy_h + ry_h)}" '
                f'Center3D="{sx(cx_h)} {sy(cy_h)} 0" '
                f'MajorAxisEnd3D="{sx(cx_h + rx_h)} {sy(cy_h)} 0" '
                f'MinorAxisEnd3D="{sx(cx_h)} {sy(cy_h + ry_h)} 0" '
                f'color="{gcol}"/>'
            )
        elif gkind in ("highlight_poly", "highlight_polygon", "highlight_ring"):
            pts_hp = [p for p in (gr.get("points") or ()) if len(p) >= 2]
            if len(pts_hp) >= 3:
                xs_hp = [float(p[0]) for p in pts_hp]
                ys_hp = [float(p[1]) for p in pts_hp]
                cpts_s = " ".join(f"{sx(float(p[0]))} {sy(float(p[1]))}" for p in pts_hp)
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                    f'GraphicType="Polygon" FillType="Solid" '
                    f'BoundingBox="{sx(min(xs_hp))} {sy(min(ys_hp))} {sx(max(xs_hp))} {sy(max(ys_hp))}" '
                    f'CurvePoints="{cpts_s}" color="{gcol}"/>'
                )
        elif gkind == "highlight_rect":
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'GraphicType="Rectangle" RectangleType="RoundEdge" FillType="Solid" CornerRadius="600" '
                f'BoundingBox="{sx(gr["x0"])} {sy(gr["y0"])} {sx(gr["x1"])} {sy(gr["y1"])}" '
                f'color="{gcol}" LineWidth="0.00"/>'
            )

    # Pre-allocate bond XML IDs across all molecules so cross-fragment Markush CrossingBonds resolve cleanly!
    per_mol_bond_xml_ids: List[Dict[Tuple[str, str], int]] = []
    global_bond_xml_ids: Dict[Tuple[str, str], int] = {}
    for mol in scene.molecules:
        bmap_m: Dict[Tuple[str, str], int] = {}
        for bd in mol.bonds:
            bid = idg.next_id()
            ksort = tuple(sorted((bd["b"], bd["e"])))
            bmap_m[ksort] = bid
            global_bond_xml_ids[ksort] = bid
        per_mol_bond_xml_ids.append(bmap_m)

    for mol_idx, mol in enumerate(scene.molecules):
        # 0. Emit semantic atom/ring highlight halos & soft highlights underneath molecules (lowest Z among mol primitives)
        for gr_bg in getattr(mol, "graphics", []):
            gk_bg = str(gr_bg.get("kind", "")).lower()
            gcol_bg = int(gr_bg.get("color_idx", 3))
            if gk_bg in ("highlight_circle", "highlight_oval", "soft_highlight"):
                cx_h, cy_h = gr_bg["center"]
                r_h = float(gr_bg.get("radius", 0.48 * bond_len))
                rx_h = float(gr_bg.get("rx", r_h))
                ry_h = float(gr_bg.get("ry", r_h))
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                    f'GraphicType="Oval" OvalType="Circle Filled" FillType="Solid" '
                    f'BoundingBox="{sx(cx_h - rx_h)} {sy(cy_h - ry_h)} {sx(cx_h + rx_h)} {sy(cy_h + ry_h)}" '
                    f'Center3D="{sx(cx_h)} {sy(cy_h)} 0" '
                    f'MajorAxisEnd3D="{sx(cx_h + rx_h)} {sy(cy_h)} 0" '
                    f'MinorAxisEnd3D="{sx(cx_h)} {sy(cy_h + ry_h)} 0" '
                    f'color="{gcol_bg}"/>'
                )
            elif gk_bg in ("highlight_poly", "highlight_polygon", "highlight_ring"):
                pts_hp = [p for p in (gr_bg.get("points") or ()) if len(p) >= 2]
                if len(pts_hp) >= 3:
                    xs_hp = [float(p[0]) for p in pts_hp]
                    ys_hp = [float(p[1]) for p in pts_hp]
                    cpts_s = " ".join(f"{sx(float(p[0]))} {sy(float(p[1]))}" for p in pts_hp)
                    lines.append(
                        f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                        f'GraphicType="Polygon" FillType="Solid" '
                        f'BoundingBox="{sx(min(xs_hp))} {sy(min(ys_hp))} {sx(max(xs_hp))} {sy(max(ys_hp))}" '
                        f'CurvePoints="{cpts_s}" color="{gcol_bg}"/>'
                    )
            elif gk_bg == "highlight_rect":
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                    f'GraphicType="Rectangle" RectangleType="RoundEdge" FillType="Solid" CornerRadius="600" '
                    f'BoundingBox="{sx(gr_bg["x0"])} {sy(gr_bg["y0"])} {sx(gr_bg["x1"])} {sy(gr_bg["y1"])}" '
                    f'color="{gcol_bg}" LineWidth="0.00"/>'
                )
        for hl in mol.halos:
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'GraphicType="Oval" OvalType="Circle Filled" '
                f'Center3D="{sx(hl.cx)} {sy(hl.cy)} 0" '
                f'MajorAxisEnd3D="{sx(hl.cx + hl.radius)} {sy(hl.cy)} 0" '
                f'MinorAxisEnd3D="{sx(hl.cx)} {sy(hl.cy + hl.radius)} 0" '
                f'color="{hl.color_idx}"/>'
            )
        # 1. Emit legend rounded boxes first (low Z)
        for bx in mol.boxes:
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'GraphicType="Rectangle" RectangleType="RoundEdge" CornerRadius="700" '
                f'BoundingBox="{sx(bx.x0)} {sy(bx.y0)} {sx(bx.x1)} {sy(bx.y1)}" '
                f'color="{bx.color_idx}" LineWidth="1.20"/>'
            )
            if bx.caption:
                lines.append(
                    f'  <t id="{idg.next_id()}" Z="{idg.next_z()}" p="{sx(bx.caption_xy[0])} {sy(bx.caption_xy[1])}" '
                    f'CaptionJustification="Center" Justification="Center" LabelJustification="Center">'
                    f'<s font="{label_font_id}" size="{label_size:.1f}" face="1" color="{bx.color_idx}">{escape(bx.caption)}</s></t>'
                )

        # 2. Emit legacy Oval sphere link stubs (trimmed at sphere rim so bond never cuts into sphere label)
        legacy_spheres = [sp for sp in mol.spheres if not is_sshaded_sphere(sp)]
        sshaded_spheres = [sp for sp in mol.spheres if is_sshaded_sphere(sp)]
        for sp in legacy_spheres:
            if sp.attach_atom_id and sp.attach_atom_id in mol.nodes:
                an = mol.nodes[sp.attach_atom_id]
                dx_sp = sp.cx - an["x"]
                dy_sp = sp.cy - an["y"]
                dist_sp = (dx_sp * dx_sp + dy_sp * dy_sp) ** 0.5 or 1.0
                ux_sp, uy_sp = dx_sp / dist_sp, dy_sp / dist_sp
                rim_x = sp.cx - ux_sp * sp.radius
                rim_y = sp.cy - uy_sp * sp.radius
                lcol = sp.link_color_idx if sp.link_color_idx is not None else 3
                disp_attr = f' LineType="{sp.display_link}"' if sp.display_link else ""
                lw_attr = f' LineWidth="{bold_width:.2f}"' if sp.display_link == "Bold" else ""
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Line" '
                    f'BoundingBox="{sx(rim_x)} {sy(rim_y)} {sx(an["x"])} {sy(an["y"])}" '
                    f'color="{lcol}"{disp_attr}{lw_attr}/>'
                )

        # 3. Emit legacy Shaded Oval spheres (Circle Shaded -> radial gradient fill!)
        for sp in legacy_spheres:
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'GraphicType="Oval" OvalType="Circle Shaded" FillType="Shaded" '
                f'Center3D="{sx(sp.cx)} {sy(sp.cy)} 0" '
                f'MajorAxisEnd3D="{sx(sp.cx + sp.radius)} {sy(sp.cy)} 0" '
                f'MinorAxisEnd3D="{sx(sp.cx)} {sy(sp.cy + sp.radius)} 0" '
                f'color="{sp.color_idx}"/>'
            )
        # Native sShaded orbital spheres & sphere labels are emitted AFTER </fragment> so bond < sphere < label!

        # 4. Emit molecular fragment (<fragment>)
        frag_id = idg.next_id()
        lines.append(f'  <fragment id="{frag_id}">')

        node_xml_ids: Dict[str, int] = {}
        for aid, nd in mol.nodes.items():
            nid = idg.next_id()
            node_xml_ids[aid] = nid

        # Use pre-allocated bond XML IDs (supports both intra- and cross-fragment CrossingBonds!)
        bond_xml_ids: Dict[Tuple[str, str], int] = per_mol_bond_xml_ids[mol_idx]

        # Assign monotonic Z to nodes and bonds (boosting front crossing bonds above rear bonds!)
        base_node_z: Dict[str, int] = {}
        for aid in mol.nodes:
            base_node_z[aid] = idg.next_z()

        normal_bond_z: Dict[Tuple[str, str], int] = {}
        for bd in sorted(mol.bonds, key=lambda b: int(b.get("z_boost", 0))):
            ksort = tuple(sorted((bd["b"], bd["e"])))
            normal_bond_z[ksort] = idg.next_z()

        nbr_xs_map: Dict[str, List[float]] = {}
        inc_bonds_map: Dict[str, List[Dict[str, Any]]] = {}
        adj_mol: Dict[str, List[str]] = {aid: [] for aid in mol.nodes}
        bond_orders_mol: Dict[Tuple[str, str], float] = {}
        for bd in mol.bonds:
            b_id, e_id = bd["b"], bd["e"]
            if b_id in mol.nodes and e_id in mol.nodes:
                nbr_xs_map.setdefault(b_id, []).append(float(mol.nodes[e_id]["x"]))
                nbr_xs_map.setdefault(e_id, []).append(float(mol.nodes[b_id]["x"]))
                inc_bonds_map.setdefault(b_id, []).append(bd)
                inc_bonds_map.setdefault(e_id, []).append(bd)
                adj_mol[b_id].append(e_id)
                adj_mol[e_id].append(b_id)
                ov_m = float(bd.get("order", 1.0) or 1.0)
                bond_orders_mol[(b_id, e_id)] = ov_m
                bond_orders_mol[(e_id, b_id)] = ov_m

        _SHELLS = {1: (1,), 5: (3,), 6: (4,), 7: (3,), 8: (2,), 9: (1,), 13: (3,), 14: (4,), 15: (3, 5), 16: (2, 4, 6), 17: (1,), 31: (3,), 33: (3, 5), 34: (2, 4, 6), 35: (1,), 53: (1,)}

        # Write nodes
        for aid, nd in mol.nodes.items():
            nid = node_xml_ids[aid]
            nz = base_node_z[aid]
            col = int(nd.get("color_idx", 3))
            px, py = sx(nd["x"]), sy(nd["y"])
            if nd["node_type"] == "Fragment" and nd.get("fragment_data"):
                fd = nd["fragment_data"]
                nbr_pts_f = [
                    (float(mol.nodes[x]["x"]), float(mol.nodes[x]["y"]))
                    for x in adj_mol.get(aid, [])
                    if x in mol.nodes
                ]
                res_f = resolve_node_label(nd, nbr_pts_f, font_size=label_size, bond_len=bond_len)
                assert res_f is not None
                just = res_f.justification
                tx_f = float(nd["x"]) + res_f.anchor_offset[0]
                ty_f = float(nd["y"]) + res_f.anchor_offset[1]
                frag_spans = label_runs_to_spans(
                    res_f.display_runs,
                    color_idx=col,
                    font_size=label_size,
                    label_font_id=label_font_id,
                    symbol_font_id=symbol_font_id,
                )
                lines.append(
                    f'    <n id="{nid}" p="{px} {py}" Z="{nz}" NodeType="Fragment" NeedsClean="yes" '
                    f'color="{col}" LabelJustification="{just}">'
                )
                lines.append(f'      <fragment id="{idg.next_id()}">')
                inner_id_map: Dict[int, int] = {}
                inner_col_attr = f' color="{col}"' if col != 3 else ""
                for inn in fd["inner_nodes"]:
                    in_xml_id = idg.next_id()
                    inner_id_map[inn["local_idx"]] = in_xml_id
                    if inn["node_type"] == "ExternalConnectionPoint":
                        lines.append(
                            f'        <n id="{in_xml_id}" p="{sx(inn["x"])} {sy(inn["y"])}" Z="{idg.next_z()}" '
                            f'NodeType="ExternalConnectionPoint" ExternalConnectionNum="1"/>'
                        )
                    elif inn["node_type"] == "GenericNickname" and inn.get("label"):
                        gn_lbl = escape(str(inn["label"]))
                        lines.append(
                            f'        <n id="{in_xml_id}" p="{sx(inn["x"])} {sy(inn["y"])}" Z="{idg.next_z()}" '
                            f'NodeType="GenericNickname" Element="0"{inner_col_attr}>'
                        )
                        lines.append(
                            f'          <t p="{sx(inn["x"])} {sy(inn["y"])}" Justification="Center">'
                            f'<s font="{label_font_id}" size="{label_size:.2f}" color="{col}">{gn_lbl}</s></t>'
                        )
                        lines.append("        </n>")
                    else:
                        el = int(inn["element"])
                        chg_attr = f' Charge="{inn["charge"]}"' if inn.get("charge") else ""
                        iso_attr = f' Isotope="{inn["isotope"]}"' if inn.get("isotope") else ""
                        lines.append(
                            f'        <n id="{in_xml_id}" p="{sx(inn["x"])} {sy(inn["y"])}" Z="{idg.next_z()}" '
                            f'Element="{el}"{chg_attr}{iso_attr}{inner_col_attr}/>'
                        )
                for ib in fd["inner_bonds"]:
                    b_ord = ib["order"]
                    ord_attr = f' Order="{int(b_ord) if b_ord in (1.0, 2.0, 3.0) else b_ord}"' if b_ord != 1.0 else ""
                    idisp = ib.get("display") or ""
                    idisp_attr = f' Display="{idisp}"' if idisp else ""
                    lines.append(
                        f'        <b id="{idg.next_id()}" Z="{idg.next_z()}" '
                        f'B="{inner_id_map[ib["a_idx"]]}" E="{inner_id_map[ib["b_idx"]]}"{ord_attr}{idisp_attr}{inner_col_attr}/>'
                    )
                lines.append("      </fragment>")
                lines.append(
                    f'      <t p="{sx(tx_f)} {sy(ty_f)}" Justification="{just}" LabelJustification="{just}">'
                    f'{_spans_to_s_xml(frag_spans)}</t>'
                )
                lines.append("    </n>")
            else:
                el = int(nd.get("element", 6))
                nt_val = nd.get("node_type", "")
                chg_v = int(nd.get("charge") or 0)
                rad_v = int(nd.get("radical") or 0)
                iso_v = int(nd.get("isotope") or 0)
                el_attr = f' Element="{el}"' if (el != 6 and el != 0) else ""
                chg_attr = f' Charge="{chg_v}"' if chg_v else ""
                rad_attr = ' Radical="Doublet"' if rad_v == 1 else (' Radical="Triplet"' if rad_v >= 2 else "")
                iso_attr = f' Isotope="{iso_v}"' if iso_v else ""
                inc_bds = inc_bonds_map.get(aid, [])
                has_special_bond = any(
                    str(ib.get("kind", "")) in ("partial", "hbond", "dative", "ionic")
                    or str(ib.get("display", "")).lower() == "dative"
                    for ib in inc_bds
                )
                nh_attr = ""
                nh_spec = nd.get("num_h")
                if el > 0 and (
                    has_special_bond
                    or el in (1, 5, 13, 31)
                    or (el not in (6, 7, 8, 9, 15, 16, 17, 35, 53))
                    or (el in (7, 8, 15, 16) and nh_spec == 0)
                    or len(inc_bds) == 0
                    or chg_v
                    or rad_v
                    or iso_v
                ):
                    if nh_spec is not None:
                        nh_val = max(0, int(nh_spec))
                    else:
                        bo_s = sum(
                            float(ib.get("order", 1.0) or 1.0)
                            for ib in inc_bds
                            if str(ib.get("kind", "")) not in ("hbond", "dative", "ionic")
                            and str(ib.get("display", "")).lower() != "dative"
                        )
                        sh = _SHELLS.get(el)
                        if el == 1 and chg_v > 0:
                            nh_val = 0
                        elif el == 6:
                            nh_val = (
                                max(0, int(round(4 - abs(chg_v) - rad_v - bo_s)))
                                if (chg_v or rad_v or iso_v or has_special_bond or len(inc_bds) == 0)
                                else 0
                            )
                        elif el in (5, 13, 31) and chg_v < 0:
                            nh_val = max(0, int(round(3 - chg_v - bo_s - rad_v)))
                        elif sh:
                            if chg_v > 0 and el in (7, 8, 15, 16, 17, 35, 53):
                                tgt = sh[0] + chg_v
                            elif chg_v < 0:
                                tgt = max(0, sh[0] + chg_v)
                            else:
                                tgt = sh[0]
                                for cand_s in sh:
                                    tgt = cand_s
                                    if cand_s >= bo_s - 1e-6:
                                        break
                            nh_val = max(0, int(round(tgt - bo_s - rad_v)))
                        else:
                            nh_val = 0
                    nh_attr = f' NumHydrogens="{nh_val}"'
                col_attr = f' color="{col}"' if col != 3 else ""
                ldisp_val = nd.get("label_display")
                ldisp_attr = f' LabelDisplay="{escape(str(ldisp_val))}"' if ldisp_val else ""
                nbr_pts_g = [
                    (float(mol.nodes[x]["x"]), float(mol.nodes[x]["y"]))
                    for x in adj_mol.get(aid, [])
                    if x in mol.nodes
                ]
                res_g = resolve_node_label(nd, nbr_pts_g, font_size=label_size, bond_len=bond_len)
                if res_g is not None:
                    disp_lbl = res_g.display_text
                    just = res_g.justification
                    tx = float(nd["x"]) + res_g.anchor_offset[0]
                    ty = float(nd["y"]) + res_g.anchor_offset[1]
                    if nt_val == "GenericNickname" and just == "Right" and ("(" in disp_lbl or ")" in disp_lbl):
                        nt_val = "Nickname"
                    nt_attr = f' NodeType="{nt_val}"' if nt_val not in ("", "Element") else ""
                    lbl_spans = label_runs_to_spans(
                        res_g.display_runs,
                        color_idx=col,
                        font_size=label_size,
                        label_font_id=label_font_id,
                        symbol_font_id=symbol_font_id,
                    )
                    lines.append(
                        f'    <n id="{nid}" p="{px} {py}" Z="{nz}"{nt_attr}{el_attr}{chg_attr}{rad_attr}{iso_attr}{nh_attr}{col_attr}{ldisp_attr}>'
                    )
                    lines.append(
                        f'      <t p="{sx(tx)} {sy(ty)}" Justification="{just}" LabelJustification="{just}">'
                        f'{_spans_to_s_xml(lbl_spans)}</t>'
                    )
                    lines.append("    </n>")
                else:
                    nt_attr = f' NodeType="{nt_val}"' if nt_val not in ("", "Element") else ""
                    lj_val = str(nd.get("label_justification") or "").strip().capitalize()
                    lj_attr = f' LabelJustification="{lj_val}"' if lj_val in ("Left", "Right", "Center") else ""
                    lines.append(
                        f'    <n id="{nid}" p="{px} {py}" Z="{nz}"{nt_attr}{el_attr}{chg_attr}{rad_attr}{iso_attr}{nh_attr}{col_attr}{ldisp_attr}{lj_attr}/>'
                    )

        # Write bonds
        for bd in mol.bonds:
            ksort = tuple(sorted((bd["b"], bd["e"])))
            bid = bond_xml_ids[ksort]
            bz = normal_bond_z[ksort]
            b_xml = node_xml_ids[bd["b"]]
            e_xml = node_xml_ids[bd["e"]]
            b_kind = str(bd.get("kind", "") or "").lower()
            ord_v = float(bd.get("order", 1.0))
            disp = bd.get("display") or ""
            if b_kind == "hbond":
                ord_attr = ' Order="hydrogen"'
                if not disp:
                    disp = "Dash"
            elif b_kind == "dative":
                ord_attr = ' Order="dative"'
            elif b_kind == "ionic":
                ord_attr = ' Order="ionic"'
            elif ord_v == 1.5:
                ord_attr = ' Order="1.5"'
            elif ord_v in (2.0, 3.0):
                ord_attr = f' Order="{int(ord_v)}"'
            else:
                ord_attr = ""
            disp_attr = f' Display="{disp}"' if disp else ""
            dpos = bd.get("double_position") or ""
            if (
                dpos not in ("Center", "Left", "Right")
                and (abs(ord_v - 2.0) < 0.2 or abs(ord_v - 1.5) < 0.2)
                and bd["b"] in mol.nodes
                and bd["e"] in mol.nodes
            ):
                ring_dp = resolve_ring_double_position(
                    bd["b"],
                    bd["e"],
                    (float(mol.nodes[bd["b"]]["x"]), float(mol.nodes[bd["b"]]["y"])),
                    (float(mol.nodes[bd["e"]]["x"]), float(mol.nodes[bd["e"]]["y"])),
                    adj_mol,
                    lambda nid: (float(mol.nodes[nid]["x"]), float(mol.nodes[nid]["y"])),
                    bond_orders=bond_orders_mol,
                )
                if ring_dp:
                    dpos = ring_dp
            dpos_attr = f' DoublePosition="{dpos}"' if dpos in ("Center", "Left", "Right") else ""
            col = int(bd.get("color_idx", 3))
            col_attr = f' color="{col}"' if col != 3 else ""
            cross_ids = [
                str(bond_xml_ids.get(ck, global_bond_xml_ids.get(ck)))
                for ck in bd.get("crosses_keys", [])
                if (ck in bond_xml_ids or ck in global_bond_xml_ids)
            ]
            cb_attr = f' CrossingBonds="{" ".join(cross_ids)}"' if cross_ids else ""
            lines.append(
                f'    <b id="{bid}" Z="{bz}" B="{b_xml}" E="{e_xml}"{ord_attr}{disp_attr}{dpos_attr}{col_attr}{cb_attr}/>'
            )

        lines.append("  </fragment>")

        # 4b. Emit extra per-molecule graphics (wavy scission bars, etc.)
        for eln in getattr(mol, "extra_lines", []):
            p1, p2 = eln["p1"], eln["p2"]
            lt_e = f' LineType="{eln["line_type"]}"' if eln.get("line_type") else ""
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Line"{lt_e} '
                f'BoundingBox="{sx(p1[0])} {sy(p1[1])} {sx(p2[0])} {sy(p2[1])}" '
                f'color="{int(eln.get("color_idx", 3))}" LineWidth="{float(eln.get("line_width", 1.5)):.2f}"/>'
            )

        # 4c. Emit visible single-electron radical dots along widest open bisector (optional for desktop ChemDraw)
        import math as _math
        if style.get("emit_radical_electron_graphics", True):
            for aid, nd in mol.nodes.items():
                if int(nd.get("radical", 0) or 0) < 1 or nd.get("node_type") == "Fragment":
                    continue
                nbr_angs: List[float] = []
                for bd in mol.bonds:
                    other_id = bd["e"] if bd["b"] == aid else (bd["b"] if bd["e"] == aid else None)
                    if other_id and other_id in mol.nodes:
                        on = mol.nodes[other_id]
                        nbr_angs.append(_math.atan2(on["y"] - nd["y"], on["x"] - nd["x"]))
                if not nbr_angs:
                    open_ang = -_math.pi * 0.25
                elif len(nbr_angs) == 1:
                    open_ang = nbr_angs[0] + _math.pi
                else:
                    s_angs = sorted(nbr_angs)
                    best_gap = -1.0
                    open_ang = 0.0
                    for idx_a in range(len(s_angs)):
                        a_curr = s_angs[idx_a]
                        a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * _math.pi if idx_a + 1 == len(s_angs) else 0.0)
                        gap_a = a_next - a_curr
                        if gap_a > best_gap:
                            best_gap = gap_a
                            open_ang = a_curr + 0.5 * gap_a
                has_lbl = bool(
                    nd.get("custom_text")
                    or nd.get("explicit_label")
                    or int(nd.get("element", 6)) != 6
                    or int(nd.get("charge") or 0) != 0
                    or int(nd.get("isotope") or 0) != 0
                    or len(nbr_angs) == 0
                )
                dot_dist = (0.52 * bond_len) if has_lbl else max(5.5, min(6.5, 0.24 * bond_len))
                rx = nd["x"] + dot_dist * _math.cos(open_ang)
                ry = nd["y"] + dot_dist * _math.sin(open_ang)
                rcol = int(nd.get("color_idx", 3))
                rad_cnt = int(nd.get("radical", 0) or 0)
                if rad_cnt >= 2:
                    tx_p = -_math.sin(open_ang) * 2.1
                    ty_p = _math.cos(open_ang) * 2.1
                    for sign_d in (-1.0, 1.0):
                        dx_r, dy_r = rx + sign_d * tx_p, ry + sign_d * ty_p
                        lines.append(
                            f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" SymbolType="Electron" '
                            f'BoundingBox="{sx(dx_r)} {sy(dy_r)} {sx(dx_r + 10.0)} {sy(dy_r)}" color="{rcol}"/>'
                        )
                else:
                    lines.append(
                        f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" SymbolType="Electron" '
                        f'BoundingBox="{sx(rx)} {sy(ry)} {sx(rx + 10.0)} {sy(ry)}" color="{rcol}"/>'
                    )

        # 4d. Native ChemDraw sShaded orbital spheres AFTER </fragment> so bond < sphere < bold label!
        for sp in sshaded_spheres:
            if sp.attach_atom_id and sp.attach_atom_id in mol.nodes:
                an = mol.nodes[sp.attach_atom_id]
                lcol = sp.link_color_idx if sp.link_color_idx is not None else 3
                disp_attr = f' LineType="{sp.display_link}"' if sp.display_link else ""
                lw_attr = f' LineWidth="{bold_width:.2f}"' if sp.display_link == "Bold" else ""
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Line" '
                    f'BoundingBox="{sx(sp.cx)} {sy(sp.cy)} {sx(an["x"])} {sy(an["y"])}" '
                    f'color="{lcol}"{disp_attr}{lw_attr}/>'
                )
            lines.append(
                _format_sshaded_orbital_xml(
                    id_val=idg.next_id(),
                    z_val=idg.next_z(),
                    color_idx=sp.color_idx,
                    cx_s=sx(sp.cx),
                    cy_s=sy(sp.cy),
                    cx_r_s=sx(sp.cx + sp.radius),
                    cy_r_s=sy(sp.cy + sp.radius),
                    orbital_type=sp.orbital_type or "sShaded",
                )
            )

        # 5. Sphere centered labels AFTER bonds & sShaded spheres so high Z renders crisply on top!
        for sp in mol.spheres:
            if not str(sp.label or "").strip():
                continue
            sp_sz = (
                float(sp.label_size)
                if sp.label_size is not None
                else (round(0.554 * bond_len, 1) if is_sshaded_sphere(sp) else label_size * 0.85)
            )
            lines.append(
                f'  <t id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'p="{sx(sp.cx)} {sy(sp.cy + 0.34 * sp_sz)}" '
                f'CaptionJustification="Center" Justification="Center" LabelJustification="Center">'
                f'<s font="{label_font_id}" size="{sp_sz:.1f}" face="1" color="{sp.text_color_idx}">{escape(sp.label)}</s></t>'
            )

        # 5b. Per-molecule graphics (e.g. symmetric anhydride curved parentheses) & captions (e.g. subscript "2")
        for gr in getattr(mol, "graphics", []):
            gkind = gr.get("kind", "")
            gcol = int(gr.get("color_idx", 3))
            glw = float(gr.get("line_width", 1.2))
            if gkind in ("orbital_sphere", "sphere"):
                cx_m, cy_m = gr["center"]
                r_m = float(gr.get("radius", 0.60 * bond_len))
                otype = str(gr.get("orbital_type", "sShaded") or "sShaded")
                lines.append(
                    _format_sshaded_orbital_xml(
                        id_val=idg.next_id(),
                        z_val=idg.next_z(),
                        color_idx=gcol,
                        cx_s=sx(cx_m),
                        cy_s=sy(cy_m),
                        cx_r_s=sx(cx_m + r_m),
                        cy_r_s=sy(cy_m + r_m),
                        orbital_type=otype,
                    )
                )
            elif gkind == "orbital_lobe":
                cx_m, cy_m = gr["center"]
                tx_om, ty_om = gr["tip"]
                otype = gr.get("orbital_type", "pFilled")
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Orbital" '
                    f'OrbitalType="{escape(str(otype))}" '
                    f'Center3D="{sx(cx_m)} {sy(cy_m)} 0" MajorAxisEnd3D="{sx(tx_om)} {sy(ty_om)} 0" '
                    f'BoundingBox="{sx(tx_om)} {sy(ty_om)} {sx(cx_m)} {sy(cy_m)}" '
                    f'color="{gcol}" LineWidth="{glw:.2f}"/>'
                )
            elif gkind == "bracket":
                p1_m, p2_m = gr["p1"], gr["p2"]
                btype = gr.get("bracket_type", "Square")
                lip_m = float(gr.get("lip_size", 60.0))
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Bracket" '
                    f'BracketType="{escape(str(btype))}" LipSize="{lip_m:.0f}" '
                    f'BoundingBox="{sx(p1_m[0])} {sy(p1_m[1])} {sx(p2_m[0])} {sy(p2_m[1])}" '
                    f'color="{gcol}" LineWidth="{glw:.2f}"/>'
                )
            elif gkind == "arc":
                p1_m, p2_m = gr["p1"], gr["p2"]
                ang_m = float(gr.get("angular_size", 180.0))
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Arc" '
                    f'AngularSize="{ang_m:.1f}" '
                    f'BoundingBox="{sx(p1_m[0])} {sy(p1_m[1])} {sx(p2_m[0])} {sy(p2_m[1])}" '
                    f'color="{gcol}" LineWidth="{glw:.2f}"/>'
                )
            elif gkind == "symbol":
                cx_sm, cy_sm = gr["center"]
                stype_m = str(gr.get("symbol_type", "Electron"))
                if "lonepair" in stype_m.lower() or "lone_pair" in stype_m.lower():
                    (lpcx, lpcy), lp1, lp2, _, _ = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                    dx_lp, dy_lp = lp2[0] - lp1[0], lp2[1] - lp1[1]
                    lines.append(
                        f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                        f'SymbolType="LonePair" '
                        f'BoundingBox="{sx(lpcx)} {sy(lpcy)} {sx(lpcx + dx_lp)} {sy(lpcy + dy_lp)}" '
                        f'color="{gcol}"/>'
                    )
                else:
                    sz_sm = float(gr.get("radius", 10.0))
                    lines.append(
                        f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                        f'SymbolType="{escape(stype_m)}" '
                        f'BoundingBox="{sx(cx_sm)} {sy(cy_sm)} {sx(cx_sm + sz_sm)} {sy(cy_sm)}" '
                        f'color="{gcol}"/>'
                    )
            elif gkind == "lone_pair":
                (lpcx, lpcy), lp1, lp2, _, _ = resolve_lone_pair_geometry(gr, bond_len=bond_len)
                dx_lp, dy_lp = lp2[0] - lp1[0], lp2[1] - lp1[1]
                lines.append(
                    f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Symbol" '
                    f'SymbolType="LonePair" '
                    f'BoundingBox="{sx(lpcx)} {sy(lpcy)} {sx(lpcx + dx_lp)} {sy(lpcy + dy_lp)}" '
                    f'color="{gcol}"/>'
                )
        for cap in getattr(mol, "captions", []):
            just_mc = cap.get("justification", "Center")
            ccol_mc = int(cap.get("color_idx", 3))
            csz_mc = float(cap.get("size", label_size))
            cface_mc = int(cap.get("face", 0))
            cfont_mc = int(cap.get("font_id", label_font_id))
            spans_mc = parse_rich_text(
                cap["text"],
                default_color_idx=ccol_mc,
                default_size=csz_mc,
                default_face=cface_mc,
                label_font_id=cfont_mc,
                symbol_font_id=symbol_font_id,
                style=style,
            )
            lh_mc = ' LineHeight="auto"' if any("\n" in sp["text"] for sp in spans_mc) else ""
            lines.append(
                f'  <t id="{idg.next_id()}" Z="{idg.next_z()}" '
                f'p="{sx(cap["x"])} {sy(cap["y"])}" '
                f'CaptionJustification="{just_mc}" Justification="{just_mc}" LabelJustification="{just_mc}"{lh_mc}>'
                + _spans_to_s_xml(spans_mc)
                + "</t>"
            )

    # 5c. Scene-level sShaded orbital spheres (e.g. substituent legend) emitted AFTER molecules and BEFORE captions
    for gr in deferred_scene_spheres:
        cx_o, cy_o = gr["center"]
        r_o = float(gr.get("radius", 0.60 * bond_len))
        gcol_o = int(gr.get("color_idx", 3))
        otype_o = str(gr.get("orbital_type", "sShaded") or "sShaded")
        lines.append(
            _format_sshaded_orbital_xml(
                id_val=idg.next_id(),
                z_val=idg.next_z(),
                color_idx=gcol_o,
                cx_s=sx(cx_o),
                cy_s=sy(cy_o),
                cx_r_s=sx(cx_o + r_o),
                cy_r_s=sy(cy_o + r_o),
                orbital_type=otype_o,
            )
        )

    # 6. Scene arrows (linear, curved, fishhook, equilibrium/unequal_equilibrium, dashed, retrosynthetic, double-headed, no-go) and multi-span captions
    for raw_arr in scene.arrows:
      for arr in expand_scene_arrow_specs(raw_arr):
        tx, ty = arr["tail"]
        hx, hy = arr["head"]
        acol = int(arr.get("color_idx", 3))
        htype = arr.get("head_type", "Full")
        ttype = arr.get("tail_type", "")
        astyle = arr.get("arrow_style", "Solid")
        ltype = arr.get("line_type", "")
        hsize = int(arr.get("head_size", 1000))
        is_headless = (not htype) and (not ttype)
        ht_attr = f' ArrowheadHead="{htype}"' if htype else ""
        tt_attr = f' ArrowheadTail="{ttype}"' if ttype else ""
        head_meta = "" if is_headless else f' ArrowheadType="{astyle}" HeadSize="{hsize}"'
        lt_attr = f' LineType="{ltype}"' if ltype else ""
        lw_v = arr.get("line_width")
        lw_attr = f' LineWidth="{float(lw_v):.2f}"' if lw_v is not None else ""
        sp_attr = f' ArrowShaftSpacing="{int(arr["shaft_spacing"])}"' if arr.get("shaft_spacing") else ""
        curve_attrs = ""
        if arr.get("angular_size") is not None and arr.get("center") is not None:
            cx_a, cy_a = arr["center"]
            r_arc = ((tx - cx_a) ** 2 + (ty - cy_a) ** 2) ** 0.5
            mx_a, my_a = arr["major_end"] if arr.get("major_end") is not None else (cx_a + r_arc, cy_a)
            nx_a, my_mn = arr["minor_end"] if arr.get("minor_end") is not None else (cx_a, cy_a + r_arc)
            curve_attrs = (
                f' Center3D="{sx(cx_a)} {sy(cy_a)} 0"'
                f' MajorAxisEnd3D="{sx(mx_a)} {sy(my_a)} 0"'
                f' MinorAxisEnd3D="{sx(nx_a)} {sy(my_mn)} 0"'
                f' AngularSize="{float(arr["angular_size"]):.2f}"'
            )
        slash_lines = list(arr.get("slash_lines") or [])
        nogo_val = str(arr.get("no_go") or "").strip()
        if not slash_lines and nogo_val.lower() == "cross":
            from ..layout.scene_primitives import make_no_go_slashes
            slash_lines = make_no_go_slashes((tx, ty), (hx, hy))
        # Emit portable geometric <graphic GraphicType="Line"/> strokes instead of NoGo="Cross"
        # so CDXML-to-CDX converters preserve the cross cleanly without desktop ChemDraw double-drawing.
        nogo_attr = f' NoGo="{escape(nogo_val)}"' if (nogo_val and not slash_lines) else ""
        lines.append(
            f'  <arrow id="{idg.next_id()}" Z="{idg.next_z()}" '
            f'Tail3D="{sx(tx)} {sy(ty)} 0" Head3D="{sx(hx)} {sy(hy)} 0"{curve_attrs}'
            f'{ht_attr}{tt_attr}{head_meta}{sp_attr}{lt_attr}{lw_attr}{nogo_attr} color="{acol}"/>'
        )
        for sp1, sp2 in slash_lines:
            lines.append(
                f'  <graphic id="{idg.next_id()}" Z="{idg.next_z()}" GraphicType="Line" '
                f'LineWidth="1.60" BoundingBox="{sx(sp1[0])} {sy(sp1[1])} {sx(sp2[0])} {sy(sp2[1])}" color="{acol}"/>'
            )
    used_cjk_font = False
    for cap in scene.captions:
        just = cap.get("justification", "Center")
        ccol = int(cap.get("color_idx", 3))
        csz = float(cap.get("size", label_size))
        cface = int(cap.get("face", 0))
        cap_has_cjk = _text_has_cjk(cap["text"])
        if cap_has_cjk and "font_id" not in cap:
            cfont = cjk_font_id
            used_cjk_font = True
        else:
            cfont = int(cap.get("font_id", label_font_id))
            if cfont == cjk_font_id:
                used_cjk_font = True
        spans = parse_rich_text(
            cap["text"],
            default_color_idx=ccol,
            default_size=csz,
            default_face=cface,
            label_font_id=cfont,
            symbol_font_id=symbol_font_id,
            style=style,
        )
        lh_attr = ' LineHeight="auto"' if any("\n" in sp["text"] for sp in spans) else ""
        lines.append(
            f'  <t id="{idg.next_id()}" Z="{idg.next_z()}" '
            f'p="{sx(cap["x"])} {sy(cap["y"])}" '
            f'CaptionJustification="{just}" Justification="{just}" LabelJustification="{just}"{lh_attr}>'
            + _spans_to_s_xml(spans)
            + "</t>"
        )

    if used_cjk_font or any(_text_has_cjk(ln) for ln in lines):
        lines.insert(
            fonttable_close_idx,
            f'  <font id="{cjk_font_id}" charset="GB2312" name="{escape(cjk_font_name)}"/>',
        )

    lines.append("</page>")
    lines.append("</CDXML>")
    return "\n".join(lines) + "\n"


def write_cdxml(scene: AssembledScene, out_path: str | Path) -> Path:
    """Write an AssembledScene to disk as UTF-8 CDXML."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = scene_to_cdxml_text(scene)
    # Validate XML well-formedness before returning
    ET.fromstring(text)
    out.write_text(text, encoding="utf-8")
    return out
