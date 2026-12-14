#!/usr/bin/env python3
"""
Generate 7 distinct, precision Lattice Gauge Bench logos matching the dimensions,
typography, layout, and studio line-art aesthetic of dioptra_logo.jpg (1376x768).

Concepts:
  01 - 4D Hypercubic Tesseract & Plaquette Core (4D Wilson Lattice Spacetime)
  02 - Oriented Wilson Plaquette & Staple Sum (Elementary U_mu * U_nu * U_mu^dag * U_nu^dag Loop & Staples)
  03 - Periodic 4-Torus & Z2-Odd Torelon Winding Loop (Torelon String Tension & Boundary Winding)
  04 - SU(2) Quaternion 3-Sphere Hopf Bundle (Kennedy-Pendleton Heat-Bath & Over-Relaxation on S^3)
  05 - Self-Dual Kramers-Wannier Z2 Phase Lattice (Primal/Dual Lattice & First-Order beta_c Tunneling)
  06 - Glueball 0++ GEVP Correlator & Flux-Tube Ring (A_1^{++} Spectroscopy & Closed Color-Flux Loop)
  07 - Continuum Scaling Window & Falsifiability Gate Caliper (3-Sigma Gate Horizon & R_0 Extrapolation)
"""

import math
import os
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

# Exact reference dimensions from /home/akarta/Projects/dioptra/assets/dioptra_logo.jpg
WIDTH = 1376
HEIGHT = 768
SCALE = 4  # 4x supersampling for ultra-crisp anti-aliased line art and typography
W_S = WIDTH * SCALE
H_S = HEIGHT * SCALE

# Studio paper off-white palette matching dioptra_logo.jpg
BG_FILL_RGBA = (232, 232, 230, 255)
INK = (0, 0, 0, 255)

# Layout anchors (1x coordinates matched to dioptra_logo.jpg)
DIVIDER_X = 632
DIVIDER_TOP = 185
DIVIDER_BOT = 582
DIVIDER_WIDTH = 9

TEXT_X = 688
TITLE_Y1 = 174  # "Lattice Gauge" (cap top ~197)
TITLE_Y2 = 260  # "Bench"
SUB_X = 690
SUB_Y1 = 368    # "Stratum"
SUB_Y2 = 434    # "Research"
SUB_Y3 = 500    # "Group" (descender bottom ~584, aligned with divider bottom 582)

EMBLEM_CX = 372
EMBLEM_CY = 384

ADWAITA_FONT = "/usr/share/fonts/Adwaita/AdwaitaSans-Regular.ttf"
FALLBACK_BOLD = "/usr/share/fonts/gsfonts/NimbusSans-Bold.otf"
FALLBACK_REG = "/usr/share/fonts/gsfonts/NimbusSans-Regular.otf"


def load_fonts(scale: int):
    """Load geometric grotesque fonts closely matching dioptra_logo.jpg."""
    if os.path.exists(ADWAITA_FONT):
        font_title = ImageFont.truetype(ADWAITA_FONT, int(96 * scale))
        font_title.set_variation_by_axes([32, 740])  # Bold geometric display weight
        font_sub = ImageFont.truetype(ADWAITA_FONT, int(72 * scale))
        font_sub.set_variation_by_axes([32, 520])    # Medium weight matching Stratum Research Group
    else:
        font_title = ImageFont.truetype(FALLBACK_BOLD, int(96 * scale))
        font_sub = ImageFont.truetype(FALLBACK_REG, int(72 * scale))
    return font_title, font_sub


def create_studio_background(w: int, h: int, seed: int = 108) -> Image.Image:
    """Generate subtle studio paper off-white background matching dioptra_logo.jpg."""
    rng = np.random.default_rng(seed)
    y_grad = np.linspace(232.2, 230.8, h)[:, None]
    x_grad = np.linspace(231.8, 231.0, w)[None, :]
    base_luma = (y_grad + x_grad) / 2.0

    bg = np.zeros((h, w, 3), dtype=np.float32)
    bg[:, :, 0] = base_luma
    bg[:, :, 1] = base_luma
    bg[:, :, 2] = base_luma - 1.0  # subtle warm studio paper tone

    noise = rng.normal(0.0, 1.15, size=(h, w, 3))
    bg = np.clip(bg + noise, 0, 255).astype(np.uint8)
    return Image.fromarray(bg)


def render_base_template(draw: ImageDraw.ImageDraw, scale: int = SCALE) -> None:
    """Render the vertical divider bar and right-hand typography stack."""
    div_x = DIVIDER_X * scale
    div_w = DIVIDER_WIDTH * scale
    y0 = DIVIDER_TOP * scale
    y1 = DIVIDER_BOT * scale
    draw.rectangle([div_x - div_w // 2, y0, div_x + div_w // 2, y1], fill=INK)

    font_title, font_sub = load_fonts(scale)

    # Project Name: Lattice Gauge Bench
    draw.text((int(TEXT_X * scale), int(TITLE_Y1 * scale)), "Lattice Gauge", font=font_title, fill=INK)
    draw.text((int(TEXT_X * scale), int(TITLE_Y2 * scale)), "Bench", font=font_title, fill=INK)

    # Research Group Subtitle: Stratum Research Group
    draw.text((int(SUB_X * scale), int(SUB_Y1 * scale)), "Stratum", font=font_sub, fill=INK)
    draw.text((int(SUB_X * scale), int(SUB_Y2 * scale)), "Research", font=font_sub, fill=INK)
    draw.text((int(SUB_X * scale), int(SUB_Y3 * scale)), "Group", font=font_sub, fill=INK)


# ---------------------------------------------------------------------------
# GEOMETRY HELPERS (4x supersampled vector primitives)
# ---------------------------------------------------------------------------

def draw_thick_line(draw: ImageDraw.ImageDraw, p0, p1, width: float) -> None:
    """Draw a round-capped line of exact pixel thickness."""
    w = max(1, int(round(width)))
    draw.line([p0, p1], fill=INK, width=w)
    r = w / 2.0
    for px, py in (p0, p1):
        draw.ellipse([px - r, py - r, px + r, py + r], fill=INK)


def draw_dashed_line(draw: ImageDraw.ImageDraw, p0, p1, width: float, dash_len: float, gap_len: float) -> None:
    """Draw an evenly spaced dashed segment between p0 and p1."""
    dx = p1[0] - p0[0]
    dy = p1[1] - p0[1]
    dist = math.hypot(dx, dy)
    if dist < 1e-6:
        return
    ux, uy = dx / dist, dy / dist
    pos = 0.0
    while pos < dist:
        end = min(pos + dash_len, dist)
        q0 = (p0[0] + ux * pos, p0[1] + uy * pos)
        q1 = (p0[0] + ux * end, p0[1] + uy * end)
        draw_thick_line(draw, q0, q1, width)
        pos += dash_len + gap_len


def draw_chevron(draw: ImageDraw.ImageDraw, pos, angle_rad: float, size: float, width: float) -> None:
    """Draw a crisp directional gauge-link chevron arrowhead centered at pos."""
    tip_x = pos[0] + math.cos(angle_rad) * (size * 0.55)
    tip_y = pos[1] + math.sin(angle_rad) * (size * 0.55)
    spread = math.radians(32)
    for sign in (-1, 1):
        back_ang = angle_rad + math.pi + sign * spread
        bx = tip_x + math.cos(back_ang) * size
        by = tip_y + math.sin(back_ang) * size
        draw_thick_line(draw, (bx, by), (tip_x, tip_y), width)


def draw_node(draw: ImageDraw.ImageDraw, pt, radius: float, filled: bool = True, stroke: float = 0.0) -> None:
    """Draw either a solid filled site vertex or a hollow ring vertex knocked out with BG_FILL_RGBA."""
    x, y = pt
    if filled:
        draw.ellipse([x - radius, y - radius, x + radius, y + radius], fill=INK)
    else:
        draw.ellipse([x - radius, y - radius, x + radius, y + radius], fill=BG_FILL_RGBA, outline=INK, width=max(1, int(round(stroke))))


def draw_rotated_ellipse(draw: ImageDraw.ImageDraw, cx: float, cy: float, rx: float, ry: float,
                         angle_deg: float, width: float, start_deg: float = 0.0, end_deg: float = 360.0,
                         dashed: bool = False) -> None:
    """Sample a smooth rotated ellipse or elliptical arc."""
    ang = math.radians(angle_deg)
    ca, sa = math.cos(ang), math.sin(ang)
    steps = max(90, int(abs(end_deg - start_deg) * 0.8))
    pts = []
    for i in range(steps + 1):
        t = math.radians(start_deg + (end_deg - start_deg) * (i / steps))
        ex = rx * math.cos(t)
        ey = ry * math.sin(t)
        px = cx + ex * ca - ey * sa
        py = cy + ex * sa + ey * ca
        pts.append((px, py))

    if not dashed:
        for i in range(len(pts) - 1):
            draw_thick_line(draw, pts[i], pts[i + 1], width)
    else:
        for i in range(0, len(pts) - 1, 4):
            if i + 2 < len(pts):
                draw_thick_line(draw, pts[i], pts[i + 1], width)
                draw_thick_line(draw, pts[i + 1], pts[i + 2], width)


# ---------------------------------------------------------------------------
# 7 EMBLEM CONCEPTS FOR LATTICE GAUGE BENCH
# ---------------------------------------------------------------------------

def draw_concept_01_hypercube_tesseract(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 01: 4D Hypercubic Tesseract & Plaquette Core.
    B3 Coxeter octagrammic projection of a 4D hypercube (16 sites, 32 gauge links)
    with a highlighted inner elementary Wilson plaquette loop.
    """
    draw = ImageDraw.Draw(overlay)
    r_outer = 162 * s
    r_inner = 76 * s

    outer_pts = []
    inner_pts = []
    for i in range(8):
        ang = math.radians(22.5 + i * 45.0)
        outer_pts.append((cx + r_outer * math.cos(ang), cy + r_outer * math.sin(ang)))
        inner_pts.append((cx + r_inner * math.cos(ang), cy + r_inner * math.sin(ang)))

    # Outer 8-cycle perimeter links
    for i in range(8):
        draw_thick_line(draw, outer_pts[i], outer_pts[(i + 1) % 8], 8.5 * s)

    # Cross-dimensional hypercube chords connecting outer to inner ring
    for i in range(8):
        draw_thick_line(draw, outer_pts[i], inner_pts[i], 5.5 * s)
        draw_thick_line(draw, outer_pts[i], inner_pts[(i + 1) % 8], 4.5 * s)
        draw_thick_line(draw, outer_pts[i], inner_pts[(i - 1) % 8], 4.5 * s)

    # Inner octagram links
    for i in range(8):
        draw_thick_line(draw, inner_pts[i], inner_pts[(i + 3) % 8], 4.5 * s)

    # Highlighted central elementary 4-link Wilson plaquette square
    plaq_idx = [1, 3, 5, 7]
    for k in range(4):
        p0 = inner_pts[plaq_idx[k]]
        p1 = inner_pts[plaq_idx[(k + 1) % 4]]
        draw_thick_line(draw, p0, p1, 10.0 * s)
        mid = ((p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0)
        ang = math.atan2(p1[1] - p0[1], p1[0] - p0[0])
        draw_chevron(draw, mid, ang, 16 * s, 6.5 * s)

    # Lattice site vertices
    for pt in outer_pts:
        draw_node(draw, pt, 10.5 * s, filled=True)
    for i, pt in enumerate(inner_pts):
        if i in plaq_idx:
            draw_node(draw, pt, 10.5 * s, filled=False, stroke=6.0 * s)
        else:
            draw_node(draw, pt, 7.5 * s, filled=True)

    # Central gauge-invariant trace singlet
    draw_node(draw, (cx, cy), 19 * s, filled=False, stroke=6.5 * s)
    draw_node(draw, (cx, cy), 7.5 * s, filled=True)


def draw_concept_02_wilson_plaquette_staples(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 02: Oriented Wilson Plaquette & Staple Sum.
    An active link U_mu(x) flanked by its forward and backward 3-link staples Sigma_nu,
    forming the exact local Wilson action update neighborhood.
    """
    draw = ImageDraw.Draw(overlay)
    step = 104 * s

    # 3x3 local lattice plane centered at (cx, cy), with active vertical link in center column
    # Sites: x in {-1, 0, +1}, y in {-0.5, +0.5} plus outer grid context stubs
    x_cols = [cx - step, cx, cx + step]
    y_top = cy - 72 * s
    y_bot = cy + 72 * s

    # Subtle extended lattice coordinate stubs beyond the 2-plaquette neighborhood
    stub = 42 * s
    for x in x_cols:
        draw_thick_line(draw, (x, y_top - stub), (x, y_top), 4.5 * s)
        draw_thick_line(draw, (x, y_bot), (x, y_bot + stub), 4.5 * s)
    for y in (y_top, y_bot):
        draw_thick_line(draw, (x_cols[0] - stub, y), (x_cols[0], y), 4.5 * s)
        draw_thick_line(draw, (x_cols[2], y), (x_cols[2] + stub, y), 4.5 * s)

    # Left backward staple (dashed technical stroke showing conjugate staple contribution)
    l_tl, l_bl = (x_cols[0], y_top), (x_cols[0], y_bot)
    c_t, c_b = (x_cols[1], y_top), (x_cols[1], y_bot)
    r_tr, r_br = (x_cols[2], y_top), (x_cols[2], y_bot)

    draw_dashed_line(draw, c_b, l_bl, 6.5 * s, 14 * s, 11 * s)
    draw_dashed_line(draw, l_bl, l_tl, 6.5 * s, 14 * s, 11 * s)
    draw_dashed_line(draw, l_tl, c_t, 6.5 * s, 14 * s, 11 * s)

    # Right forward oriented Wilson plaquette (bold solid oriented loop)
    draw_thick_line(draw, c_b, r_br, 8.5 * s)
    draw_thick_line(draw, r_br, r_tr, 8.5 * s)
    draw_thick_line(draw, r_tr, c_t, 8.5 * s)

    # Central updated link U_mu(x): primary heavy stroke
    draw_thick_line(draw, c_b, c_t, 12.5 * s)

    # Directional chevrons around the closed right Wilson plaquette (counter-clockwise U_mu U_nu U_mu^dag U_nu^dag)
    draw_chevron(draw, ((c_b[0] + r_br[0]) / 2, y_bot), 0.0, 20 * s, 7.0 * s)
    draw_chevron(draw, (x_cols[2], (y_bot + y_top) / 2), -math.pi / 2, 20 * s, 7.0 * s)
    draw_chevron(draw, ((r_tr[0] + c_t[0]) / 2, y_top), math.pi, 20 * s, 7.0 * s)
    draw_chevron(draw, (x_cols[1], (y_top + y_bot) / 2), -math.pi / 2, 24 * s, 8.5 * s)

    # Circular holonomy badge inside the right plaquette (counter-clockwise circulation)
    px_c = (x_cols[1] + x_cols[2]) / 2.0
    py_c = cy
    r_loop = 28 * s
    draw.arc([px_c - r_loop, py_c - r_loop, px_c + r_loop, py_c + r_loop], start=50, end=315, fill=INK, width=int(5.5 * s))
    tip_ang = math.radians(50)
    # PIL angles increase clockwise, so tangent in decreasing-angle (CCW) direction is tip_ang - pi/2
    draw_chevron(draw, (px_c + r_loop * math.cos(tip_ang), py_c + r_loop * math.sin(tip_ang)), tip_ang - math.pi / 2, 13 * s, 5.5 * s)

    # Left staple center node
    lx_c = (x_cols[0] + x_cols[1]) / 2.0
    draw_node(draw, (lx_c, cy), 8 * s, filled=True)

    # Site vertices (central active link endpoints as crisp double rings, corners as solid sites)
    for pt in (l_tl, l_bl, r_tr, r_br):
        draw_node(draw, pt, 11 * s, filled=True)
    for pt in (c_t, c_b):
        draw_node(draw, pt, 15 * s, filled=False, stroke=7.5 * s)
        draw_node(draw, pt, 5.5 * s, filled=True)


def draw_concept_03_torelon_periodic_torus(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 03: Periodic 4-Torus & Z2-Odd Torelon Winding Loop.
    Architectural wireframe torus with longitudinal/meridional lattice discretization
    and a bold non-contractible spatial Polyakov/torelon loop winding around the cycle.
    """
    draw = ImageDraw.Draw(overlay)
    rx_outer, ry_outer = 168 * s, 108 * s
    rx_hole, ry_hole = 56 * s, 32 * s

    # Meridional cross-sectional lattice ribs around the torus azimuth
    num_ribs = 12
    for i in range(num_ribs):
        phi = (2.0 * math.pi * i) / num_ribs
        # Center of meridional tube cross-section in tilted projection
        R_mid_x = (rx_outer + rx_hole) / 2.0
        R_mid_y = (ry_outer + ry_hole) / 2.0
        tube_rx = (rx_outer - rx_hole) / 2.0
        tube_ry = (ry_outer - ry_hole) / 2.0

        mx = cx + R_mid_x * math.cos(phi)
        my = cy + R_mid_y * math.sin(phi)
        # Project meridional loop
        pts = []
        for k in range(37):
            theta = (2.0 * math.pi * k) / 36.0
            # Radial offset in torus plane + vertical z offset
            rad_off = math.cos(theta)
            z_off = math.sin(theta)
            px = cx + (R_mid_x + tube_rx * rad_off) * math.cos(phi)
            py = cy + (R_mid_y + tube_ry * rad_off) * math.sin(phi) - (34 * s) * z_off
            pts.append((px, py))
        for k in range(len(pts) - 1):
            draw_thick_line(draw, pts[k], pts[k + 1], 3.8 * s)

    # Outer equator and inner throat boundary ellipses
    draw_rotated_ellipse(draw, cx, cy, rx_outer, ry_outer + 18 * s, 0.0, 8.0 * s)
    draw_rotated_ellipse(draw, cx, cy - 4 * s, rx_hole, ry_hole, 0.0, 7.0 * s)
    # Upper throat crease arc
    draw.arc([cx - rx_hole * 1.28, cy - ry_hole * 1.55, cx + rx_hole * 1.28, cy + ry_hole * 0.95],
             start=195, end=345, fill=INK, width=int(5.5 * s))

    # Bold non-contractible Z2-odd Torelon / Spatial Polyakov Winding Loop
    rx_tor, ry_tor = 114 * s, 68 * s
    draw_rotated_ellipse(draw, cx, cy - 6 * s, rx_tor, ry_tor, 0.0, 12.0 * s)

    # Directional winding chevrons & discrete lattice link nodes along the torelon loop
    for deg in (0, 90, 180, 270):
        rad = math.radians(deg)
        nx = cx + rx_tor * math.cos(rad)
        ny = (cy - 6 * s) + ry_tor * math.sin(rad)
        draw_node(draw, (nx, ny), 11.5 * s, filled=False, stroke=6.5 * s)

    for deg in (42, 222):
        rad = math.radians(deg)
        px = cx + rx_tor * math.cos(rad)
        py = (cy - 6 * s) + ry_tor * math.sin(rad)
        # Tangent vector of ellipse
        tx = -rx_tor * math.sin(rad)
        ty = ry_tor * math.cos(rad)
        tang = math.atan2(ty, tx)
        draw_chevron(draw, (px, py), tang, 21 * s, 8.0 * s)


def draw_concept_04_su2_quaternion_sphere(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 04: SU(2) Quaternion 3-Sphere Hopf Bundle.
    Stereographic projection of S^3 ~= SU(2) with orthogonal quaternion geodesic fibers
    and exact reflection over-relaxation vector across the staple axis.
    """
    r = 156 * s

    # Clip interior Hopf circles cleanly inside the S^3 boundary horizon
    fiber_layer = Image.new("RGBA", overlay.size, (0, 0, 0, 0))
    fdraw = ImageDraw.Draw(fiber_layer)

    # Nested tilted Hopf fibration great-circle projections
    for tilt, rx_f, ry_f, w_f in [
        (-28, 136 * s, 56 * s, 6.5 * s),
        (-28, 96 * s, 92 * s, 4.8 * s),
        (62, 136 * s, 56 * s, 6.5 * s),
        (62, 96 * s, 92 * s, 4.8 * s),
    ]:
        draw_rotated_ellipse(fdraw, cx, cy, rx_f, ry_f, tilt, w_f)

    # Staple alignment axis (diagonal diameter)
    axis_ang = math.radians(-28)
    ax_dx = r * math.cos(axis_ang)
    ax_dy = r * math.sin(axis_ang)
    draw_thick_line(fdraw, (cx - ax_dx, cy - ax_dy), (cx + ax_dx, cy + ax_dy), 6.0 * s)

    mask = Image.new("L", overlay.size, 0)
    ImageDraw.Draw(mask).ellipse([cx - r + 2 * s, cy - r + 2 * s, cx + r - 2 * s, cy + r - 2 * s], fill=255)
    overlay.paste(fiber_layer, (0, 0), mask)

    draw = ImageDraw.Draw(overlay)
    # Outer unit-norm ||q|| = 1 manifold boundary
    draw.ellipse([cx - r, cy - r, cx + r, cy + r], outline=INK, width=int(10.5 * s))

    # Over-relaxation reflection pair: q -> Sigma * q^dag * Sigma / |Sigma|^2 across staple axis
    q1_ang = axis_ang - math.radians(46)
    q2_ang = axis_ang + math.radians(46)
    rq = 112 * s
    q1 = (cx + rq * math.cos(q1_ang), cy + rq * math.sin(q1_ang))
    q2 = (cx + rq * math.cos(q2_ang), cy + rq * math.sin(q2_ang))

    draw_dashed_line(draw, q1, q2, 6.0 * s, 12 * s, 10 * s)
    draw_thick_line(draw, (cx, cy), q1, 9.5 * s)
    draw_thick_line(draw, (cx, cy), q2, 9.5 * s)

    # Unit quaternion nodes on S^3
    draw_node(draw, q1, 12 * s, filled=False, stroke=6.5 * s)
    draw_node(draw, q2, 12 * s, filled=True)
    # Identity pole node at +Sigma intersection
    draw_node(draw, (cx + ax_dx, cy + ax_dy), 10.5 * s, filled=True)
    draw_node(draw, (cx - ax_dx, cy - ax_dy), 10.5 * s, filled=True)

    # Central origin core
    draw_node(draw, (cx, cy), 18 * s, filled=False, stroke=7.0 * s)
    draw_node(draw, (cx, cy), 6.5 * s, filled=True)


def draw_concept_05_kramers_wannier_duality(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 05: Self-Dual Kramers-Wannier Z2 Phase Lattice.
    Interlocking primal (solid) and dual (offset dashed) 2x2 lattices locked at the
    exact self-dual critical coupling beta_c = 1/2 ln(1 + sqrt(2)).
    """
    draw = ImageDraw.Draw(overlay)
    step = 94 * s
    off = step / 2.0

    # Primal 3x3 site grid (2x2 plaquettes), shifted slightly up-left so primal+dual pair is centered
    p_cx = cx - off * 0.5
    p_cy = cy - off * 0.5
    d_cx = cx + off * 0.5
    d_cy = cy + off * 0.5

    # 1. Dual lattice (2x2 offset grid in crisp dashed lines)
    for i in (-1, 0, 1):
        y = d_cy + i * step
        x = d_cx + i * step
        draw_dashed_line(draw, (d_cx - step, y), (d_cx + step, y), 5.5 * s, 13 * s, 10 * s)
        draw_dashed_line(draw, (x, d_cy - step), (x, d_cy + step), 5.5 * s, 13 * s, 10 * s)

    # 2. Primal lattice (2x2 solid heavy grid with Z2 +/-1 spin states)
    for i in (-1, 0, 1):
        y = p_cy + i * step
        x = p_cx + i * step
        w = (9.5 * s) if i == 0 else (7.5 * s)
        draw_thick_line(draw, (p_cx - step, y), (p_cx + step, y), w)
        draw_thick_line(draw, (x, p_cy - step), (x, p_cy + step), w)

    # Highlight self-dual central nexus connecting primal center and dual center
    draw_thick_line(draw, (p_cx, p_cy), (d_cx, d_cy), 10.5 * s)

    # Primal vertices: alternating Z2 (+1 filled, -1 hollow ring) checkerboard configuration
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            pt = (p_cx + ix * step, p_cy + iy * step)
            is_plus = ((ix + iy) % 2 == 0)
            if ix == 0 and iy == 0:
                draw_node(draw, pt, 14 * s, filled=True)
            elif is_plus:
                draw_node(draw, pt, 10.5 * s, filled=True)
            else:
                draw_node(draw, pt, 10.5 * s, filled=False, stroke=6.0 * s)

    # Dual vertices at plaquette centers (hollow diamond/circle markers)
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            if ix == 1 or iy == 1:
                # Outer dual corner vertices
                pt = (d_cx + ix * step, d_cy + iy * step)
                draw_node(draw, pt, 7.5 * s, filled=False, stroke=4.8 * s)
            else:
                # Interior plaquette dual centers
                pt = (d_cx + ix * step, d_cy + iy * step)
                draw_node(draw, pt, 11 * s, filled=False, stroke=6.0 * s)
                draw_node(draw, pt, 4.0 * s, filled=True)


def draw_concept_06_glueball_correlator(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 06: A1++ (0++) Glueball GEVP Correlator & Euclidean Time Slices.
    Perspective sequence of spatial Wilson-loop operator planes propagating across
    Euclidean time t = 0, t_0, t, connected by exponential correlator decay envelopes
    (a direct structural nod to Dioptra's optical cone geometry, reimagined for lattice spectroscopy).
    """
    draw = ImageDraw.Draw(overlay)

    # Three Euclidean time-slice plaquette frames from left (source t=0) to right (sink t)
    x_left = cx - 128 * s
    x_mid = cx - 8 * s
    x_right = cx + 112 * s
    h_left = 104 * s
    h_right = 50 * s
    decay_rate = math.log(h_left / h_right)
    t_mid = (x_mid - x_left) / (x_right - x_left)
    h_mid = h_left * math.exp(-decay_rate * t_mid)

    slices = [
        (x_left,  44 * s, h_left,  8.5 * s),   # Source slice t = 0
        (x_mid,   33 * s, h_mid,   6.5 * s),   # GEVP reference slice t_0 (exact on exponential curve)
        (x_right, 24 * s, h_right, 8.5 * s),   # Asymptotic plateau slice t
    ]

    # Exponential decay envelope C(t) ~ exp(-m_{0++} t) connecting top and bottom corners
    t_vals = np.linspace(0.0, 1.0, 60)
    upper_pts = []
    lower_pts = []
    for tv in t_vals:
        xv = x_left + (x_right - x_left) * tv
        hv = h_left * math.exp(-decay_rate * tv)
        upper_pts.append((xv, cy - hv))
        lower_pts.append((xv, cy + hv))

    for i in range(len(upper_pts) - 1):
        draw_thick_line(draw, upper_pts[i], upper_pts[i + 1], 7.5 * s)
        draw_thick_line(draw, lower_pts[i], lower_pts[i + 1], 7.5 * s)

    # Central Euclidean time axis t
    draw_dashed_line(draw, (cx - 165 * s, cy), (cx + 162 * s, cy), 5.0 * s, 12 * s, 10 * s)
    draw_chevron(draw, (cx + 158 * s, cy), 0.0, 18 * s, 6.5 * s)

    # Render tilted spatial diamond/square Wilson-loop slices on each Euclidean time plane
    for idx, (sx, hw, hh, sw) in enumerate(slices):
        pts = [
            (sx, cy - hh),
            (sx + hw, cy - hh * 0.32),
            (sx, cy + hh),
            (sx - hw, cy + hh * 0.32),
        ]
        # Knock out interior slightly for clean depth layering
        draw.polygon(pts, fill=BG_FILL_RGBA)
        for k in range(4):
            draw_thick_line(draw, pts[k], pts[(k + 1) % 4], sw)
        # Internal APE-smeared glueball singlet ring on source & sink slices
        if idx in (0, 2):
            rr_x = hw * 0.42
            rr_y = hh * 0.42
            draw.ellipse([sx - rr_x, cy - rr_y, sx + rr_x, cy + rr_y], outline=INK, width=int(5.5 * s))
        for pt in pts:
            draw_node(draw, pt, (9.0 if idx != 1 else 7.0) * s, filled=(idx != 1), stroke=5.0 * s)


def draw_concept_07_continuum_gate_caliper(overlay: Image.Image, cx: float, cy: float, s: int) -> None:
    """
    Concept 07: Continuum Scaling Window & 3-Sigma Falsifiability Gate.
    Precision metrological benchmark frame with +/-3 sigma tolerance rails, three
    scaling-window ensembles (beta = 2.509, 2.600, 2.700) with error bars extrapolating
    linearly in a^2*sigma to the continuum intercept R_0 = m(0++)/sqrt(sigma) = 3.781(23),
    plus an excluded strong-coupling outlier node outside the scaling gate.
    """
    draw = ImageDraw.Draw(overlay)
    half = 148 * s
    left = cx - half
    right = cx + half
    top = cy - half
    bot = cy + half

    # Outer precision benchmark calibration frame with rounded corners
    draw.rounded_rectangle([left, top, right, bot], radius=int(18 * s), outline=INK, width=int(9.5 * s))

    # Axis ticks along bottom (a^2 sigma -> 0 at left wall) and left continuum intercept wall
    for frac in (0.22, 0.46, 0.70, 0.88):
        tx = left + (right - left) * frac
        draw_thick_line(draw, (tx, bot - 16 * s), (tx, bot), 5.5 * s)
        draw_thick_line(draw, (tx, top), (tx, top + 12 * s), 4.5 * s)

    # Continuum target intercept R_0 on left y-axis (a^2 sigma = 0)
    y_r0 = cy - 42 * s
    band_h = 30 * s
    # +/- 3-sigma falsifiability gate rails around the continuum extrapolation line
    slope_dy = 68 * s  # downward slope with increasing a^2 sigma

    x_gate_end = left + (right - left) * 0.76
    y_gate_end = y_r0 + slope_dy * 0.76

    # Vertical scaling-window cutoff gate line separating scaling window from beta=2.427 strong coupling
    draw_dashed_line(draw, (x_gate_end, top + 20 * s), (x_gate_end, bot - 20 * s), 5.0 * s, 11 * s, 9 * s)

    # Upper & lower 3-sigma acceptance corridor lines
    draw_dashed_line(draw, (left + 12 * s, y_r0 - band_h), (x_gate_end, y_gate_end - band_h), 4.5 * s, 10 * s, 9 * s)
    draw_dashed_line(draw, (left + 12 * s, y_r0 + band_h), (x_gate_end, y_gate_end + band_h), 4.5 * s, 10 * s, 9 * s)

    # Primary linear continuum extrapolation line: R(a) = R_0 + c * (a^2 sigma)
    draw_thick_line(draw, (left, y_r0), (x_gate_end, y_gate_end), 8.5 * s)

    # Continuum intercept target bullseye at a^2 sigma = 0 (left vertical axis)
    draw_node(draw, (left, y_r0), 16 * s, filled=False, stroke=7.5 * s)
    draw_node(draw, (left, y_r0), 6.0 * s, filled=True)

    # 3 scaling-window ensembles (beta = 2.700, 2.600, 2.509) with vertical jackknife error bars
    for frac, jitter, err in [(0.22, -3 * s, 17 * s), (0.46, 4 * s, 19 * s), (0.68, -2 * s, 21 * s)]:
        px = left + (right - left) * frac
        py = y_r0 + slope_dy * frac + jitter
        draw_thick_line(draw, (px, py - err), (px, py + err), 5.5 * s)
        draw_thick_line(draw, (px - 8 * s, py - err), (px + 8 * s, py - err), 5.0 * s)
        draw_thick_line(draw, (px - 8 * s, py + err), (px + 8 * s, py + err), 5.0 * s)
        draw_node(draw, (px, py), 10.0 * s, filled=True)

    # Out-of-window strong-coupling point (beta = 2.427, pulled below linear continuum trend, hollow node)
    ox = left + (right - left) * 0.88
    oy = y_r0 + slope_dy * 0.88 + 46 * s
    draw_thick_line(draw, (ox, oy - 18 * s), (ox, oy + 18 * s), 5.0 * s)
    draw_node(draw, (ox, oy), 10.5 * s, filled=False, stroke=6.0 * s)


CONCEPTS = [
    {
        "id": "lgb_logo_01_hypercube_tesseract",
        "title": "4D Hypercubic Tesseract & Plaquette Core",
        "desc": "Octagrammic B3 projection of a 4D hypercubic spacetime lattice with an oriented inner Wilson plaquette",
        "draw_fn": draw_concept_01_hypercube_tesseract,
    },
    {
        "id": "lgb_logo_02_wilson_plaquette_staples",
        "title": "Oriented Wilson Plaquette & Staple Sum",
        "desc": "Active gauge link U_mu(x) flanked by its forward oriented Wilson plaquette and dashed conjugate staple Sigma_nu",
        "draw_fn": draw_concept_02_wilson_plaquette_staples,
    },
    {
        "id": "lgb_logo_03_torelon_periodic_torus",
        "title": "Periodic Torus & Z2-Odd Torelon Winding Loop",
        "desc": "Discretized periodic spatial torus encircled by a non-contractible Z2-odd torelon / Polyakov flux loop",
        "draw_fn": draw_concept_03_torelon_periodic_torus,
    },
    {
        "id": "lgb_logo_04_su2_quaternion_sphere",
        "title": "SU(2) Quaternion 3-Sphere & Over-Relaxation",
        "desc": "Hopf-fibered S^3 ~= SU(2) manifold showing exact quaternion reflection over-relaxation across the staple axis",
        "draw_fn": draw_concept_04_su2_quaternion_sphere,
    },
    {
        "id": "lgb_logo_05_kramers_wannier_duality",
        "title": "Self-Dual Kramers-Wannier Z2 Phase Lattice",
        "desc": "Interlocking primal and dual Z2 lattices coupled at the exact self-dual critical point beta_c = 1/2 ln(1+sqrt(2))",
        "draw_fn": draw_concept_05_kramers_wannier_duality,
    },
    {
        "id": "lgb_logo_06_glueball_correlator",
        "title": "0++ Glueball GEVP Correlator & Time Slices",
        "desc": "Euclidean time-slice Wilson-loop operators connected by an exponential effective-mass correlator envelope",
        "draw_fn": draw_concept_06_glueball_correlator,
    },
    {
        "id": "lgb_logo_07_continuum_gate_caliper",
        "title": "Continuum Scaling Window & 3-Sigma Falsifiability Gate",
        "desc": "Metrological +/-3 sigma scaling corridor extrapolating R_0 = m(0++)/sqrt(sigma) to a^2*sigma -> 0 with gate cutoff",
        "draw_fn": draw_concept_07_continuum_gate_caliper,
    },
]


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    out_dir = repo_root / "assets" / "logos"
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[*] Building 7 Lattice Gauge Bench logos at {WIDTH}x{HEIGHT} ({SCALE}x supersampled to {W_S}x{H_S})...")
    base_bg = create_studio_background(WIDTH, HEIGHT, seed=108)

    for idx, concept in enumerate(CONCEPTS, start=1):
        print(f"[{idx}/7] Rendering {concept['id']}: {concept['title']}...")
        overlay = Image.new("RGBA", (W_S, H_S), (0, 0, 0, 0))

        # 1. Render Left Emblem
        concept["draw_fn"](overlay, EMBLEM_CX * SCALE, EMBLEM_CY * SCALE, SCALE)

        # 2. Render Vertical Divider + Right Typography
        draw_overlay = ImageDraw.Draw(overlay)
        render_base_template(draw_overlay, scale=SCALE)

        # 3. Downsample with Lanczos anti-aliasing
        overlay_1x = overlay.resize((WIDTH, HEIGHT), Image.Resampling.LANCZOS)

        # 4. Composite onto warm studio paper background
        composite = base_bg.copy()
        composite.paste(overlay_1x, (0, 0), overlay_1x)

        jpg_path = out_dir / f"{concept['id']}.jpg"
        png_path = out_dir / f"{concept['id']}.png"
        composite.save(jpg_path, quality=98, subsampling=0)
        composite.save(png_path)
        print(f"      -> Saved {jpg_path} & {png_path}")

        # Concept 07 is the canonical project logo for Lattice Gauge Bench
        if concept["id"] == "lgb_logo_07_continuum_gate_caliper":
            main_jpg = repo_root / "assets" / "lattice_gauge_bench_logo.jpg"
            main_png = repo_root / "assets" / "lattice_gauge_bench_logo.png"
            composite.save(main_jpg, quality=98, subsampling=0)
            composite.save(main_png)
            print(f"      -> Promoted primary logo to {main_jpg} & {main_png}")

    print("[+] All 7 Lattice Gauge Bench logos rendered successfully.")


if __name__ == "__main__":
    main()
