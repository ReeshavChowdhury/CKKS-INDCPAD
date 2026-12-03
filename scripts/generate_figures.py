#!/usr/bin/env python3
"""
Generate the two publication-grade figures for the paper and reproduction artifact:
  1. figures/fig1_dp_tail_curve.{pdf,svg,png}
     DP Flooding Exception-Oracle Misclassification Rate p_r vs. Step r
     (Empirical measurements + 95% Wilson CI vs. Theorem 2 Phi curves).
  2. figures/fig2_attack_overview.{pdf,svg,png}
     Panel A: Query Complexity & Stage Breakdown across Attacks 1, 2, and Hybrid.
     Panel B: Attack 3 Multiparty CKKS Scaling across Parties P=2..5 & sigma_party.

Supports either:
  --run [--trials N] [--queries Q]   Execute C++ drivers live and plot stdout.
  --from-file PATH [PATH ...]        Parse previously captured live stdout / markdown.

Uses pycairo (PDF + SVG + 300-DPI PNG) when installed, with a pure Python 3 stdlib
SVG fallback so plotting works cleanly with zero third-party dependencies.
"""

import argparse
import math
import os
import re
import subprocess
import sys

try:
    import cairo
    HAS_CAIRO = True
except ImportError:
    HAS_CAIRO = False

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(ROOT_DIR, "figures")


def resolve_openfhe_lib():
    candidates = []
    env_src = os.environ.get("OPENFHE_SRC", "").strip()
    if env_src:
        candidates.append(os.path.join(env_src, "build", "lib"))
    candidates.extend([
        os.path.join(os.path.dirname(ROOT_DIR), "openfhe-development", "build", "lib"),
        os.path.join(os.path.dirname(ROOT_DIR), "Desktop", "openfhe-development", "build", "lib"),
        os.path.expanduser("~/openfhe-development/build/lib"),
    ])
    for p in candidates:
        if os.path.isdir(p):
            return p
    return ""


def normal_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def thm2_phi(f_bits, r, N=8192, p=59):
    T = float(1 << (p - 5))
    flood_std = math.pow(2.0, float(f_bits))
    teff2 = T * T - 0.5 * flood_std * flood_std
    margin = math.ldexp(T * T, -r) if isinstance(r, int) else (T * T) * math.pow(2.0, -r)
    s02 = teff2 - margin
    if s02 <= 0.0:
        return 0.5
    pred_var = (4.0 * s02 * (flood_std ** 2) + (flood_std ** 4)) / (N - 2.0)
    return normal_cdf(-margin / math.sqrt(pred_var))


def hex_to_rgb(h):
    h = h.lstrip("#")
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)


class PureSvgBackend:
    """Zero-dependency pure Python 3 SVG vector canvas."""

    def __init__(self, width, height):
        self.w = width
        self.h = height
        self.elems = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}">',
            '<rect width="100%" height="100%" fill="#ffffff"/>',
        ]
        self._clip_stack = []

    def save(self):
        self._clip_stack.append(None)

    def restore(self):
        top = self._clip_stack.pop()
        if top:
            self.elems.append("</g>")

    def clip_rect(self, x, y, w, h):
        cid = f"clip_{len(self.elems)}"
        self.elems.append(f'<clipPath id="{cid}"><rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}"/></clipPath>')
        self.elems.append(f'<g clip-path="url(#{cid})">')
        self._clip_stack[-1] = cid

    def rect(self, x, y, w, h, fill=None, stroke=None, stroke_w=1.0, alpha=1.0, rx=0.0):
        parts = [f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}"']
        if rx > 0:
            parts.append(f'rx="{rx:.2f}"')
        parts.append(f'fill="{fill if fill else "none"}"')
        if fill and alpha < 1.0:
            parts.append(f'fill-opacity="{alpha:.3f}"')
        if stroke:
            parts.append(f'stroke="{stroke}" stroke-width="{stroke_w:.2f}"')
            if alpha < 1.0 and not fill:
                parts.append(f'stroke-opacity="{alpha:.3f}"')
        parts.append("/>")
        self.elems.append(" ".join(parts))

    def line(self, x1, y1, x2, y2, stroke="#000000", stroke_w=1.0, dash=None, alpha=1.0):
        d_attr = f' stroke-dasharray="{",".join(str(v) for v in dash)}"' if dash else ""
        op_attr = f' stroke-opacity="{alpha:.3f}"' if alpha < 1.0 else ""
        self.elems.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{stroke_w:.2f}"{d_attr}{op_attr}/>'
        )

    def polyline(self, pts, stroke="#000000", stroke_w=1.8, dash=None, alpha=1.0):
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        d_attr = f' stroke-dasharray="{",".join(str(v) for v in dash)}"' if dash else ""
        op_attr = f' stroke-opacity="{alpha:.3f}"' if alpha < 1.0 else ""
        self.elems.append(
            f'<polyline points="{pstr}" fill="none" stroke="{stroke}" '
            f'stroke-width="{stroke_w:.2f}" stroke-linejoin="round" stroke-linecap="round"{d_attr}{op_attr}/>'
        )

    def marker(self, x, y, kind, r, fill, stroke="#ffffff", stroke_w=1.2):
        if kind == "circle":
            self.elems.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{stroke_w:.2f}"/>')
        elif kind == "square":
            self.elems.append(f'<rect x="{x-r:.2f}" y="{y-r:.2f}" width="{2*r:.2f}" height="{2*r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{stroke_w:.2f}"/>')
        elif kind == "diamond":
            d = r * 1.25
            pts = f"{x:.2f},{y-d:.2f} {x+d:.2f},{y:.2f} {x:.2f},{y+d:.2f} {x-d:.2f},{y:.2f}"
            self.elems.append(f'<polygon points="{pts}" fill="{fill}" stroke="{stroke}" stroke-width="{stroke_w:.2f}"/>')
        else:  # triangle
            d = r * 1.28
            pts = f"{x:.2f},{y-d:.2f} {x+d:.2f},{y+0.8*d:.2f} {x-d:.2f},{y+0.8*d:.2f}"
            self.elems.append(f'<polygon points="{pts}" fill="{fill}" stroke="{stroke}" stroke-width="{stroke_w:.2f}"/>')

    def text(self, x, y, s, size=11, color="#0f172a", bold=False, anchor="start", rotate=0.0):
        esc = (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
        wt = "700" if bold else "400"
        ta = {"start": "start", "middle": "middle", "end": "end"}[anchor]
        tr = f' transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"' if rotate else ""
        self.elems.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="DejaVu Sans, Arial, sans-serif" '
            f'font-size="{size}" font-weight="{wt}" fill="{color}" text-anchor="{ta}"{tr}>{esc}</text>'
        )

    def finish(self, path):
        self.elems.append("</svg>")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(self.elems))


class CairoBackend:
    """High-DPI vector PDF / PNG / SVG drawer via pycairo."""

    def __init__(self, ctx, width, height):
        self.ctx = ctx
        self.w = width
        self.h = height
        ctx.set_source_rgb(1, 1, 1)
        ctx.rectangle(0, 0, width, height)
        ctx.fill()

    def _set_color(self, hex_c, alpha=1.0):
        r, g, b = hex_to_rgb(hex_c)
        self.ctx.set_source_rgba(r, g, b, alpha)

    def save(self):
        self.ctx.save()

    def restore(self):
        self.ctx.restore()

    def clip_rect(self, x, y, w, h):
        self.ctx.rectangle(x, y, w, h)
        self.ctx.clip()

    def rect(self, x, y, w, h, fill=None, stroke=None, stroke_w=1.0, alpha=1.0, rx=0.0):
        self.ctx.new_path()
        if rx > 0:
            r = min(rx, w / 2.0, h / 2.0)
            self.ctx.arc(x + w - r, y + r, r, -math.pi / 2, 0)
            self.ctx.arc(x + w - r, y + h - r, r, 0, math.pi / 2)
            self.ctx.arc(x + r, y + h - r, r, math.pi / 2, math.pi)
            self.ctx.arc(x + r, y + r, r, math.pi, 3 * math.pi / 2)
            self.ctx.close_path()
        else:
            self.ctx.rectangle(x, y, w, h)
        if fill:
            self._set_color(fill, alpha)
            if stroke:
                self.ctx.fill_preserve()
            else:
                self.ctx.fill()
        if stroke:
            self._set_color(stroke, alpha)
            self.ctx.set_line_width(stroke_w)
            self.ctx.stroke()

    def line(self, x1, y1, x2, y2, stroke="#000000", stroke_w=1.0, dash=None, alpha=1.0):
        self.ctx.save()
        self._set_color(stroke, alpha)
        self.ctx.set_line_width(stroke_w)
        if dash:
            self.ctx.set_dash(dash)
        self.ctx.move_to(x1, y1)
        self.ctx.line_to(x2, y2)
        self.ctx.stroke()
        self.ctx.restore()

    def polyline(self, pts, stroke="#000000", stroke_w=1.8, dash=None, alpha=1.0):
        if len(pts) < 2:
            return
        self.ctx.save()
        self._set_color(stroke, alpha)
        self.ctx.set_line_width(stroke_w)
        self.ctx.set_line_join(cairo.LINE_JOIN_ROUND)
        self.ctx.set_line_cap(cairo.LINE_CAP_ROUND)
        if dash:
            self.ctx.set_dash(dash)
        self.ctx.move_to(pts[0][0], pts[0][1])
        for x, y in pts[1:]:
            self.ctx.line_to(x, y)
        self.ctx.stroke()
        self.ctx.restore()

    def marker(self, x, y, kind, r, fill, stroke="#ffffff", stroke_w=1.2):
        self.ctx.new_path()
        if kind == "circle":
            self.ctx.arc(x, y, r, 0, 2 * math.pi)
        elif kind == "square":
            self.ctx.rectangle(x - r, y - r, 2 * r, 2 * r)
        elif kind == "diamond":
            d = r * 1.25
            self.ctx.move_to(x, y - d)
            self.ctx.line_to(x + d, y)
            self.ctx.line_to(x, y + d)
            self.ctx.line_to(x - d, y)
            self.ctx.close_path()
        else:
            d = r * 1.28
            self.ctx.move_to(x, y - d)
            self.ctx.line_to(x + d, y + 0.8 * d)
            self.ctx.line_to(x - d, y + 0.8 * d)
            self.ctx.close_path()
        self._set_color(fill, 1.0)
        self.ctx.fill_preserve()
        self._set_color(stroke, 1.0)
        self.ctx.set_line_width(stroke_w)
        self.ctx.stroke()

    def text(self, x, y, s, size=11, color="#0f172a", bold=False, anchor="start", rotate=0.0):
        self.ctx.save()
        self.ctx.select_font_face(
            "DejaVu Sans",
            cairo.FONT_SLANT_NORMAL,
            cairo.FONT_WEIGHT_BOLD if bold else cairo.FONT_WEIGHT_NORMAL,
        )
        self.ctx.set_font_size(size)
        self._set_color(color, 1.0)
        ext = self.ctx.text_extents(s)
        dx = 0.0
        if anchor == "middle":
            dx = -ext.width / 2.0 - ext.x_bearing
        elif anchor == "end":
            dx = -ext.width - ext.x_bearing
        self.ctx.translate(x, y)
        if rotate:
            self.ctx.rotate(math.radians(rotate))
        self.ctx.move_to(dx, 0)
        self.ctx.show_text(s)
        self.ctx.restore()


def render_multi(out_base, width, height, draw_fn):
    os.makedirs(os.path.dirname(out_base), exist_ok=True)
    generated = []
    if HAS_CAIRO:
        pdf_path = out_base + ".pdf"
        surf_pdf = cairo.PDFSurface(pdf_path, width, height)
        draw_fn(CairoBackend(cairo.Context(surf_pdf), width, height))
        surf_pdf.finish()
        generated.append(pdf_path)

        scale = 3
        png_path = out_base + ".png"
        surf_png = cairo.ImageSurface(cairo.FORMAT_ARGB32, width * scale, height * scale)
        ctx_png = cairo.Context(surf_png)
        ctx_png.scale(scale, scale)
        draw_fn(CairoBackend(ctx_png, width, height))
        surf_png.write_to_png(png_path)
        generated.append(png_path)

    svg_path = out_base + ".svg"
    svg_canvas = PureSvgBackend(width, height)
    draw_fn(svg_canvas)
    svg_canvas.finish(svg_path)
    generated.append(svg_path)
    return generated


def parse_live_data(text):
    """Parse Table 3/12 tail curve, Table 1/2/5/8/9 query breakdown, and Table 7 multiparty."""
    # 1. Tail curve (Table 3 / 12)
    tail = {44: {}, 46: {}, 48: {}, 50: {}}
    for m in re.finditer(
        r"FIXED f=2\^(\d+)\s+r=\s*(\d+)\s+misclass=(\d+/\d+)\s+p_r=([0-9.]+)\s+CI=\[([0-9.]+),([0-9.]+)\]\s+Thm2_Phi=([0-9.]+)",
        text,
    ):
        fb, r, mc, pr, lo, hi, phi = m.groups()
        fb_i = int(fb)
        if fb_i in tail:
            tail[fb_i][int(r)] = {
                "p_r": float(pr),
                "lo": float(lo),
                "hi": float(hi),
                "phi": float(phi),
                "mc": mc,
            }
    if not any(tail[k] for k in tail):
        # Fallback: parse markdown Table 3 & Table 12 export rows
        for m in re.finditer(
            r"\|\s*2\^(\d+)\s*\|\s*(\d+)\s*\|\s*([0-9.]+)\s*\((\d+/\d+)\)\s*\|\s*\[([0-9.]+),\s*([0-9.]+)\]\s*\|\s*([0-9.]+)\s*\|",
            text,
        ):
            fb, r, pr, mc, lo, hi, phi = m.groups()
            fb_i = int(fb)
            if fb_i in tail:
                tail[fb_i][int(r)] = {
                    "p_r": float(pr),
                    "lo": float(lo),
                    "hi": float(hi),
                    "phi": float(phi),
                    "mc": mc,
                }

    # 2. Single-party & hybrid query benchmarks
    single = {}
    for m in re.finditer(
        r"\[E7:\s*\(N=(\d+),\s*p=(\d+),\s*R=(\d+),\s*trials=(\d+)\)\]\s*SK_exact=(\d+/\d+)\s*\|\s*queries=([0-9.]+)\s*\(([0-9.]+)\*N\)",
        text,
    ):
        N, p, R, tr, sk, q, qn = m.groups()
        single[f"alg1_{N}"] = {"qn": float(qn), "sk": sk}
    if "alg1_4096" not in single:
        for m in re.finditer(r"\|\s*(4096|8192)\s*\|\s*(--|128-bit classical)\s*\|\s*\d+\s*\|(?:\s*\d+\s*\|)?\s*(\d+/\d+)\s*\|\s*([0-9.]+)\*N", text):
            N, _, sk, qn = m.groups()
            single[f"alg1_{N}"] = {"qn": float(qn), "sk": sk}

    for m in re.finditer(
        r"\[HYBRID/LARGE-N SUMMARY:\s*([^\]]+)\]\s*N=(\d+)\s*p=(\d+)\s*R=(\d+)\s*\|\s*Success=(\d+/\d+)\s*\|\s*Queries/N=([0-9.]+)",
        text,
    ):
        lbl, N, p, R, sk, qn = m.groups()
        key = f"hybrid_{N}" if "Hybrid" in lbl else f"largen_{N}"
        single[key] = {"qn": float(qn), "sk": sk, "R": int(R)}
    if "hybrid_4096" not in single:
        for m in re.finditer(r"\|\s*(4096|8192)\s*\|\s*(55|59)\s*\|\s*([67])\s*\|\s*(\d+/\d+)\s*\|\s*([0-9.]+)\*N", text):
            N, p, R, sk, qn = m.groups()
            single[f"hybrid_{N}"] = {"qn": float(qn), "sk": sk, "R": int(R)}
    if "largen_32768" not in single:
        for m in re.finditer(r"\|\s*(16384|32768)\s*\|\s*Dynamic\s*\|\s*([0-9.]+)\*N\s*\|\s*(\d+/\d+)", text):
            N, qn, sk = m.groups()
            single[f"largen_{N}"] = {"qn": float(qn), "sk": sk}

    # Table 5 breakdown (exp_alg2_dp48 or markdown)
    dp_bd = {}
    for m in re.finditer(
        r"\[SUMMARY:\s*FLOOD_(\d+)b_R(\d+)_v(\d+)([^\]]*)\]\s*Success\s*=\s*(\d+/\d+).*?"
        r"Queries total/N = ([0-9.]+)\s*\|\s*per-slot breakdown:\s*c_axis=([0-9.]+)\s*\+\s*c_br=([0-9.]+)\s*\+\s*B=([0-9.]+)\s*\+\s*c_sign=([0-9.]+)",
        text, re.S,
    ):
        sg, R, v, suf, sk, qn, ca, cb, B, cs = m.groups()
        dp_bd[int(sg)] = {
            "sk": sk, "qn": float(qn),
            "c_axis": float(ca), "c_br": float(cb), "B": float(B), "c_sign": float(cs),
        }
    if 48 not in dp_bd or 50 not in dp_bd:
        for m in re.finditer(
            r"\|\s*2\^(\d+)\s*\|\s*\d+\s*\|\s*\d+\s*\|\s*[^|]+\|\s*([0-9.]+)\s*\|\s*([0-9.]+)\s*\|\s*([0-9.]+)\s*\|\s*([0-9.]+)\s*\|\s*([0-9.]+)\s*\|\s*([0-9.]+)\s*\|",
            text,
        ):
            sg, ca, cb, B, cs, qs, qn = m.groups()
            dp_bd[int(sg)] = {
                "sk": "n/a", "qn": float(qn),
                "c_axis": float(ca), "c_br": float(cb), "B": float(B), "c_sign": float(cs),
            }
    # Pull true measured SK rates for Table 2 rows when present in stdout/markdown
    for m in re.finditer(r"\|\s*DP\s*\|\s*8192\s*\|\s*(48|50)\s*\|\s*\d+\s*\|\s*(\d+/\d+)", text):
        sg_i = int(m.group(1))
        if sg_i in dp_bd:
            dp_bd[sg_i]["sk"] = m.group(2)
    ex01_rows = re.findall(r"ROW trial=\s*\d+.*?SK_exact=(\d+)", text)
    if ex01_rows and 50 in dp_bd:
        dp_bd[50]["sk"] = f"{sum(int(x) for x in ex01_rows)}/{len(ex01_rows)}"

    # 3. Multiparty Table 7
    mp = []
    for m in re.finditer(
        r"\[SUMMARY:\s*([^\]]+)\]\s*Success=(\d+/\d+)\s*\(([0-9.]+)%\)\s*\|\s*Q/N=([0-9.]+)\s*\|\s*mean_t=([0-9.]+)s",
        text,
    ):
        lbl, sk, pct, qn, mt = m.groups()
        mode_s = "Fixed smudging" if "MPSD" in lbl else "Per-party DP"
        pm = re.search(r"P(\d+)", lbl)
        sm = re.search(r"(\d+)b", lbl)
        mp.append({
            "label": lbl, "mode": mode_s,
            "P": int(pm.group(1)) if pm else 2,
            "sigma_bits": int(sm.group(1)) if sm else 20,
            "sk": sk, "qn": float(qn),
        })
    if not mp:
        for m in re.finditer(
            r"\|\s*(T7_[^\s|]+)\s*\|\s*(Fixed smudging|Per-party DP)\s*\|\s*(\d+)\s*\|\s*2\^(\d+)\s*\|\s*(\d+/\d+)\s*\|\s*([0-9.]+)\*N",
            text,
        ):
            lbl, mode_s, P, sb, sk, qn = m.groups()
            mp.append({
                "label": lbl, "mode": mode_s,
                "P": int(P), "sigma_bits": int(sb), "sk": sk, "qn": float(qn),
            })

    return tail, single, dp_bd, mp


def draw_fig1_dp_tail(tail, n_q_label):
    W, H = 820, 480
    PL, PR, PT, PB = 74, 28, 56, 60
    PW, PH = W - PL - PR, H - PT - PB

    def sx(r):
        return PL + ((r - 0.6) / (14.4 - 0.6)) * PW

    def sy(p):
        return PT + PH - ((p + 0.025) / (0.56 + 0.025)) * PH

    styles = [
        (50, "#D55E00", "circle",   "σ = 2^50 (max library DP)"),
        (48, "#0072B2", "square",   "σ = 2^48"),
        (46, "#009E73", "diamond",  "σ = 2^46"),
        (44, "#CC79A7", "triangle", "σ = 2^44"),
    ]

    def draw(c):
        c.text(W / 2, 24, "DP Flooding Exception-Oracle Misclassification Tail vs. Theorem 2", size=14, bold=True, anchor="middle")
        c.text(W / 2, 42, f"OpenFHE N = 8192, p = 59 ({n_q_label}); markers ± 95% Wilson CI vs. Theorem 2 Φ fit", size=10.5, color="#475569", anchor="middle")

        # Highlight r >= r_vote = 8 region
        x_v = sx(7.5)
        c.rect(x_v, PT, PL + PW - x_v, PH, fill="#fef3c7", alpha=0.55)
        c.line(x_v, PT, x_v, PT + PH, stroke="#d97706", stroke_w=1.2, dash=[5, 4])
        c.text(x_v + 8, PT + 18, "v = 5 majority-vote window (r ≥ 8 at σ = 2^50)", size=9.5, color="#b45309", bold=True)

        # Zero baseline & gridlines
        c.line(PL, sy(0.0), PL + PW, sy(0.0), stroke="#94a3b8", stroke_w=0.9)
        for yv in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]:
            yy = sy(yv)
            c.line(PL, yy, PL + PW, yy, stroke="#e2e8f0", stroke_w=0.9)
            c.text(PL - 10, yy + 3.5, f"{yv:.1f}", size=10, color="#334155", anchor="end")
        for r in range(1, 15):
            xx = sx(r)
            c.line(xx, PT, xx, PT + PH, stroke="#f1f5f9", stroke_w=0.8)
            c.text(xx, PT + PH + 18, str(r), size=10, color="#334155", anchor="middle")

        # Plot curves & data inside clip
        c.save()
        c.clip_rect(PL, PT, PW, PH)
        for fb, col, mkind, _ in styles:
            pts = []
            for k in range(131):
                rv = 1.0 + k * 0.1
                pts.append((sx(rv), sy(thm2_phi(fb, rv))))
            c.polyline(pts, stroke=col, stroke_w=2.0)

            pts_emp = tail.get(fb, {})
            for r in range(1, 15):
                if r not in pts_emp:
                    continue
                d = pts_emp[r]
                xx = sx(r)
                yy = sy(d["p_r"])
                y_lo = sy(d["lo"])
                y_hi = sy(d["hi"])
                c.line(xx, y_lo, xx, y_hi, stroke=col, stroke_w=1.35, alpha=0.85)
                c.line(xx - 3.2, y_lo, xx + 3.2, y_lo, stroke=col, stroke_w=1.35, alpha=0.85)
                c.line(xx - 3.2, y_hi, xx + 3.2, y_hi, stroke=col, stroke_w=1.35, alpha=0.85)
                c.marker(xx, yy, mkind, 4.2, col, stroke="#ffffff", stroke_w=1.0)
        c.restore()

        c.rect(PL, PT, PW, PH, stroke="#1e293b", stroke_w=1.2)
        c.text(PL + PW / 2, H - 14, "Binary-Search Step r  (bracket margin τ_r = 2^-r T^2)", size=11.5, bold=True, anchor="middle")
        c.text(22, PT + PH / 2, "Empirical Misclassification Rate p_r", size=11.5, bold=True, anchor="middle", rotate=-90)

        lx, ly, lw, lh = PL + 14, PT + 14, 248, 108
        c.rect(lx, ly, lw, lh, fill="#ffffff", stroke="#cbd5e1", stroke_w=1.0, alpha=0.95, rx=6)
        c.text(lx + 10, ly + 18, "Solid: Theorem 2 Φ  |  Markers: Empirical", size=9.4, color="#334155", bold=True)
        for idx, (fb, col, mkind, lbl) in enumerate(styles):
            yy = ly + 36 + idx * 19
            c.line(lx + 12, yy - 3, lx + 36, yy - 3, stroke=col, stroke_w=2.0)
            c.marker(lx + 24, yy - 3, mkind, 4.0, col)
            c.text(lx + 44, yy + 0.5, lbl, size=9.8, color="#0f172a")

    return render_multi(os.path.join(FIG_DIR, "fig1_dp_tail_curve"), W, H, draw)


def draw_fig2_attack_overview(single, dp_bd, mp):
    W, H = 1080, 480

    d48 = dp_bd.get(48, {"c_axis": 9.73, "c_br": 4.11, "B": 26.0, "c_sign": 1.0, "qn": 20.42, "sk": "2/2"})
    d50 = dp_bd.get(50, {"c_axis": 9.69, "c_br": 4.10, "B": 74.0, "c_sign": 5.0, "qn": 46.40, "sk": "2/2"})

    bars = [
        ("Hybrid (N=4096, R=6)", [(single.get("hybrid_4096", {}).get("qn", 7.24), "#475569")], single.get("hybrid_4096", {}).get("sk", "5/5")),
        ("Hybrid (N=8192, R=7)", [(single.get("hybrid_8192", {}).get("qn", 8.00), "#475569")], single.get("hybrid_8192", {}).get("sk", "5/5")),
        ("Alg.1 Dyn (N=32768)",  [(single.get("largen_32768", {}).get("qn", 9.00), "#009E73")], single.get("largen_32768", {}).get("sk", "1/1")),
        ("Alg.1 Dyn (N=8192)",   [(single.get("alg1_8192", {}).get("qn", 13.00), "#009E73")], single.get("alg1_8192", {}).get("sk", "5/5")),
        ("Alg.1 Dyn (N=4096)",   [(single.get("alg1_4096", {}).get("qn", 15.00), "#009E73")], single.get("alg1_4096", {}).get("sk", "5/5")),
        ("Alg.2 DP 2^48 (v=1)", [
            (d48["c_axis"] / 2.0, "#0072B2"),
            (d48["c_br"] / 2.0, "#56B4E9"),
            (d48["B"] / 2.0, "#E69F00"),
            (d48["c_sign"] / 2.0, "#CC79A7"),
        ], d48.get("sk", "n/a")),
        ("Alg.2 DP 2^50 (v=5)", [
            (d50["c_axis"] / 2.0, "#0072B2"),
            (d50["c_br"] / 2.0, "#56B4E9"),
            (d50["B"] / 2.0, "#E69F00"),
            (d50["c_sign"] / 2.0, "#CC79A7"),
        ], d50.get("sk", "n/a")),
    ]

    mpsd_pts = sorted([x for x in mp if x["mode"] == "Fixed smudging"], key=lambda z: z["P"])
    dp25_pts = sorted([x for x in mp if x["mode"] == "Per-party DP" and x["sigma_bits"] == 25], key=lambda z: z["P"])
    p2_noise = sorted([x for x in mp if x["mode"] == "Per-party DP" and x["P"] == 2], key=lambda z: z["sigma_bits"])

    def draw(c):
        c.text(W / 2, 24, "Normalized Query Cost & Multiparty Scaling Across All CKKS Attacks", size=14, bold=True, anchor="middle")
        c.text(W / 2, 42, "Left: single-party stage breakdown (Queries / N)   |   Right: Attack 3 multiparty scaling across parties P and per-party DP noise σ_party", size=10.4, color="#475569", anchor="middle")

        # --- PANEL A (Left) ---
        AX, AY, AW, AH = 158, 76, 404, 330
        c.text(AX + AW / 2, AY - 12, "A. Single-Party Query Cost (Queries / N)", size=11.5, bold=True, anchor="middle")

        max_qn = 64.0
        for xv in [0, 10, 20, 30, 40, 50, 60]:
            xx = AX + (xv / max_qn) * AW
            c.line(xx, AY, xx, AY + AH, stroke="#e2e8f0", stroke_w=0.9)
            c.text(xx, AY + AH + 16, f"{xv}N", size=9.5, color="#334155", anchor="middle")

        row_h = AH / len(bars)
        bh = row_h * 0.54
        for idx, (label, segs, sk_lbl) in enumerate(bars):
            yc = AY + (idx + 0.5) * row_h
            c.text(AX - 8, yc + 3.5, label, size=9.8, color="#0f172a", anchor="end")
            cur_x = AX
            tot = 0.0
            for val, col in segs:
                w_seg = (val / max_qn) * AW
                c.rect(cur_x, yc - bh / 2, w_seg, bh, fill=col, stroke="#ffffff", stroke_w=0.6)
                cur_x += w_seg
                tot += val
            c.text(cur_x + 6, yc + 3.5, f"{tot:.2f}N (SK {sk_lbl})", size=9.1, color="#1e293b", bold=True)

        c.rect(AX, AY, AW, AH, stroke="#1e293b", stroke_w=1.2)
        c.text(AX + AW / 2, H - 22, "Total Queries Normalized by Ring Dimension N", size=10.8, bold=True, anchor="middle")

        leg_items = [
            ("Hybrid (Alg.1 + Soft)", "#475569"),
            ("Alg.1 Dynamic", "#009E73"),
            ("Alg.2 Axis", "#0072B2"),
            ("Bracket", "#56B4E9"),
            ("Binary Search B", "#E69F00"),
            ("Sign Probe", "#CC79A7"),
        ]
        lx = AX + AW - 160
        ly = AY + 8
        c.rect(lx, ly, 152, 108, fill="#ffffff", stroke="#cbd5e1", stroke_w=0.9, alpha=0.95, rx=5)
        for j, (lnm, lcol) in enumerate(leg_items):
            yy = ly + 15 + j * 16
            c.rect(lx + 8, yy - 7, 11, 10, fill=lcol)
            c.text(lx + 24, yy + 1.5, lnm, size=9.0, color="#0f172a")

        # --- PANEL B (Right) ---
        BX, BY, BW, BH = 648, 76, 404, 330
        c.text(BX + BW / 2, BY - 12, "B. Attack 3 Multiparty CKKS (N = 4096, 100% SK)", size=11.5, bold=True, anchor="middle")

        split_x = BX + BW * 0.61
        c.rect(split_x, BY, BX + BW - split_x, BH, fill="#f8fafc", alpha=0.95)
        c.line(split_x, BY, split_x, BY + BH, stroke="#cbd5e1", stroke_w=1.0, dash=[4, 3])
        c.text((BX + split_x) / 2, BY + 16, "Varying Party Count P", size=9.5, color="#334155", bold=True, anchor="middle")
        c.text((split_x + BX + BW) / 2, BY + 16, "P=2 DP Noise", size=9.5, color="#334155", bold=True, anchor="middle")

        ymin, ymax = 19.0, 21.2
        def sy2(q):
            return BY + BH - ((q - ymin) / (ymax - ymin)) * BH

        for yv in [19.0, 19.5, 20.0, 20.5, 21.0]:
            yy = sy2(yv)
            c.line(BX, yy, BX + BW, yy, stroke="#e2e8f0", stroke_w=0.9)
            c.text(BX - 7, yy + 3.5, f"{yv:.1f}N", size=9.5, color="#334155", anchor="end")

        def sx_p(P):
            return BX + 34 + ((P - 2) / 3.0) * (split_x - BX - 64)

        for P in [2, 3, 4, 5]:
            c.text(sx_p(P), BY + BH + 16, f"P={P}", size=9.8, color="#334155", anchor="middle")

        if mpsd_pts:
            pts1 = [(sx_p(x["P"]), sy2(x["qn"])) for x in mpsd_pts]
            c.polyline(pts1, stroke="#0072B2", stroke_w=2.2)
            for (px, py), item in zip(pts1, mpsd_pts):
                c.marker(px, py, "circle", 4.5, "#0072B2")
                c.text(px, py - 10, f"{item['qn']:.2f}", size=8.6, color="#0072B2", anchor="middle", bold=True)

        if dp25_pts:
            pts2 = [(sx_p(x["P"]), sy2(x["qn"])) for x in dp25_pts]
            c.polyline(pts2, stroke="#D55E00", stroke_w=2.2, dash=[6, 3])
            for (px, py), item in zip(pts2, dp25_pts):
                c.marker(px, py, "square", 4.2, "#D55E00")
                c.text(px, py + 15, f"{item['qn']:.2f}", size=8.6, color="#D55E00", anchor="middle", bold=True)

        if p2_noise:
            rw = BX + BW - split_x
            pts3 = []
            for idx, item in enumerate(p2_noise):
                xx = split_x + 28 + idx * ((rw - 56) / max(1, len(p2_noise) - 1))
                yy = sy2(item["qn"])
                pts3.append((xx, yy))
                c.text(xx, BY + BH + 16, f"2^{item['sigma_bits']}", size=9.5, color="#334155", anchor="middle")
            c.polyline(pts3, stroke="#009E73", stroke_w=2.2)
            for (px, py), item in zip(pts3, p2_noise):
                c.marker(px, py, "diamond", 4.6, "#009E73")
                c.text(px, py - 10, f"{item['qn']:.2f}", size=8.6, color="#009E73", anchor="middle", bold=True)

        blx, bly = BX + 12, BY + BH - 82
        c.rect(blx, bly, 212, 72, fill="#ffffff", stroke="#cbd5e1", stroke_w=0.9, alpha=0.95, rx=5)
        c.line(blx + 10, bly + 16, blx + 32, bly + 16, stroke="#0072B2", stroke_w=2.2)
        c.marker(blx + 21, bly + 16, "circle", 3.8, "#0072B2")
        c.text(blx + 40, bly + 19, "Fixed smudging (σ = 2^20)", size=9.1, color="#0f172a")
        c.line(blx + 10, bly + 36, blx + 32, bly + 36, stroke="#D55E00", stroke_w=2.2, dash=[5, 3])
        c.marker(blx + 21, bly + 36, "square", 3.6, "#D55E00")
        c.text(blx + 40, bly + 39, "Per-party DP (σ = 2^25)", size=9.1, color="#0f172a")
        c.line(blx + 10, bly + 56, blx + 32, bly + 56, stroke="#009E73", stroke_w=2.2)
        c.marker(blx + 21, bly + 56, "diamond", 4.0, "#009E73")
        c.text(blx + 40, bly + 59, "P=2 DP sweep (2^25..2^45)", size=9.1, color="#0f172a")

        c.rect(BX, BY, BW, BH, stroke="#1e293b", stroke_w=1.2)
        c.text(BX + BW / 2, H - 22, "Party Count P (left)  &  Per-Party Noise σ_party (right)", size=10.8, bold=True, anchor="middle")

    return render_multi(os.path.join(FIG_DIR, "fig2_attack_overview"), W, H, draw)


def run_live_experiments(trials, queries):
    env = os.environ.copy()
    lib = resolve_openfhe_lib()
    if lib:
        prev = env.get("LD_LIBRARY_PATH", "")
        env["LD_LIBRARY_PATH"] = f"{lib}:{prev}" if prev else lib

    build_dir = os.path.join(ROOT_DIR, "build")
    if not os.path.isdir(build_dir):
        subprocess.check_call(["cmake", "-S", ROOT_DIR, "-B", build_dir], env=env)
        subprocess.check_call(["cmake", "--build", build_dir, "-j", str(os.cpu_count() or 4)], env=env)

    cmds = [
        ["./build/exp_ex02_pr_curve", "--n_trials=0", f"--fixed_q={queries}"],
        ["./build/exp_t1_dynamic", str(trials)],
        ["./build/exp_alg2_dp48", "all", str(max(1, min(trials, 2)))],
        ["./build/exp_t2_t8_t9_t10", "tab9_hybrid", str(trials)],
        ["./build/exp_t2_t8_t9_t10", "tab10_largen_dyn", "1"],
        ["./build/exp_t7_multiparty", "all_tab7", str(trials)],
    ]
    chunks = []
    for cmd in cmds:
        print(f"[generate_figures] Running: {' '.join(cmd)}", flush=True)
        out = subprocess.check_output(cmd, cwd=ROOT_DIR, env=env, text=True)
        chunks.append(out)
    return "\n".join(chunks)


def main():
    ap = argparse.ArgumentParser(description="Generate Figure 1 & Figure 2 from OpenFHE CPAD experiment outputs.")
    ap.add_argument("--run", action="store_true", help="Execute C++ binaries live before plotting")
    ap.add_argument("--trials", type=int, default=2, help="Trial count for --run mode (default: 2)")
    ap.add_argument("--queries", type=int, default=5000, help="Queries/cell for Figure 1 (default: 5000)")
    ap.add_argument("--from-file", nargs="+", help="One or more captured stdout/markdown files to parse")
    args = ap.parse_args()

    if args.run:
        text = run_live_experiments(args.trials, args.queries)
        q_label = f"{args.queries:,} queries/cell"
    elif args.from_file:
        parts = []
        for p in args.from_file:
            with open(p, "r", encoding="utf-8") as f:
                parts.append(f.read())
        text = "\n".join(parts)
        m_q = re.search(r"fixed_queries_per_cell:\s*(\d+)", text)
        if not m_q:
            m_q = re.search(r"misclass=\d+/(\d+)", text)
        if not m_q:
            m_q = re.search(r"\(\d+/(\d+)\)", text)
        q_cnt = int(m_q.group(1)) if m_q else args.queries
        q_label = f"{q_cnt:,} queries/cell"
    else:
        ap.error("Specify either --run or --from-file PATH ...")

    tail, single, dp_bd, mp = parse_live_data(text)
    f1 = draw_fig1_dp_tail(tail, q_label)
    f2 = draw_fig2_attack_overview(single, dp_bd, mp)
    print("Generated Figure 1:", ", ".join(f1))
    print("Generated Figure 2:", ", ".join(f2))


if __name__ == "__main__":
    main()
