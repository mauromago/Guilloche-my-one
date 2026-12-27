#!/usr/bin/env python3
# Copyright (C) 2026 [Mauromago/EpicicloideAvanzata]
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# -*- coding: utf-8 -*-

import math
import inkex
from inkex import Path, PathElement, CubicSuperPath


ENV_PRESETS = {
    "env1":  [(0.495, 0.0), (0.0, 0.0), (0.495, 0.0), (0.0, 0.0), (0.0, 0.0)],
    "env2":  [(0.65, 25.0), (0.0, 0.0), (0.65, 25.0), (0.0, 0.0), (0.0, 0.0)],
    "env3":  [(0.75, 25.0), (0.0, 0.0), (0.24, -25.0), (0.0, 0.0), (0.0, 0.0)],
    "env4":  [(1.105, 0.0), (0.0, 0.0), (0.27625, 50.0), (0.0, 0.0), (0.0, 0.0)],
    "env5":  [(0.37464375, 25.0), (0.5655, 0.0), (0.37464375, -25.0), (0.0, 0.0), (0.0, 0.0)],
    "env6":  [(0.413725, 25.0), (0.45695, 50.0), (0.494, -25.0), (0.0, 0.0), (0.0, 0.0)],
    "env7":  [(0.624, 25.0), (0.312, 0.0), (0.624, 25.0), (0.0, 0.0), (0.0, 0.0)],
    "env8":  [(0.65, 50.0), (0.585, 0.0), (0.13, 0.0), (0.0, 0.0), (0.0, 0.0)],
    "env9":  [(0.07605, 25.0), (0.33345, 50.0), (0.468, -25.0), (0.32175, 0.0), (0.0, 0.0)],
    "env10": [(0.3575, -25.0), (0.3575, 0.0), (0.3575, 25.0), (0.3575, 50.0), (0.0, 0.0)],
    "env11": [(0.65, 25.0), (0.13, 50.0), (0.26, 25.0), (0.39, 0.0), (0.0, 0.0)],
    "env12": [(0.5525, -25.0), (0.0414375, 50.0), (0.15884375, 25.0), (0.0966875, 0.0), (0.28315625, -25.0)],
}


def linearize_path(path_elem, tolerance=0.05):
    p = path_elem.path.to_absolute()
    transform = path_elem.composed_transform()
    p = p.transform(transform)
    csp = CubicSuperPath(p)

    points = []
    for subpath in csp:
        if len(subpath) < 2:
            continue
        i = 0
        seg_list = [list(map(list, pt)) for pt in subpath]
        while i < len(seg_list) - 1:
            p0, h0, h1, p1 = seg_list[i][1], seg_list[i][2], seg_list[i + 1][0], seg_list[i + 1][1]
            box = (
                inkex.bezier.pointdistance(p0, h0)
                + inkex.bezier.pointdistance(h0, h1)
                + inkex.bezier.pointdistance(h1, p1)
            )
            chord = inkex.bezier.pointdistance(p0, p1)
            if (box - chord) > tolerance:
                b1, b2 = inkex.bezier.beziersplitatt([p0, h0, h1, p1], 0.5)
                seg_list[i][2] = list(b1[1])
                seg_list[i + 1][0] = list(b2[2])
                seg_list.insert(i + 1, [list(b1[2]), list(b1[3]), list(b2[1])])
            else:
                points.append((p0[0], p0[1]))
                i += 1
        last = seg_list[-1][1]
        if not points or inkex.bezier.pointdistance(points[-1], last) > 1e-6:
            points.append((last[0], last[1]))
        break

    if len(points) > 2 and inkex.bezier.pointdistance(points[0], points[-1]) > 1e-6:
        points.append(points[0])
    return points


def polygon_centroid(pts):
    area = 0.0
    cx = 0.0
    cy = 0.0
    n = len(pts) - 1
    if n < 3:
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        return (sum(xs) / len(xs), sum(ys) / len(ys))

    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[i + 1]
        cross = x0 * y1 - x1 * y0
        area += cross
        cx += (x0 + x1) * cross
        cy += (y0 + y1) * cross

    area *= 0.5
    if abs(area) < 1e-9:
        xs = [p[0] for p in pts[:-1]]
        ys = [p[1] for p in pts[:-1]]
        return (sum(xs) / len(xs), sum(ys) / len(ys))

    return (cx / (6.0 * area), cy / (6.0 * area))


def ray_polygon_intersections(origin, theta, poly):
    ox, oy = origin
    dx = math.cos(theta)
    dy = math.sin(theta)
    ts = []
    eps = 1e-9

    for i in range(len(poly) - 1):
        x1, y1 = poly[i]
        x2, y2 = poly[i + 1]
        vx = x2 - x1
        vy = y2 - y1

        denom = dx * vy - dy * vx
        if abs(denom) < eps:
            continue

        qpx = x1 - ox
        qpy = y1 - oy
        t = (qpx * vy - qpy * vx) / denom
        u = (qpx * dy - qpy * dx) / denom

        if t >= 0.0 and -eps <= u <= 1.0 + eps:
            ts.append(t)

    ts.sort()
    unique_ts = []
    for t in ts:
        if not unique_ts or abs(t - unique_ts[-1]) > 1e-5:
            unique_ts.append(t)
    return unique_ts


def bbox_area(pts):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    return (max(xs) - min(xs)) * (max(ys) - min(ys))


def sample_band(origin, poly_in, poly_out, thetas):
    samples = []
    ox, oy = origin
    multi_angles_deg = []

    for th in thetas:
        ts_in = ray_polygon_intersections(origin, th, poly_in)
        ts_out = ray_polygon_intersections(origin, th, poly_out)
        if not ts_in or not ts_out:
            continue

        if (len(ts_in) > 1) or (len(ts_out) > 1):
            multi_angles_deg.append(math.degrees(th) % 360.0)

        # Logica originale (v1): intersezione piu esterna sul bordo interno, piu interna su quello esterno
        r_in = max(ts_in)
        r_out = min(ts_out)

        r_mid = 0.5 * (r_in + r_out)
        half_w = 0.5 * (r_out - r_in)
        ux, uy = math.cos(th), math.sin(th)

        samples.append({
            "theta": th,
            "ux": ux,
            "uy": uy,
            "r_in": r_in,
            "r_out": r_out,
            "r_mid": r_mid,
            "half_w": half_w,
            "mid_pt": (ox + ux * r_mid, oy + uy * r_mid),
        })

    return samples, multi_angles_deg


def _eval_env_raw(presets, u, harmonics):
    total = 0.0
    for k in range(5):
        p_amp, p_phase_pct = presets[k]
        u_amp, u_phase_deg = harmonics[k]
        amp = p_amp + u_amp
        phase_shift = (p_phase_pct / 100.0) * 2.0 * math.pi + math.radians(u_phase_deg)
        total += amp * math.cos((k + 1) * u - phase_shift)
    return total


def compute_env_scale(func_name, harmonics, samples_count=720):
    presets = ENV_PRESETS.get(func_name)
    if not presets:
        return 1.0
    vals = [
        _eval_env_raw(presets, 2.0 * math.pi * i / samples_count, harmonics)
        for i in range(samples_count)
    ]
    peak = max(abs(min(vals)), abs(max(vals)))
    return (1.0 / peak) if peak > 1.0 else 1.0


def eval_pattern_value(func_name, u, harmonics, env_scale=1.0):
    if func_name == "line":
        return 0.0
    if func_name == "sin":
        return math.sin(u)
    if func_name == "cos":
        return math.cos(u)

    presets = ENV_PRESETS.get(func_name, [(0.0, 0.0)] * 5)
    return _eval_env_raw(presets, u, harmonics) * env_scale


def color_to_css_and_opacity(color_val):
    if isinstance(color_val, inkex.Color):
        try:
            # In Inkscape 1.4+/1.5 inkex.Color espone alpha/opacity o canali sRGB senza passare da to_rgba()
            rgb = color_val.to_rgb() if hasattr(color_val, "to_rgb") else color_val
            r = max(0, min(255, int(round(getattr(rgb, "red", 0)))))
            g = max(0, min(255, int(round(getattr(rgb, "green", 0)))))
            b = max(0, min(255, int(round(getattr(rgb, "blue", 0)))))

            alpha = getattr(color_val, "alpha", None)
            if alpha is None:
                alpha = getattr(color_val, "opacity", 1.0)
            opacity = max(0.0, min(1.0, float(alpha)))
            return f"#{r:02x}{g:02x}{b:02x}", opacity
        except Exception:
            try:
                raw = int(color_val)
            except Exception:
                return "#000000", 1.0
            color_val = raw

    long_color = int(color_val)
    if long_color < 0:
        long_color = long_color & 0xFFFFFFFF
    hex_str = f"{long_color:08x}"
    r = int(hex_str[0:2], 16)
    g = int(hex_str[2:4], 16)
    b = int(hex_str[4:6], 16)
    a = int(hex_str[6:8], 16) / 255.0
    return f"#{r:02x}{g:02x}{b:02x}", a


class GuillocheTestPolar(inkex.EffectExtension):
    def add_arguments(self, pars):
        pars.add_argument("--tab")
        pars.add_argument("--pattern_func", default="sin")
        pars.add_argument("--frequency", type=int, default=40)
        pars.add_argument("--turns", type=int, default=1)
        pars.add_argument("--phase_deg", type=float, default=0.0)
        pars.add_argument("--margin_pct", type=float, default=10.0)
        pars.add_argument("--nodes_per_wave", type=int, default=48)
        pars.add_argument("--warn_reentry", type=inkex.Boolean, default=True)
        pars.add_argument("--stroke_color", type=inkex.Color, default=inkex.Color(-16777216))
        pars.add_argument("--stroke_width", type=float, default=0.5)
        pars.add_argument("--amp1", type=float, default=0.0)
        pars.add_argument("--phase1", type=float, default=0.0)
        pars.add_argument("--amp2", type=float, default=0.0)
        pars.add_argument("--phase2", type=float, default=0.0)
        pars.add_argument("--amp3", type=float, default=0.0)
        pars.add_argument("--phase3", type=float, default=0.0)
        pars.add_argument("--amp4", type=float, default=0.0)
        pars.add_argument("--phase4", type=float, default=0.0)
        pars.add_argument("--amp5", type=float, default=0.0)
        pars.add_argument("--phase5", type=float, default=0.0)

    def effect(self):
        import traceback
        try:
            self._effect_impl()
        except Exception as exc:
            tb = traceback.format_exc(limit=4).strip()
            inkex.errormsg(
                f"Warning: eccezione durante l'esecuzione di Guilloche My: {exc}\n"
                f"Dettagli:\n{tb}\n"
                f"il disegno potrebbe non essere perfetto. Clicca OK ed il disegno proseguirà"
            )

    def _effect_impl(self):
            selected = [el for el in self.svg.selection.values() if isinstance(el, PathElement)]
            if len(selected) != 2:
                inkex.errormsg("Seleziona esattamente due tracciati chiusi (interno ed esterno).")
                return

            poly1 = linearize_path(selected[0], tolerance=0.05)
            poly2 = linearize_path(selected[1], tolerance=0.05)

            if bbox_area(poly1) <= bbox_area(poly2):
                poly_in, poly_out = poly1, poly2
            else:
                poly_in, poly_out = poly2, poly1

            center = polygon_centroid(poly_in)
            freq = max(1, self.options.frequency)
            turns = max(1, self.options.turns)
            # In SVG l'asse Y e' verso il basso, quindi una rotazione antioraria e' -radians(phase_deg)
            start_angle_rad = -math.radians(self.options.phase_deg)
            amp_scale = max(0.0, min(1.0, 1.0 - (self.options.margin_pct / 100.0)))

            pts_per_wave = max(8, self.options.nodes_per_wave)
            total_steps = freq * pts_per_wave
            total_angle = 2.0 * math.pi * turns

            # Semiretta iniziale ruotata di start_angle_rad (antioraria in SVG)
            thetas = [start_angle_rad + (total_angle * i / total_steps) for i in range(total_steps)]

            unique_angles = []
            angle_index_map = []
            eps_ang = 1e-9
            two_pi = 2.0 * math.pi
            for th in thetas:
                th_mod = th % two_pi
                found = None
                for idx, u_th in enumerate(unique_angles):
                    if abs(u_th - th_mod) < eps_ang:
                        found = idx
                        break
                if found is None:
                    found = len(unique_angles)
                    unique_angles.append(th_mod)
                angle_index_map.append((th, found))

            unique_samples, multi_angles_deg = sample_band(
                center, poly_in, poly_out, unique_angles
            )
            if len(unique_samples) < 3:
                inkex.errormsg("Impossibile trovare intersezioni sufficienti tra i tracciati.")
                return

            if self.options.warn_reentry and multi_angles_deg:
                deg_min = min(multi_angles_deg)
                deg_max = max(multi_angles_deg)
                inkex.errormsg(
                    f"Attenzione: rilevate {len(multi_angles_deg)} semirette con multi-intersezione "
                    f"(angolo circa {deg_min:.0f}°-{deg_max:.0f}°). "
                    f"il disegno potrebbe non essere perfetto. Clicca OK ed il disegno proseguirà"
                )

            harmonics = [
                (self.options.amp1, self.options.phase1),
                (self.options.amp2, self.options.phase2),
                (self.options.amp3, self.options.phase3),
                (self.options.amp4, self.options.phase4),
                (self.options.amp5, self.options.phase5),
            ]
            env_scale = compute_env_scale(self.options.pattern_func, harmonics)

            sample_by_idx = {i: s for i, s in enumerate(unique_samples)}
            wave_pts = []
            ox, oy = center
            for step_idx, (th, u_idx) in enumerate(angle_index_map):
                s = sample_by_idx.get(u_idx)
                if s is None:
                    continue
                # Angolo relativo alla semiretta iniziale ruotata
                rel_th = th - start_angle_rad
                u = (freq / turns) * rel_th
                val = eval_pattern_value(self.options.pattern_func, u, harmonics, env_scale)
                r = s["r_mid"] + (amp_scale * s["half_w"] * val)
                wave_pts.append((ox + s["ux"] * r, oy + s["uy"] * r))

            if len(wave_pts) < 3:
                inkex.errormsg("Impossibile costruire il tracciato.")
                return

            d_parts = [f"M {wave_pts[0][0]:.4f},{wave_pts[0][1]:.4f}"]
            for x, y in wave_pts[1:]:
                d_parts.append(f"L {x:.4f},{y:.4f}")
            d_parts.append("Z")

            stroke_hex, stroke_opacity = color_to_css_and_opacity(self.options.stroke_color)
            style = {
                "fill": "none",
                "stroke": stroke_hex,
                "stroke-width": f"{self.options.stroke_width:.2f}",
                "stroke-linejoin": "round",
            }
            if stroke_opacity < 1.0:
                style["stroke-opacity"] = f"{stroke_opacity:.4f}"

            new_path = PathElement()
            new_path.path = Path(" ".join(d_parts))
            new_path.style = style

            layer = self.svg.get_current_layer()
            layer.add(new_path)


if __name__ == "__main__":
    GuillocheTestPolar().run()
