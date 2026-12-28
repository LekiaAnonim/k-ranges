"""Scenes 13-15: step 9 (the verified ranges as shadows of the checked points), step 9.2 (the widening of an allowed
limit that holds an end) and the summary.

Every number on the screen comes from video/data/video_data.npz (prepare_data.py). The narration sits in the voice
blocks: the voice starts with the block, and the scene waits for it at the end.
"""
import numpy as np
from manim import *

from video.common import *


def short_name(key, kind, anchor):
    """Return a short plain label of a parameter: its kind, reaction and anchor temperature."""
    reaction = key.replace(" <=> ", " → ")
    if kind.startswith("ln k0(") and "/" in kind:
        return f"{kind}  {reaction}"
    return f"{kind}  {reaction}, {anchor:.0f} K"


# Spoken forms of the parameter kinds and reactions that the narration names.
SPOKEN_KINDS = {"F_cent": "the fall-off parameter F cent", "ln k0(Ar)": "the low pressure rate in argon"}
SPOKEN_REACTIONS = {"H + O2 <=> HO2": "H plus O 2 giving H O 2", "H2O2 <=> OH + OH": "H 2 O 2 giving two O H"}


class S13Verified(Scene):
    def construct(self):
        top = tracker("9")
        self.add(top)
        title = question("Which ranges are backed by points that are simulated again?")
        points = DATA["verified_points"]
        n_points, n_group = len(points), int(DATA["group"].sum())
        counts = DATA["verified_counts"]
        a, b = 2, 6
        lo, hi = points[:, [a, b]].min(axis=0), points[:, [a, b]].max(axis=0)
        pad = 0.15 * (hi - lo)
        x0, x1, y0, y1 = lo[0] - pad[0], hi[0] + pad[0], lo[1] - pad[1], hi[1] + pad[1]
        plane = Axes(x_range=[x0, x1, 0.1], y_range=[y0, y1, 0.02], x_length=5.6, y_length=3.6,
                     axis_config={"color": INK, "stroke_width": 3, "include_ticks": False}, tips=False)
        plane.move_to(LEFT * 3.2 + DOWN * 0.2)
        x_title = Text("ln k  H + HO2 → 2 OH, 1000 K", font_size=18).next_to(plane, DOWN, buff=0.5)
        y_title = Text("ln k0(Ar)  H + O2 (+M), 1000 K", font_size=18).next_to(plane, UP, buff=0.1, aligned_edge=LEFT)
        dots = VGroup(*[Dot(plane.c2p(p[a], p[b]), radius=0.06, color=KEEP if k else PICK) for k, p in enumerate(points)])
        with voice(self, f"Step nine. Which ranges can we trust? Here are the {n_points} checked points, in two of the "
                         f"numbers. The gold point is the start point, and the green points are the corners."):
            self.play(FadeIn(title))
            self.play(Create(plane), FadeIn(x_title, y_title))
            self.play(LaggedStart(*[FadeIn(d, scale=1.5) for d in dots], lag_ratio=0.04), run_time=2)
        check = VGroup(
            Text(f"{n_points} points: the start point and the 36 corners", font_size=20),
            Text(f"{n_points} × {n_group} = {n_points * n_group:,} direct simulations", font_size=20),
            Text(f"{int(counts.sum())} of {n_points} fit the whole group and keep every law", font_size=20, color=KEEP,
                 weight="BOLD"),
            Text("Then the laws are checked at every 1 K: no break.", font_size=20),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.12).move_to(RIGHT * 3.6 + UP * 1.1)
        n_ok = int(counts.sum())
        verdict = "All" if n_ok == n_points else f"{n_ok} of"
        with voice(self, f"Each point is simulated again against all {n_group} group measurements. That is "
                         f"{n_points * n_group:,} direct simulations. {verdict} {n_points} points fit the whole group "
                         f"and keep every law. Then we check the laws again, at every kelvin, and nothing breaks."):
            self.play(LaggedStart(*[FadeIn(c) for c in check], lag_ratio=0.5), run_time=3)

        # the shadow of the points on each axis
        shadow_x = VGroup(*[Dot(plane.c2p(p[a], y0), radius=0.05, color=KEEP) for p in points])
        shadow_y = VGroup(*[Dot(plane.c2p(x0, p[b]), radius=0.05, color=KEEP) for p in points])
        guides = VGroup(*[DashedLine(d.get_center(), s.get_center(), color=FLOW, stroke_width=1, stroke_opacity=0.5)
                          for d, s in zip(dots, shadow_x)])
        seg_x = Line(plane.c2p(points[:, a].min(), y0), plane.c2p(points[:, a].max(), y0), color=KEEP, stroke_width=12)
        seg_y = Line(plane.c2p(x0, points[:, b].min()), plane.c2p(x0, points[:, b].max()), color=KEEP, stroke_width=12)
        with voice(self, "Now drop each point onto the x axis. The shadow of the points, from the lowest to the "
                         "highest, is the verified range of that number. Then do the same on the y axis."):
            self.play(Create(guides), TransformFromCopy(dots, shadow_x), run_time=2)
            self.play(FadeIn(seg_x), FadeOut(guides))
            self.play(TransformFromCopy(dots, shadow_y), FadeIn(seg_y), run_time=1.5)
        card = word_card("verified range", "The shadow of the checked points on one axis.\n"
                                           "Every value in it belongs to a point that fits.\n"
                                           "It is an inner bound: the true range can be wider.", 18)
        card.next_to(check, DOWN, buff=0.35)
        with voice(self, "Every value in a verified range belongs to a checked point that fits. It is an inner bound. "
                         "The true range can be wider, because the walks do not prove that no point beyond them fits."):
            self.play(FadeIn(card))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # the 18 verified ranges inside their allowed ranges
        title = question("The 18 verified ranges of Burke H2, inside their allowed ranges")
        low, high = DATA["low_active"], DATA["high_active"]
        v_low, v_high = DATA["ver_low"], DATA["ver_high"]
        published = DATA["published_active"]
        limit = DATA["ver_limit"]
        rows = VGroup()
        x_left, x_len = -0.6, 6.6
        for k in range(len(low)):
            y = 2.05 - k * 0.27
            span = high[k] - low[k]

            def x(v):
                return x_left + x_len * (v - low[k]) / span
            label = Text(short_name(DATA["ver_key"][k], DATA["ver_kind"][k], DATA["ver_anchor"][k]), font_size=14)
            label.move_to([x_left - 0.2, y, 0], aligned_edge=RIGHT)
            allowed = Line([x(low[k]), y, 0], [x(high[k]), y, 0], color=INK, stroke_width=8, stroke_opacity=0.18)
            verified = Line([x(v_low[k]), y, 0], [x(v_high[k]) + 1e-3, y, 0], color=KEEP, stroke_width=10)
            pub = Line([x(published[k]), y - 0.1, 0], [x(published[k]), y + 0.1, 0], color=BURKE, stroke_width=3)
            row = VGroup(label, allowed, verified, pub)
            if limit[k] != "none":
                end = v_low[k] if limit[k] == "low" else v_high[k]
                row.add(Dot([x(end), y, 0], radius=0.07, color=FORBID))
            rows.add(row)
        with voice(self, "Here are all 18 verified ranges of Burke, in green, inside their allowed ranges, in grey. "
                         "The blue ticks are the published values."):
            self.play(FadeIn(title))
            self.play(LaggedStart(*[FadeIn(r[0:2]) for r in rows], lag_ratio=0.05), run_time=2)
            self.play(LaggedStart(*[FadeIn(r[2:]) for r in rows], lag_ratio=0.05), run_time=2.5)
        n_limit = int(np.sum(limit != "none"))
        legend = VGroup(
            VGroup(Line(ORIGIN, RIGHT * 0.4, color=INK, stroke_width=8, stroke_opacity=0.18),
                   Text("allowed range (step 4), full width", font_size=16)).arrange(RIGHT, buff=0.1),
            VGroup(Line(ORIGIN, RIGHT * 0.4, color=KEEP, stroke_width=10), Text("verified range", font_size=16)).arrange(RIGHT, buff=0.1),
            VGroup(Line(ORIGIN, UP * 0.2, color=BURKE, stroke_width=3), Text("published value", font_size=16)).arrange(RIGHT, buff=0.1),
            VGroup(Dot(color=FORBID), Text(f"{n_limit} of 36 ends sit on their allowed limit", font_size=16)).arrange(RIGHT, buff=0.1),
        ).arrange(RIGHT, buff=0.4).to_edge(DOWN, buff=0.25)
        with voice(self, f"Most verified ranges are a small part of their allowed range. {n_limit} of the 36 ends sit "
                         f"on an allowed limit, marked in red. At such an end, the box may stop the walk, and not the "
                         f"data."):
            self.play(FadeIn(legend))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S14Widening(Scene):
    def construct(self):
        top = tracker("9.2")
        self.add(top)
        title = question("An end on its allowed limit: does the box hold it, or the data?")
        rules = actions(["Widen a side when its verified end sits on the limit (not a network side).",
                         "First step: ln 2 for ln k, 0.1 for F_cent. If the end follows again, double the step.",
                         "Walk again from the farthest point; stop when the end stays inside.",
                         "Cap: ln 10 beyond the step-4 limit; F_cent stays in [0.05, 1]."], size=19)
        rules.next_to(title, DOWN, buff=0.3)
        with voice(self, "Step 9.2. When an end sits on its allowed limit, does the box hold it, or the data? We test "
                         "this by widening the limit. We widen a side only when its end sits on it, and never a side "
                         "that the rate network sets. The first step is a factor of two in k, or 0.1 for F cent. If the "
                         "end follows the limit again, we double the step, up to a factor of ten. Then we walk again "
                         "from the farthest point."):
            self.play(FadeIn(title))
            self.play(FadeIn(rules))
        widen, after, allowed = DATA["widen"], DATA["widen_after"], DATA["widen_allowed"]
        panels = VGroup()
        for k in range(len(widen)):
            row, key, kind, side, end, old, new = widen[k]
            old, new, end = float(old), float(new), float(end)
            step4_low, step4_high = allowed[k, 0], allowed[k, 1]
            span_low = step4_low
            span_high = new + 0.15 * (new - step4_low)
            y = -0.8 - k * 1.55
            x_left, x_len = -5.6, 9.0

            def x(v, a=span_low, b=span_high):
                return x_left + x_len * (v - a) / (b - a)
            name = Text(f"{kind}  {key.replace(' <=> ', ' → ')}  (row {row})", font_size=20, weight="BOLD")
            name.move_to([x_left, y + 0.5, 0], aligned_edge=LEFT)
            bar = Line([x(step4_low), y, 0], [x(old), y, 0], color=INK, stroke_width=10, stroke_opacity=0.18)
            wall = Line([x(old), y - 0.3, 0], [x(old), y + 0.3, 0], color=FORBID, stroke_width=8)
            wall_label = Text(f"limit {old:.4g}", font_size=16, color=FORBID).next_to(wall, DOWN, buff=0.06)
            verified = Line([x(after[k, 0]), y, 0], [x(end), y, 0], color=KEEP, stroke_width=12)
            panels.add(VGroup(name, bar, wall, wall_label, verified))
            what = f"{SPOKEN_KINDS.get(kind, kind)} of {SPOKEN_REACTIONS.get(key, key)}"
            with voice(self, f"Row {row} is {what}. Its verified end sits on the allowed limit, at {old:.3g}."):
                self.play(FadeIn(name), FadeIn(bar), Create(wall), FadeIn(wall_label), Create(verified))
            new_wall = Line([x(new), y - 0.3, 0], [x(new), y + 0.3, 0], color=FORBID, stroke_width=8)
            new_label = Text(f"widened to {new:.4g}", font_size=16, color=FORBID).next_to(new_wall, DOWN, buff=0.06)
            new_bar = Line([x(step4_low), y, 0], [x(new), y, 0], color=INK, stroke_width=10, stroke_opacity=0.18)
            with voice(self, f"We widen the limit to {new:.3g}, and walk again."):
                self.play(Transform(wall, new_wall), Transform(wall_label, new_label), Transform(bar, new_bar),
                          run_time=1.5)
            grown = Line(verified.get_start(), [x(after[k, 1]), y, 0], color=KEEP, stroke_width=12)
            stop = Text(f"the end stops inside at {after[k, 1]:.4g}: the data hold it now", font_size=18, color=KEEP)
            stop.next_to([x(new) - 0.9, y - 0.35, 0], LEFT, buff=0)
            inside = after[k, 1] < new
            with voice(self, f"The end grows to {after[k, 1]:.3g}" + (", inside the new limit. Now the data hold it, "
                                                                     "not the box." if inside else ".")):
                self.play(Transform(verified, grown), run_time=2)
                self.play(FadeIn(stop))
            panels[-1].add(stop)
        caveat = Text("Laptop test with law A4: one round per walk, at most two widenings. "
                      "It shows the method; it is not a result.", font_size=18, color=INK2).to_edge(DOWN, buff=0.2)
        with voice(self, "This is a laptop test with law A 4: one round per walk, and at most two widenings. It shows "
                         "the method. It is not a result."):
            self.play(FadeIn(caveat))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S15Summary(Scene):
    def construct(self):
        top = tracker(None)
        self.add(top)
        title = question("From 786 measured delays to 18 verified ranges (Burke H2)")
        n_left = len(DATA["left_T"])
        n_meas = len(DATA["meas_T"])
        n_fit = int(np.sum(np.abs(DATA["fit_miss_u"]) <= 1))
        n_active = int(DATA["sens_active"].sum())
        n_group = int(DATA["group"].sum())
        n_walk_sims = int(DATA["corner_simulations"].sum())
        n_ok = int(DATA["verified_counts"].sum())
        n_widened = len(DATA["widen"])
        n_inside = int(np.sum(DATA["widen_after"][:, 1] < DATA["widen"][:, 6].astype(float)))
        stages = [
            ("1", f"{n_meas + n_left} shock-tube delays; {n_left} left out", f"{n_meas} measurements"),
            ("4", f"{len(DATA['par_low'])} numbers, allowed box, {int(DATA['law_rows'][0]):,} law rows on the 18 active ones",
             "the parameter space"),
            ("6", "simulate all at the published point", f"{n_fit} of {n_meas} fit"),
            ("7", "sensitivities: 120,900 simulations", f"{n_active} active numbers"),
            ("8.1", "MILP rounds in a shrinking trust square", f"group of {n_group}"),
            ("8.2", f"36 walks, {n_walk_sims:,} simulations", "36 corners"),
            ("9", f"{len(DATA['verified_points'])} points simulated again", f"{n_ok} of {len(DATA['verified_points'])} fit; 18 verified ranges"),
            ("9.2", "laptop test: widen held limits", f"{n_widened} widened, {n_inside} ends inside"),
        ]
        rows = VGroup()
        for k, (step, what, result) in enumerate(stages):
            width = 12.6 - 0.35 * k
            box = RoundedRectangle(width=width, height=0.52, corner_radius=0.08, stroke_width=0,
                                   fill_color=PANEL if k < len(stages) - 1 else KEEP, fill_opacity=1)
            chip = Text(step, font_size=18, weight="BOLD", color=PICK if k < len(stages) - 1 else WHITE)
            text = Text(what, font_size=18, color=INK if k < len(stages) - 1 else WHITE)
            res = Text(result, font_size=18, weight="BOLD", color=KEEP if k < len(stages) - 1 else WHITE)
            chip.move_to(box.get_left() + RIGHT * 0.45)
            text.next_to(chip, RIGHT, buff=0.3)
            res.move_to(box.get_right() + LEFT * 0.2, aligned_edge=RIGHT)
            rows.add(VGroup(box, chip, text, res))
        rows.arrange(DOWN, buff=0.1).next_to(title, DOWN, buff=0.3)
        n_points = len(DATA["verified_points"])
        checked = "All" if n_ok == n_points else f"{n_ok} of"
        with voice(self, f"To sum up. From {n_meas + n_left} measured delays we keep {n_meas}. The parameter space has "
                         f"{len(DATA['par_low'])} numbers, with {int(DATA['law_rows'][0]):,} law rows on the 18 active "
                         f"ones. At the published point, Burke fits {n_fit}. The sensitivities leave {n_active} active "
                         f"numbers. The group search finds {n_group} measurements that one lawful point fits. 36 walks, "
                         f"with about {n_walk_sims / 1e6:.0f} million simulations, find the corners. {checked} "
                         f"{n_points} checked points fit again, and give the 18 verified ranges. In the laptop test of "
                         f"the widening, {n_widened} limits moved, and {n_inside} ends stopped inside."):
            self.play(FadeIn(title))
            self.play(LaggedStart(*[FadeIn(r, shift=DOWN * 0.15) for r in rows], lag_ratio=0.5), run_time=6)
        end = Text("Every value in a verified range belongs to a checked point that fits the whole group "
                   "and keeps every law.", font_size=20).to_edge(DOWN, buff=0.3)
        with voice(self, "Every value in a verified range belongs to a checked point that fits the whole group, and "
                         "keeps every law."):
            self.play(FadeIn(end))
        self.wait(2)
        self.play(*[FadeOut(m) for m in self.mobjects])
