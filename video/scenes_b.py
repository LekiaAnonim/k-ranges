"""Scenes 3-4: step 4, the parameters of a rate constant, the allowed box, the laws as flat cuts and the base point.

The narration sits in the voice blocks: the voice starts with the block, and the scene waits for it at the end."""
import numpy as np
from manim import *

from video.common import *

ANCHORS = np.array([1000.0, 1437.25, 2554.0])


def offset(delta, temperatures):
    """Return the Arrhenius-form change dα + dn ln T − dε/T through the anchor changes delta
    (parameter_space.arrhenius_offset): B = [1, ln T_a, −1000/T_a], [dα, dn, dε/1000] = B^-1 delta."""
    basis = np.column_stack([np.ones(3), np.log(ANCHORS), -1000.0 / ANCHORS])
    a, n, e = np.linalg.solve(basis, delta)
    t = np.asarray(temperatures, dtype=float)
    return a + n * np.log(t) - e * 1000.0 / t, (a, n, e * 1000.0)


class S03Parameters(Scene):
    def construct(self):
        top = tracker("4")
        self.add(top)
        title = question("What numbers may move, and how does one number change a rate?")
        axes = Axes(x_range=[0.36, 1.06, 0.1], y_range=[24.0, 29.6, 1], x_length=6.6, y_length=2.3,
                    axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False).move_to(LEFT * 3.0 + UP * 1.0)
        change = Axes(x_range=[0.36, 1.06, 0.1], y_range=[-0.1, 0.5, 0.1], x_length=6.6, y_length=2.0,
                      axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False).move_to(LEFT * 3.0 + DOWN * 2.0)
        x_labels = VGroup(*[Text(f"{v:.1f}", font_size=18).next_to(change.c2p(v, -0.1), DOWN, buff=0.08)
                            for v in (0.4, 0.6, 0.8, 1.0)])
        y_labels = VGroup(*[Text(f"{v:.0f}", font_size=18).next_to(axes.c2p(0.36, v), LEFT, buff=0.08)
                            for v in (25, 27, 29)])
        c_labels = VGroup(*[Text(f"{v:+.1f}" if v else "0", font_size=18).next_to(change.c2p(0.36, v), LEFT, buff=0.08)
                            for v in (0.0, 0.2, 0.4)])
        x_title = Text("1000 / T  (1/K)", font_size=20).next_to(change, DOWN, buff=0.35)
        y_title = Text("ln k   H + O2 → O + OH   (Burke H2, cm3 mol-1 s-1)", font_size=20).next_to(axes, UP, buff=0.1,
                                                                                                  aligned_edge=LEFT)
        c_title = Text("ln k − ln k_pub", font_size=20, color=PICK)
        c_title.move_to(change.c2p(0.38, 0.44), aligned_edge=LEFT)
        zero = DashedLine(change.c2p(0.36, 0), change.c2p(1.06, 0), color=FLOW, stroke_width=2)
        t = DATA["arr_T"]
        ln_k = DATA["arr_lnk"]
        tracker_s = ValueTracker(0.0)
        shift = DATA["arr_start_values"] - DATA["arr_anchor_values"]

        def curve_points(s):
            values = ln_k + offset(s * shift, t)[0]
            return [axes.c2p(1000 / ti, vi) for ti, vi in zip(t, values)]

        published = VMobject(color=BURKE, stroke_width=5).set_points_smoothly(curve_points(0))
        moving = always_redraw(lambda: VMobject(color=PICK, stroke_width=5).set_points_smoothly(
            curve_points(tracker_s.get_value())))
        moving_change = always_redraw(lambda: VMobject(color=PICK, stroke_width=5).set_points_smoothly(
            [change.c2p(1000 / ti, vi) for ti, vi in zip(t, offset(tracker_s.get_value() * shift, t)[0])]))
        change_dots = always_redraw(lambda: VGroup(*[
            Dot(change.c2p(1000 / ta, tracker_s.get_value() * d), radius=0.08, color=PICK)
            for ta, d in zip(ANCHORS, shift)]))
        with voice(self, "Step four. What numbers may move, and how does one number change a rate? The top panel "
                         "shows the log of the rate constant of H plus O 2 going to O plus O H, from Burke, against one "
                         "thousand over the temperature. The blue line is the published rate."):
            self.play(FadeIn(title))
            self.play(Create(axes), Create(change), FadeIn(x_labels, y_labels, c_labels, x_title, y_title, c_title,
                                                           zero))
            self.play(Create(published), run_time=1.5)
        # the anchors and their allowed ranges
        ranges = VGroup()
        for ta, lo, hi in zip(ANCHORS, DATA["arr_low"], DATA["arr_high"]):
            ranges.add(Line(axes.c2p(1000 / ta, lo), axes.c2p(1000 / ta, hi), color=INK, stroke_width=9,
                            stroke_opacity=0.25))
        dots = always_redraw(lambda: VGroup(*[
            Dot(axes.c2p(1000 / ta, v + tracker_s.get_value() * d), radius=0.08, color=PICK)
            for ta, v, d in zip(ANCHORS, DATA["arr_anchor_values"], shift)]))
        anchor_labels = VGroup(*[Text(f"{ta:.0f} K", font_size=18, color=INK2).next_to(axes.c2p(1000 / ta, 24.0), DOWN,
                                                                                         buff=0.12)
                                 for ta in ANCHORS])
        guides = VGroup(*[DashedLine(axes.c2p(1000 / ta, 29.6), change.c2p(1000 / ta, -0.1), color=FLOW,
                                     stroke_width=1.5) for ta in ANCHORS])
        card = word_card("anchor", "A parameter p_a is ln k at one of three\ntemperatures: 1000, 1437 and 2554 K.",
                         20).move_to(RIGHT * 3.6 + UP * 1.7)
        with voice(self, "We do not move the three Arrhenius constants directly, because they are strongly "
                         "correlated. Instead, each parameter is the log of k at one anchor temperature: 1000, 1437 "
                         "and 2554 kelvin. The grey bars show the allowed range at each anchor."):
            self.play(FadeIn(ranges), FadeIn(dots), FadeIn(anchor_labels), FadeIn(guides), FadeIn(card))
        eq = MathTex(r"\ln k(T) = \ln k_\mathrm{pub}(T) + \Delta\alpha + \Delta n\,\ln T - \frac{\Delta\varepsilon}{T}",
                     font_size=30).move_to(RIGHT * 3.6 + UP * 0.35)
        eq2 = MathTex(r"\begin{bmatrix}\Delta\alpha\\ \Delta n\\ \Delta\varepsilon\end{bmatrix} = B^{-1}"
                      r"\begin{bmatrix}p_{1000}-p^\mathrm{pub}_{1000}\\ p_{1437}-p^\mathrm{pub}_{1437}\\ "
                      r"p_{2554}-p^\mathrm{pub}_{2554}\end{bmatrix},\quad B_a = \left[1,\ \ln T_a,\ -\tfrac{1}{T_a}\right]",
                      font_size=24).next_to(eq, DOWN, buff=0.25)
        with voice(self, "A change at the anchors becomes a change of the whole curve. We add an Arrhenius form to the "
                         "published curve: delta alpha, plus delta n times log T, minus delta epsilon over T. The three "
                         "changes at the anchors fix these three constants, through a three by three matrix, B."):
            self.play(Write(eq), run_time=1.5)
            self.play(FadeIn(eq2))
        self.add(moving, moving_change, change_dots)
        _, (a, n, e) = offset(shift, t)
        moved = Text(f"Start point of the walks:\n+{shift[0]:.3f} at 1000 K, +{shift[1]:.3f} at 1437 K, 0 at 2554 K\n"
                     f"→ Δα = {a:+.2f}, Δn = {n:+.3f}, Δε = {e:+.0f} K", font_size=19, color=PICK,
                     line_spacing=1).next_to(eq2, DOWN, buff=0.3)
        with voice(self, f"Here the curve moves to the start point of the walks, which step eight finds. It goes up by "
                         f"{shift[0]:.2f} at 1000 kelvin and by {shift[1]:.2f} at 1437 kelvin, with no change at 2554 "
                         f"kelvin. The lower panel shows the change alone. It is a smooth curve through the three "
                         f"gold anchor points."):
            self.play(tracker_s.animate.set_value(1.0), FadeIn(moved), run_time=3)
            self.play(tracker_s.animate.set_value(0.0), run_time=1.5)
            self.play(tracker_s.animate.set_value(1.0), run_time=1.5)
        note = Text("The change is linear in p.\nThe published shape stays;\nan Arrhenius form is added.",
                    font_size=20, line_spacing=1).next_to(moved, DOWN, buff=0.3)
        with voice(self, "The change is linear in the parameters. The published shape stays, and only a smooth "
                         "Arrhenius correction is added. This linearity matters later: it makes every law of physics a "
                         "flat cut of the parameter space."):
            self.play(FadeIn(note))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # all the parameters: one point of a 93-dimensional box
        title = question("One point p: 93 numbers for Burke H2. The allowed box: 93 intervals.")
        low, high = DATA["par_low"], DATA["par_high"]
        values = {"Burke H2": DATA["par_burke"], "Glarborg 2018": DATA["par_glarborg"], "GRI-Mech 3.0": DATA["par_gri"]}
        colours = {"Burke H2": BURKE, "Glarborg 2018": GLARBORG_FILL, "GRI-Mech 3.0": GRI}
        rows = VGroup()
        n = len(low)
        per_column = 32
        for i in range(n):
            col, r = divmod(i, per_column)
            x0 = -6.4 + col * 4.4
            y = 2.05 - r * 0.1
            bar = Line([x0, y, 0], [x0 + 3.6, y, 0], color=INK, stroke_width=5, stroke_opacity=0.2)
            ticks = VGroup()
            for name, v in values.items():
                if np.isfinite(v[i]) and high[i] > low[i]:
                    f = (v[i] - low[i]) / (high[i] - low[i])
                    ticks.add(Line([x0 + 3.6 * f, y - 0.05, 0], [x0 + 3.6 * f, y + 0.05, 0], color=colours[name],
                                   stroke_width=3))
            rows.add(VGroup(bar, ticks))
        with voice(self, f"Burke H 2 has {n} such numbers: anchors of rate constants, the low pressure rates and "
                         f"their bath gas factors, and the fall-off parameters. One point of the parameter space is a "
                         f"choice of all {n}. Each thin bar is the allowed range of one number."):
            self.play(FadeIn(title))
            self.play(LaggedStart(*[FadeIn(r) for r in rows], lag_ratio=0.02), run_time=3)
        legend = VGroup(*[VGroup(Line(ORIGIN, UP * 0.25, color=c, stroke_width=4), Text(k, font_size=18))
                          .arrange(RIGHT, buff=0.1) for k, c in colours.items()]).arrange(RIGHT, buff=0.5)
        legend.to_edge(DOWN, buff=0.15)
        words = actions(["Each bar is one allowed range, from low (left) to high (right).",
                         "Our rule: published values ÷ 2 to × 2; Nagy 2015 or the rate network where they exist.",
                         "Each tick is the published value of one mechanism."], size=20).to_edge(DOWN, buff=0.55)
        with voice(self, "By our rule, a published rate may change by a factor of two down or up. Where the rate "
                         "evaluation of Nagy 2015 or the rate network gives a range, we use that range instead. The "
                         "small ticks show the published value of each mechanism. The mechanisms often sit at "
                         "different places in the same range."):
            self.play(FadeIn(legend))
            self.play(FadeIn(words))
        self.play(*[FadeOut(m) for m in self.mobjects])


class S04Laws(Scene):
    def construct(self):
        top = tracker("4")
        self.add(top)
        title = question("Which values does physics forbid?  The collision limit")
        axes = Axes(x_range=[0.33, 1.25, 0.1], y_range=[27, 38, 1], x_length=7.0, y_length=4.4,
                    axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.06}, tips=False).move_to(LEFT * 3.0 + DOWN * 0.5)
        x_labels = VGroup(*[Text(f"{v:.1f}", font_size=20).next_to(axes.c2p(v, 27), DOWN, buff=0.1)
                            for v in (0.4, 0.6, 0.8, 1.0, 1.2)])
        y_labels = VGroup(*[Text(f"{v}", font_size=20).next_to(axes.c2p(0.33, v), LEFT, buff=0.1)
                            for v in (28, 30, 32, 34, 36, 38)])
        x_title = Text("1000 / T  (1/K)", font_size=22).next_to(axes, DOWN, buff=0.45)
        y_title = Text("ln k   OH + H2O2 → H2O + HO2", font_size=22).next_to(axes, UP, buff=0.12, aligned_edge=LEFT)
        with voice(self, "Which values does physics forbid? Take the reaction of O H with H 2 O 2, which gives water "
                         "and H O 2."):
            self.play(FadeIn(title))
            self.play(Create(axes), FadeIn(x_labels, y_labels, x_title, y_title))
        t = DATA["coll_T"]

        def line_of(values, colour, dash=False):
            curve = VMobject(color=colour, stroke_width=5).set_points_smoothly(
                [axes.c2p(1000 / ti, np.log(v)) for ti, v in zip(t, values)])
            return DashedVMobject(curve, num_dashes=40) if dash else curve

        z = line_of(DATA["coll_z"], FORBID, dash=True)
        gri = line_of(DATA["coll_gri"], GRI)
        burke = line_of(DATA["coll_burke"], BURKE)
        labels = VGroup(Text("Z_LJ: every collision reacts", font_size=20, color=FORBID),
                        Text("GRI-Mech 3.0", font_size=20, color=GRI, weight="BOLD"),
                        Text("Burke H2", font_size=20, color=BURKE, weight="BOLD"))
        labels[0].next_to(axes.c2p(1000 / 900, np.log(DATA["coll_z"][10])), UP, buff=0.22)
        labels[1].move_to(axes.c2p(0.47, 36.7), aligned_edge=LEFT)
        labels[2].next_to(axes.c2p(0.5, np.log(DATA["coll_burke"][np.argmin(abs(t - 2000))])), DOWN, buff=0.15)
        eq = MathTex(r"\ln k(T) \le \ln Z_\mathrm{LJ}(T)", font_size=38).move_to(RIGHT * 3.7 + UP * 1.4)
        eq2 = MathTex(r"Z_\mathrm{LJ} = N_A\,\pi\sigma_{AB}^2\sqrt{\tfrac{8k_BT}{\pi\mu}}\;\Omega^{(2,2)*}",
                      font_size=30).next_to(eq, DOWN, buff=0.3)
        with voice(self, "The red dashed line is the collision rate from Lennard-Jones theory. It is the rate constant "
                         "you would get if every collision reacted. No rate constant can be larger. So the law is: the "
                         "log of k is at most the log of the collision rate, at every temperature. The collision rate "
                         "comes from the collision diameter, the reduced mass, and the collision integral."):
            self.play(Create(z), FadeIn(labels[0]), run_time=1.5)
            self.play(Write(eq), FadeIn(eq2))
        with voice(self, "Burke's rate stays well below the limit. G R I Mech 3.0 rises steeply at high temperature."):
            self.play(Create(burke), FadeIn(labels[2]), run_time=1.5)
            self.play(Create(gri), FadeIn(labels[1]), run_time=1.5)
        cross = 1675.6
        mark = Dot(axes.c2p(1000 / cross, np.interp(cross, t, np.log(DATA["coll_z"]))), radius=0.1, color=FORBID)
        text = Text("GRI-Mech 3.0 is above the limit\nfrom 1676 K: more reactions\nthan collisions", font_size=20,
                    color=FORBID, line_spacing=1).next_to(eq2, DOWN, buff=0.5)
        with voice(self, "Above 1676 kelvin it crosses the limit. There it predicts more reactions than collisions, "
                         "which cannot happen."):
            self.play(FadeIn(mark, scale=2), FadeIn(text))
        laws = actions(["A1  detailed balance: k_rev = k / Kc", "A2  collision limit: k ≤ Z_LJ",
                        "A3  exponent floor: d ln k / d ln T ≥ −1", "A4  strong-collision limit of k0 (runs with A4)"],
                       size=18, width=5.4).next_to(text, DOWN, buff=0.4)
        with voice(self, "The method uses four laws. A 1 is detailed balance: a reverse rate is the forward rate "
                         "divided by the equilibrium constant. A 2 is this collision limit. A 3 is a floor on the "
                         "temperature exponent of every rate. A 4 is the strong-collision limit of a low pressure "
                         "rate; only the runs with law A 4 use it."):
            self.play(FadeIn(laws))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # each law at each temperature is one flat cut of the box
        title = question("Why is each law a flat cut of the parameter space?")
        eq = MathTex(r"\ln k(T) = \ln k_\mathrm{pub}(T) + w(T)\cdot(p - p^\mathrm{pub})", font_size=32)
        eq2 = MathTex(r"\Rightarrow\quad \text{law at } T:\ \ g(T)\cdot p \le h(T)", font_size=32)
        VGroup(eq, eq2).arrange(RIGHT, buff=0.4).next_to(title, DOWN, buff=0.25)
        with voice(self, "Why is each law a flat cut of the parameter space? The log of k at any temperature is linear "
                         "in the parameters. So a law at one temperature is one linear inequality: g of T times p is "
                         "at most h of T."):
            self.play(FadeIn(title))
            self.play(Write(eq), Write(eq2), run_time=2)
        lo, hi = DATA["low_active"], DATA["high_active"]
        x0, x1, y0, y1 = lo[2], hi[2], lo[3], hi[3]
        plane = Axes(x_range=[x0, x1, 0.5], y_range=[y0, y1, 0.5], x_length=5.4, y_length=3.9,
                     axis_config={"color": INK, "stroke_width": 3, "include_ticks": False}, tips=False)
        plane.move_to(LEFT * 2.6 + DOWN * 0.95)
        frame = Rectangle(width=5.4, height=3.9, color=INK, stroke_width=3).move_to(plane.c2p((x0 + x1) / 2, (y0 + y1) / 2))
        x_title = Text("ln k  H + HO2 → 2 OH  at 1000 K", font_size=20).next_to(frame, DOWN, buff=0.15)
        y_title = Text("ln k\nat 1437 K", font_size=20, line_spacing=1).next_to(frame, LEFT, buff=0.12)
        box_label = Text("allowed box", font_size=20, color=INK2).next_to(frame, UP, buff=0.08, aligned_edge=RIGHT)
        with voice(self, "Here are two parameters: the rate of H plus H O 2 going to two O H, at 1000 and at 1437 "
                         "kelvin. The square is their allowed box."):
            self.play(Create(frame), FadeIn(x_title, y_title, box_label))
        G, h, T, L = DATA["fan_G"], DATA["fan_h"], DATA["fan_T"], DATA["fan_law"]
        cuts = []
        for i in np.argsort(T):
            seg = clip_line(G[i, 0], G[i, 1], h[i], x0, x1, y0, y1)
            if seg:
                cuts.append((T[i], i, Line(plane.c2p(*seg[0]), plane.c2p(*seg[1]), color=FORBID, stroke_width=1.6,
                                           stroke_opacity=0.7)))
        temperature = ValueTracker(1000)
        t_label = always_redraw(lambda: Text(f"T = {temperature.get_value():.0f} K", font_size=24, color=FORBID,
                                             weight="BOLD").next_to(frame, RIGHT, buff=0.4).shift(UP * 1.6))
        self.add(t_label)
        with voice(self, "Now we sweep the temperature from 1000 to 3064 kelvin. At every ten kelvin, the exponent "
                         "floor, law A 3, adds one red line. Each line removes the part of the box on its far side."):
            self.play(LaggedStart(*[Create(c[2]) for c in cuts], lag_ratio=0.03),
                      temperature.animate.set_value(3064), run_time=6, rate_func=linear)
        polygon = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        for i in range(len(G)):
            polygon = clip_polygon(polygon, G[i, 0], G[i, 1], h[i])
        region = Polygon(*[plane.c2p(*v) for v in polygon], color=KEEP, fill_color=KEEP, fill_opacity=0.45,
                         stroke_width=3)
        pub = DATA["published_active"]
        start = DATA["start"]
        p_dot = Dot(plane.c2p(pub[2], pub[3]), radius=0.09, color=BURKE)
        s_dot = Dot(plane.c2p(start[2], start[3]), radius=0.09, color=PICK)
        side = VGroup(
            Text(f"{len(cuts)} law lines cut the box here:", font_size=22),
            Text("the exponent floor A3 at every 10 K", font_size=22, color=FORBID),
            Text("from 1000 to 3064 K.", font_size=22, color=FORBID),
            Text("What is left (green) is a thin wedge:", font_size=22, color=KEEP),
            Text("ln k(1437 K) must follow ln k(1000 K).", font_size=22, color=KEEP),
            VGroup(Dot(color=BURKE), Text("published point", font_size=20)).arrange(RIGHT, buff=0.15),
            VGroup(Dot(color=PICK), Text("start point of the walks (step 8)", font_size=20)).arrange(RIGHT, buff=0.15),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.14).next_to(frame, RIGHT, buff=0.5).shift(DOWN * 0.2)
        with voice(self, f"{len(cuts)} lines cut this box. What is left, in green, is a thin wedge. The rate at 1437 "
                         f"kelvin must follow the rate at 1000 kelvin, because the curve may not bend too fast between "
                         f"them. The published point, in blue, and the start point of the walks, in gold, are both "
                         f"inside."):
            self.play(FadeIn(region))
            self.play(FadeIn(p_dot, s_dot), FadeIn(side), run_time=1.5)
        rows = int(DATA['law_rows'][0])
        count = caption(f"Burke H2 on its 18 active parameters: {rows:,} law rows "
                        "(30 laws × 208 temperatures), G p ≤ h.", 20)
        with voice(self, f"For Burke on its 18 active parameters there are {rows:,} such rows: 30 laws at 208 "
                         f"temperatures. Together they form one system of inequalities, G p at most h."):
            self.play(FadeIn(count))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # the base point
        title = question("A published point that breaks a law moves to the nearest lawful point")
        eq = MathTex(r"p_b = \arg\min_p \sum_j \frac{|p_j - p_j^\mathrm{pub}|}{w_j}\quad \text{s.t.}\quad "
                     r"\text{low} \le p \le \text{high},\ \ G p \le h", font_size=34).next_to(title, DOWN, buff=0.5)
        with voice(self, "What if a published point breaks a law? Then we move it to the nearest lawful point. Nearest "
                         "means the smallest sum of changes, each divided by its allowed width, inside the box and "
                         "with every law kept. A linear program finds it."):
            self.play(FadeIn(title))
            self.play(Write(eq), run_time=2)
        moved = DATA["gri_moved"]
        table = VGroup(Text("GRI-Mech 3.0: 3 parameters move", font_size=26, weight="BOLD"))
        for key, kind, anchor, published, base in moved:
            table.add(Text(f"{key}, {kind} at {float(anchor):.0f} K:   {float(published):.4f}  →  {float(base):.4f}",
                           font_size=24))
        table.arrange(DOWN, aligned_edge=LEFT, buff=0.22).next_to(eq, DOWN, buff=0.6)
        drops = [float(m[3]) - float(m[4]) for m in moved]
        big = int(np.argmax(drops))
        with voice(self, f"G R I Mech 3.0 needs {len(moved)} changes. The largest is the reaction of O H with H 2 O 2 "
                         f"at {float(moved[big][2]):.0f} kelvin. There the log of k drops by {drops[big]:.1f}, down to "
                         f"the collision limit that we just saw."):
            self.play(LaggedStart(*[FadeIn(r) for r in table], lag_ratio=0.4), run_time=2.5)
        burke = Text("Burke H2 and Glarborg 2018 obey every law as published: their base point is the published point.",
                     font_size=22, color=KEEP).next_to(table, DOWN, buff=0.5)
        with voice(self, "Burke H 2 and Glarborg 2018 obey every law as published. So their base point is the "
                         "published point."):
            self.play(FadeIn(burke))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects])
