"""Scenes 10-12: step 8.2, the walks to the corners in three of the 18 dimensions, one walk round by round with its
bisection, and the thin sheet on which the group fits.

Every number on the screen comes from video/data/video_data.npz (prepare_data.py) or from
video/data/Burke_H2_prior_rows.npz (the law rows G p <= h of Burke H2). The narration sits in the voice blocks: the
voice starts with the block, and the scene waits for it at the end.
"""
import numpy as np
from manim import *

from video.common import *

CUBE = (2, 6, 13)         # ln k H + HO2 -> 2 OH at 1000 K; ln k0(Ar) H + O2 (+M) at 1000 K; ln k H + O2 -> O + OH at 1000 K
CUBE_NAMES = ("x: ln k  H + HO2 → 2 OH, 1000 K", "y: ln k0(Ar)  H + O2 (+M) → HO2, 1000 K",
              "z: ln k  H + O2 → O + OH, 1000 K")
SIZE = 5.0                # the edge of the drawn cube in scene units


def paths():
    """Return the accepted points of each of the 36 walks (start, the centres of its slope evaluations, the corner)."""
    ends = np.cumsum(DATA["path_lengths"])
    return np.split(DATA["path_points"], ends[:-1])


def trials():
    """Return the trial points and the largest |miss| / u of each trial, walk by walk."""
    ends = np.cumsum(DATA["trial_lengths"])
    return np.split(DATA["trial_points"], ends[:-1]), np.split(DATA["trial_worst"], ends[:-1])


def walk_index(k, side):
    """Return the index of the walk of parameter k to its low (side = +1) or high (side = -1) end."""
    return int(np.where((DATA["corner_parameter"] == k) & (DATA["corner_side"] == side))[0][0])


def mapper(view):
    """Return a function that maps points of the 18 parameters to scene coordinates of the cube for a view
    (low and high of each of the three cube parameters)."""
    low, high = np.array(view[0]), np.array(view[1])

    def to_scene(p):
        q = np.atleast_2d(p)[:, list(CUBE)]
        return ((q - low) / (high - low) - 0.5) * SIZE
    return to_scene


def cube_edges(colour=INK, width=2.5, opacity=1.0):
    """Return the twelve edges of the drawn cube."""
    h = SIZE / 2
    corners = [np.array([x, y, z]) for x in (-h, h) for y in (-h, h) for z in (-h, h)]
    edges = VGroup()
    for i, a in enumerate(corners):
        for b in corners[i + 1:]:
            if np.sum(np.abs(a - b) > 1e-9) == 1:
                edges.add(Line(a, b, color=colour, stroke_width=width, stroke_opacity=opacity))
    return edges


def polyline(points, colour, width=3, opacity=1.0):
    """Return a polyline through scene points."""
    line = VMobject(color=colour, stroke_width=width, stroke_opacity=opacity)
    line.set_points_as_corners([np.array(p) for p in points])
    return line


class S10Walks(ThreeDScene):
    def construct(self):
        top = tracker("8.2")
        title = question("How far can each number move while the whole group still fits?")
        self.add_fixed_in_frame_mobjects(top, title)
        low, high = DATA["low_active"], DATA["high_active"]
        full = mapper((low[list(CUBE)], high[list(CUBE)]))
        self.set_camera_orientation(phi=66 * DEGREES, theta=-52 * DEGREES, zoom=0.8)
        names = VGroup(*[Text(n, font_size=18) for n in CUBE_NAMES]).arrange(DOWN, aligned_edge=LEFT, buff=0.06)
        names.to_corner(DL, buff=0.3)
        self.add_fixed_in_frame_mobjects(names)
        box = cube_edges()
        face = Square(SIZE, stroke_width=0, fill_color=FORBID, fill_opacity=0.15).shift(OUT * SIZE / 2)
        with voice(self, "Step 8.2. How far can each number move while the whole group still fits? We show three of "
                         "the 18 numbers as a cube. Its edges are the allowed ranges from step four."):
            self.play(Create(box), FadeIn(names), run_time=2)
        face_text = Text(f"top face: the rate network\nholds z ≤ {high[13]:.4f}", font_size=18, color=FORBID,
                         line_spacing=1)
        box_text = Text("the allowed box (step 4):\n3 of its 18 edges", font_size=18, line_spacing=1)
        small = Text("All 36 walks lie in a tiny corner\nof the box, against the top face.", font_size=20, color=PICK,
                     line_spacing=1)
        dots_key = VGroup(VGroup(Dot(color=BURKE), Text("published point", font_size=18)).arrange(RIGHT, buff=0.1),
                          VGroup(Dot(color=PICK), Text("start point", font_size=18)).arrange(RIGHT, buff=0.1))
        dots_key.arrange(DOWN, aligned_edge=LEFT, buff=0.06)
        info = VGroup(box_text, face_text, dots_key, small).arrange(DOWN, aligned_edge=LEFT, buff=0.25)
        info.to_corner(DR, buff=0.35)
        self.add_fixed_in_frame_mobjects(face_text, box_text)
        with voice(self, "The red top face is a limit from the rate network. It caps the branching rate at 1000 "
                         "kelvin."):
            self.play(FadeIn(face), FadeIn(face_text), FadeIn(box_text))

        start = DATA["start"]
        base = DATA["published_active"]
        base_dot = Dot3D(full(base)[0], radius=0.07, color=BURKE, resolution=(8, 8))
        start_dot = Dot3D(full(start)[0], radius=0.07, color=PICK, resolution=(8, 8))
        self.add_fixed_in_frame_mobjects(dots_key)
        with voice(self, "Blue is the published point. Gold is the start point that the group search found."):
            self.play(FadeIn(base_dot), FadeIn(start_dot), FadeIn(dots_key))
        walk_paths = paths()
        lines = VGroup(*[polyline(full(p), PICK, 2.5) for p in walk_paths])
        corners = VGroup(*[Dot3D(full(p[-1])[0], radius=0.05, color=KEEP, resolution=(6, 6)) for p in walk_paths])
        with voice(self, "From the start point we run 36 walks: one to the low end and one to the high end of each of "
                         "the 18 numbers. Each walk pushes its number as far as it can, while every group measurement "
                         "still fits and every law holds. Where a walk stops is a corner, shown in green."):
            self.play(Create(lines), run_time=2)
            self.play(FadeIn(corners))
        self.add_fixed_in_frame_mobjects(small)
        self.begin_ambient_camera_rotation(rate=0.15)
        with voice(self, "At the scale of the allowed box, all 36 walks stay in a tiny corner, against the top face."):
            self.play(FadeIn(small))
            self.wait(3)
        self.stop_ambient_camera_rotation()

        # zoom: the view becomes the region that the walks reach
        everything = np.vstack(walk_paths + [DATA["verified_points"]])
        z_low = everything[:, list(CUBE)].min(axis=0)
        z_high = everything[:, list(CUBE)].max(axis=0)
        pad = 0.08 * (z_high - z_low)
        z_low, z_high = z_low - pad, np.minimum(z_high + pad, high[list(CUBE)])
        zoom = mapper((z_low, z_high))
        lines_z = VGroup(*[polyline(zoom(p), PICK, 3) for p in walk_paths])
        corners_z = VGroup(*[Dot3D(zoom(p[-1])[0], radius=0.07, color=KEEP, resolution=(8, 8)) for p in walk_paths])
        start_z = Dot3D(zoom(start)[0], radius=0.1, color=PICK, resolution=(10, 10))
        top_z = SIZE / 2 if np.isclose(z_high[2], high[13]) else None
        frac = (z_high - z_low) / (high[list(CUBE)] - low[list(CUBE)])
        zoom_text = Text(f"zoom: {frac[0]:.2f} × {frac[1]:.2f} × {frac[2]:.3f} of the box", font_size=20,
                         weight="BOLD")
        new_box = cube_edges(FLOW, 2, 0.8)
        new_face = Square(SIZE, stroke_width=0, fill_color=FORBID, fill_opacity=0.15).shift(OUT * top_z) if top_z else VGroup()
        legend = VGroup(
            VGroup(Dot(color=PICK), Text("start point (the group fits)", font_size=18)).arrange(RIGHT, buff=0.1),
            VGroup(Line(ORIGIN, RIGHT * 0.4, color=PICK, stroke_width=4), Text("36 walks: 2 for each of 18 numbers",
                                                                                font_size=18)).arrange(RIGHT, buff=0.1),
            VGroup(Dot(color=KEEP), Text("corners: lowest or highest\nvalue reached", font_size=18,
                                         line_spacing=1)).arrange(RIGHT, buff=0.1),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.08)
        panel = VGroup(zoom_text, legend).arrange(DOWN, aligned_edge=LEFT, buff=0.2).to_corner(DR, buff=0.35)
        self.add_fixed_in_frame_mobjects(zoom_text)
        with voice(self, f"So we zoom in. The new view is {frac[0]:.2f} by {frac[1]:.2f} by {frac[2]:.3f} of the box."):
            self.play(FadeOut(VGroup(face_text, box_text, small, dots_key)), FadeOut(base_dot), FadeIn(zoom_text),
                      ReplacementTransform(lines, lines_z), ReplacementTransform(corners, corners_z),
                      ReplacementTransform(start_dot, start_z), ReplacementTransform(box, new_box),
                      ReplacementTransform(face, new_face), run_time=3)
        self.add_fixed_in_frame_mobjects(legend)
        with voice(self, "Now we turn the view. The walks leave the start point in many directions. They do not run "
                         "along the axes. When one number moves, the others must move with it, so that every group "
                         "measurement stays inside its band. This picture shows only three of the 18 numbers; each "
                         "walk moves all of them."):
            self.play(FadeIn(legend))
            self.move_camera(phi=75 * DEGREES, theta=10 * DEGREES, zoom=0.72, run_time=4)
            self.move_camera(phi=20 * DEGREES, theta=-80 * DEGREES, run_time=4)
        edge = Text("From the side: most corners sit\non the top face (the network limit).", font_size=20,
                    color=FORBID, line_spacing=1).next_to(panel, UP, aligned_edge=LEFT, buff=0.3)
        self.add_fixed_in_frame_mobjects(edge)
        with voice(self, "From the side, most corners sit on the top face. There the rate network, not the "
                         "measurements, stops the walk."):
            self.move_camera(phi=88 * DEGREES, theta=-90 * DEGREES, run_time=4)
            self.play(FadeIn(edge))

        # one walk: k = 2 (the x axis) to its low end, with every trial point
        self.play(FadeOut(edge))
        self.move_camera(phi=60 * DEGREES, theta=-60 * DEGREES, zoom=0.75, run_time=3)
        i = walk_index(2, 1)
        trial_sets, worst_sets = trials()
        path = walk_paths[i]
        chosen = polyline(zoom(path), PICK, 7)
        dim = [l.animate.set_stroke(opacity=0.15) for j, l in enumerate(lines_z) if j != i]
        self.play(*dim, *[c.animate.set_opacity(0.2) for c in corners_z])
        trial_dots = VGroup(*[Dot3D(zoom(p)[0], radius=0.05, color=KEEP if w <= 1 else FORBID, resolution=(6, 6))
                              for p, w in zip(trial_sets[i], worst_sets[i])])
        n_bad = int(np.sum(worst_sets[i] > 1))
        walk_text = Text(f"Walk of x to its low end:\n{int(DATA['corner_rounds'][i])} rounds, {len(trial_sets[i])} trial points,\n"
                         f"{n_bad} rejected (red)", font_size=20, color=PICK, line_spacing=1)
        walk_text.next_to(panel, UP, aligned_edge=LEFT, buff=0.3)
        self.add_fixed_in_frame_mobjects(walk_text)
        n_group = int(DATA["group"].sum())
        with voice(self, f"Now follow one walk: the x number to its low end. It takes {int(DATA['corner_rounds'][i])} "
                         f"rounds and {len(trial_sets[i])} trial points. {n_bad} trial points fail the direct check. "
                         f"They are red, and the walk rejects them."):
            self.play(Create(chosen), FadeIn(walk_text), run_time=3)
            self.play(LaggedStart(*[FadeIn(d) for d in trial_dots], lag_ratio=0.1), run_time=3)
        self.begin_ambient_camera_rotation(rate=0.2)
        with voice(self, f"Every trial point is simulated against all {n_group} group measurements. The walk moves "
                         f"only through points that pass."):
            self.wait(4)
        self.stop_ambient_camera_rotation()
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S11WalkRound(Scene):
    def construct(self):
        top = tracker("8.2")
        self.add(top)
        title = question("What does one round of a walk do?")
        lp = VGroup(
            MathTex(r"\text{band}_i = u_i - \text{margin}_i", font_size=28),
            MathTex(r"-\text{band}_i - e_i \le \text{miss}_i + S_i \cdot s \le \text{band}_i + e_i,\quad 0 \le e_i \le E_i",
                    font_size=28),
            MathTex(r"|s_j| \le r\,w_j,\quad \text{low} \le p + s \le \text{high},\quad G s \le \max(h - G p,\,0)",
                    font_size=28),
            MathTex(r"\text{LP 1: } \min \textstyle\sum_i e_i/u_i \quad\to\quad e^*", font_size=28),
            MathTex(r"\text{LP 2: } \min\ \pm s_k \quad \text{with}\ \textstyle\sum_i e_i/u_i \le e^*", font_size=28,
                    color=PICK),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.14)
        lp.scale_to_fit_width(6.0).move_to(RIGHT * 3.75 + UP * 0.9)
        words = actions(["Linear model: the slopes S at the point p.",
                         "LP 1 pulls edge measurements back inside.",
                         "LP 2 moves p_k as far as the box allows.",
                         "Simulate p + s. All fit: keep it, double r.",
                         "Not all fit: bisect the step, halve r.",
                         "Stop when r is below 0.001 of the width."], size=19, width=6.6)
        words.next_to(lp, DOWN, buff=0.35).align_to(lp, LEFT)

        # the slice through the start point: x = k2, y = k6
        a, b = 2, 6
        start = DATA["start"]
        i = walk_index(a, 1)
        path = paths()[i]
        trial_sets, worst_sets = trials()
        tp, tw = trial_sets[i], worst_sets[i]
        x0, x1 = 32.20, 32.40
        y0, y1 = 35.700, 35.745
        plane = Axes(x_range=[x0, x1, 0.05], y_range=[y0, y1, 0.01], x_length=5.8, y_length=4.0,
                     axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        plane.move_to(LEFT * 3.0 + DOWN * 0.4)
        x_labels = VGroup(*[Text(f"{v:.2f}", font_size=16).next_to(plane.c2p(v, y0), DOWN, buff=0.08)
                            for v in (32.20, 32.25, 32.30, 32.35, 32.40)])
        y_labels = VGroup(*[Text(f"{v:.2f}", font_size=16).next_to(plane.c2p(x0, v), LEFT, buff=0.08)
                            for v in (35.72, 35.74)])
        x_title = Text("ln k  H + HO2 → 2 OH, 1000 K  (walk to the low end)", font_size=18).next_to(plane, DOWN, buff=0.35)
        y_title = Text("ln k0(Ar)  H + O2 (+M), 1000 K", font_size=18).next_to(plane, UP, buff=0.1, aligned_edge=LEFT)
        with voice(self, "What does one round of a walk do? This is a flat slice through the start point. The window "
                         "is small: two tenths in x, and less than one twentieth in y. First, each band is narrowed by "
                         "a small safety margin, so that a step does not land just outside."):
            self.play(FadeIn(title))
            self.play(Create(plane), FadeIn(x_labels, y_labels, x_title, y_title), FadeIn(lp[0]))

        # the linear cell of the group in this slice, at the start point
        slopes, miss, u = DATA["start_slopes"], DATA["start_miss"], DATA["u_group"]
        cell = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        walls = VGroup()
        for j in range(len(miss)):
            A, B = slopes[j, a], slopes[j, b]
            c = A * start[a] + B * start[b]
            for side in (1, -1):
                level = side * u[j] - miss[j] + c
                seg = clip_line(A, B, level, x0, x1, y0, y1)
                if seg:
                    walls.add(Line(plane.c2p(*seg[0]), plane.c2p(*seg[1]), color=ACTOR, stroke_width=1,
                                   stroke_opacity=0.5))
                cell = clip_polygon(cell, side * A, side * B, side * level) if cell else []
        start_dot = Dot(plane.c2p(start[a], start[b]), radius=0.08, color=PICK)
        with voice(self, f"These are the walls of the group slabs. {len(walls)} of them cross this window."):
            self.play(LaggedStart(*[Create(w) for w in walls], lag_ratio=0.01), FadeIn(start_dot), run_time=2.5)
        widths = DATA["high_active"] - DATA["low_active"]
        if cell:
            sliver = Polygon(*[plane.c2p(*v) for v in cell], color=KEEP, fill_color=KEEP, fill_opacity=0.8, stroke_width=3)
            cell_x = max(v[0] for v in cell) - min(v[0] for v in cell)
            n_edge = int(np.sum(np.abs(miss) / u >= 0.99))
            note = Text(f"{len(walls)} walls of group slabs cross this window. In this flat slice the start point\n"
                        f"can move only {cell_x:.4f} in x: {n_edge} group members sit at 0.99 u or more.",
                        font_size=17, line_spacing=1, color=KEEP).to_edge(DOWN, buff=0.15).align_to(plane, LEFT)
            with voice(self, f"In this flat slice the green cell is a thin sliver. The start point can move only "
                             f"{cell_x:.4f} in x, because {n_edge} group members already sit at 0.99 u or more, at "
                             f"the edge of their bands."):
                self.play(FadeIn(sliver), FadeIn(note))
        with voice(self, "So the walk uses a linear program that may bend the rules a little. Each measurement gets a "
                         "slack, e, which lets it step outside its band by a limited amount. The step must also stay in "
                         "the allowed box, keep the laws, and stay inside a trust box."):
            self.play(FadeIn(lp[1:3]))
        r = 0.05
        box = Rectangle(width=plane.c2p(x0 + 2 * r * widths[a], y0)[0] - plane.c2p(x0, y0)[0],
                        height=plane.c2p(x0, y0 + 2 * r * widths[b])[1] - plane.c2p(x0, y0)[1],
                        color=PICK, stroke_width=3).move_to(start_dot)
        frame = Rectangle(width=5.8, height=4.0).move_to(plane.c2p((x0 + x1) / 2, (y0 + y1) / 2))
        trust = Intersection(box, frame, color=PICK, stroke_width=3, fill_opacity=0.06, fill_color=PICK)
        trust_label = Text(f"trust box: r = {r} of each width", font_size=16, color=PICK)
        trust_label.next_to(plane.c2p(start[a], y1), DOWN, buff=0.25).shift(LEFT * 0.4)
        with voice(self, f"The trust box has a half width r, here {r} of each allowed width."):
            self.play(Create(trust), FadeIn(trust_label))
        with voice(self, "The first linear program finds the smallest total slack, e star. It pulls measurements at the "
                         "edge back inside. The second linear program then pushes the walked number as far as it can, "
                         "with no more slack than e star."):
            self.play(FadeIn(lp[3:]))
        with voice(self, "So one round goes like this. Take the slopes at the current point. Pull edge measurements "
                         "back inside. Push the number as far as the trust box allows. Simulate the new point. If every "
                         "group measurement fits, keep the point and double r. If not, bisect the step and halve r. "
                         "Stop when r is below one thousandth of the width."):
            self.play(FadeOut(walls), FadeOut(trust), FadeOut(trust_label), FadeIn(words))
        if cell:
            self.play(FadeOut(note))
        moved = Text("The walk leaves the flat slice: the other 16 numbers move with x.", font_size=17,
                     color=PICK).to_edge(DOWN, buff=0.15).align_to(plane, LEFT)
        with voice(self, "The real walk leaves this flat slice, because the other 16 numbers move with x."):
            self.play(FadeIn(moved))

        # the walk, with the bisection of its second round
        dots = VGroup()
        for p, q in zip(path[:-1], path[1:]):
            if np.allclose(p, q):
                continue
            arrow = Line(plane.c2p(p[a], p[b]), plane.c2p(q[a], q[b]), color=PICK, stroke_width=4)
            dots.add(arrow)
        trial_marks = VGroup()
        for p, w in zip(tp, tw):
            if w > 1:
                trial_marks.add(Cross(scale_factor=0.08, stroke_color=FORBID, stroke_width=4).move_to(plane.c2p(p[a], p[b])))
            else:
                trial_marks.add(Dot(plane.c2p(p[a], p[b]), radius=0.045, color=KEEP))
        # the bisection: trial points 2 to 7 of this walk (the run's step-8.2 file of this walk)
        table = VGroup(Text("Round 2: the trial and its bisection", font_size=18, weight="BOLD"))
        for k in range(2, 8):
            verdict = "fits" if tw[k] <= 1 else "does not fit"
            table.add(Text(f"x = {tp[k][a]:.4f}   largest |miss|/u = {tw[k]:.4f}   {verdict}", font_size=16,
                           color=KEEP if tw[k] <= 1 else FORBID))
        table.arrange(DOWN, aligned_edge=LEFT, buff=0.08).move_to(RIGHT * 3.6 + DOWN * 1.2)
        with voice(self, "Here is the walk, drawn in this slice. Its first trial points fit, and the walk keeps "
                         "them."):
            self.play(FadeOut(words), FadeOut(lp[0:3]), lp[3:].animate.move_to(RIGHT * 3.6 + UP * 1.6))
            self.play(Create(dots[0]), FadeIn(trial_marks[0]), FadeIn(trial_marks[1]), run_time=1)
        with voice(self, "The table lists the next six trial points. Each line gives the largest miss over u in the "
                         "group. Above one, the point does not fit, and the walk bisects the step. At one or below, "
                         "the walk keeps the point."):
            self.play(FadeIn(table[0]))
            for k in range(2, 8):
                self.play(FadeIn(trial_marks[k], scale=1.5), FadeIn(table[k - 1]), run_time=0.8)
        with voice(self, "The walk goes on, round after round, with smaller and smaller steps."):
            self.play(LaggedStart(*[Create(d) for d in dots[1:]], lag_ratio=0.5),
                      LaggedStart(*[FadeIn(t) for t in trial_marks[8:]], lag_ratio=0.15), run_time=5)
        corner = Dot(plane.c2p(path[-1][a], path[-1][b]), radius=0.1, color=KEEP)
        corner_label = Text(f"corner: x = {path[-1][a]:.4f}", font_size=18, color=KEEP, weight="BOLD")
        corner_label.move_to(plane.c2p(32.23, 35.705), aligned_edge=LEFT)
        with voice(self, f"It ends at the corner, x equal to {path[-1][a]:.3f}. That is the lowest value of this "
                         f"number that the walk reached with the whole group still fitting."):
            self.play(FadeIn(corner, scale=2), FadeIn(corner_label))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S12Sheet(ThreeDScene):
    def construct(self):
        top = tracker("8.2")
        title = question("Why are the ranges narrow?  The group fits only on a thin sheet")
        self.add_fixed_in_frame_mobjects(top, title)
        singular = DATA["sheet_singular"]
        eq = MathTex(r"\frac{S\,\mathrm{diag}(w)}{u} = U\,\Sigma\,V^\top", font_size=32).to_corner(UL, buff=0.4)
        eq.shift(DOWN * 1.1)
        eq2 = MathTex(r"\text{a step } t \text{ along } v_k \text{ moves the misses by about } \sigma_k\,t\ u",
                      font_size=26).next_to(eq, DOWN, aligned_edge=LEFT, buff=0.15)
        self.add_fixed_in_frame_mobjects(eq, eq2)
        with voice(self, "Why are the ranges narrow? Take the sensitivities of the group. Scale each column by the "
                         "allowed width of its number, and each row by the uncertainty of its measurement. Then "
                         "decompose the matrix. A step of size t along direction v k moves the misses by about sigma k "
                         "times t, in units of u."):
            self.play(FadeIn(eq), FadeIn(eq2))

        # the singular values: stiff and soft directions
        bars = VGroup()
        for k, s in enumerate(singular):
            bar = Rectangle(width=0.16, height=max(0.02, 2.2 * np.log10(1 + s) / np.log10(1 + singular[0])),
                            stroke_width=0, fill_color=FORBID if k == 0 else (KEEP if k == len(singular) - 1 else FLOW),
                            fill_opacity=1)
            bars.add(bar)
        bars.arrange(RIGHT, buff=0.05, aligned_edge=DOWN).to_corner(DL, buff=0.5)
        bars_title = Text("σ_1 … σ_18 (log scale)", font_size=18).next_to(bars, UP, buff=0.1, aligned_edge=LEFT)
        s_first = Text(f"σ_1 = {singular[0]:.1f}", font_size=18, color=FORBID).next_to(bars, RIGHT, buff=0.2).shift(UP * 0.5)
        s_last = Text(f"σ_18 = {singular[-1]:.2f}", font_size=18, color=KEEP).next_to(s_first, DOWN, buff=0.1, aligned_edge=LEFT)
        self.add_fixed_in_frame_mobjects(bars, bars_title, s_first, s_last)
        with voice(self, f"The singular values run from {singular[0]:.0f} down to {singular[-1]:.1f}. Along the "
                         f"stiffest direction, v 1, a step of one hundredth of the widths already moves the misses by "
                         f"{singular[0] / 100:.1f} u. Along the softest direction, a step of a whole width moves them "
                         f"by only {singular[-1]:.1f} u."):
            self.play(LaggedStart(*[GrowFromEdge(b, DOWN) for b in bars], lag_ratio=0.05), FadeIn(bars_title),
                      run_time=2)
            self.play(FadeIn(s_first), FadeIn(s_last))

        # the 37 verified points in the coordinates (v18, v17, v1), with one unit = 0.1 of the allowed widths
        points = DATA["sheet_points"]
        scale = 10.0
        coords = np.column_stack([points[:, -1], points[:, -2], points[:, 0]]) * scale
        centre = coords.mean(axis=0)
        coords = coords - centre
        axes = ThreeDAxes(x_range=[-4, 4, 1], y_range=[-2, 2, 1], z_range=[-2, 2, 1], x_length=8, y_length=4,
                          z_length=4, axis_config={"color": FLOW, "stroke_width": 2, "include_ticks": False}, tips=False)
        self.set_camera_orientation(phi=60 * DEGREES, theta=-50 * DEGREES, zoom=0.9, frame_center=RIGHT * 1.0)
        labels = VGroup(Text("v18 (softest)", font_size=18, color=KEEP), Text("v1 (stiffest)", font_size=18, color=FORBID),
                        Text("v17 (second softest)", font_size=18, color=KEEP))
        labels.arrange(DOWN, aligned_edge=LEFT, buff=0.06).to_corner(UR, buff=0.3).shift(DOWN * 1.1)
        self.add_fixed_in_frame_mobjects(labels)
        dots = VGroup(*[Dot3D(c, radius=0.07, color=PICK if k else KEEP, resolution=(8, 8)) for k, c in enumerate(coords)])
        (xa, ya), (xb, yb) = coords[:, :2].min(axis=0) - 0.2, coords[:, :2].max(axis=0) + 0.2
        sheet = Polygon(*[np.array([x, y, 0]) for x, y in ((xa, ya), (xb, ya), (xb, yb), (xa, yb))], stroke_width=0,
                        fill_color=KEEP, fill_opacity=0.12)
        with voice(self, "Now plot the 37 checked points, the start point and the 36 corners, along three of these "
                         "directions: the softest, the second softest, and the stiffest."):
            self.play(Create(axes), FadeIn(labels))
            self.play(LaggedStart(*[FadeIn(d) for d in dots], lag_ratio=0.05), FadeIn(sheet), run_time=2)
        spread = points.max(axis=0) - points.min(axis=0)
        facts = VGroup(
            Text("the 37 checked points (start and 36 corners)", font_size=18, weight="BOLD"),
            Text(f"spread along v1: {spread[0]:.3f} of a width", font_size=18, color=FORBID),
            Text(f"spread along v17: {spread[-2]:.2f} of a width", font_size=18, color=KEEP),
            Text(f"spread along v18: {spread[-1]:.2f} of a width", font_size=18, color=KEEP),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.06).next_to(labels, DOWN, aligned_edge=RIGHT, buff=0.25)
        self.add_fixed_in_frame_mobjects(facts)
        with voice(self, f"Along v 1, the points spread over only {spread[0]:.3f} of a width. Along v 17 they spread "
                         f"over {spread[-2]:.2f}, and along v 18 over {spread[-1]:.2f}."):
            self.play(FadeIn(facts))
        self.begin_ambient_camera_rotation(rate=0.25)
        with voice(self, "As the view turns, the cloud of points looks flat. It is a thin sheet."):
            self.wait(3)
        self.stop_ambient_camera_rotation()
        self.move_camera(phi=90 * DEGREES, theta=-90 * DEGREES, run_time=4)
        edge = Text("Edge on: the cloud is a sheet. A step along v1 leaves the group at once.", font_size=20,
                    color=FORBID).to_edge(DOWN, buff=0.3).shift(RIGHT * 2.0)
        self.add_fixed_in_frame_mobjects(edge)
        with voice(self, "Seen edge on, the sheet is almost a line. A step across it, along v 1, leaves the group at "
                         "once."):
            self.play(FadeIn(edge))
        flat = Text("Face on: the walks spread the points across the sheet.", font_size=20, color=KEEP)
        flat.move_to(edge)
        self.add_fixed_in_frame_mobjects(flat)
        with voice(self, "Seen face on, the walks spread the points across the sheet. One number can move only as far "
                         "as the sheet reaches along its own axis. The sheet is thin and tilted against the axes, so "
                         "most single ranges are narrow."):
            self.move_camera(phi=0, theta=-90 * DEGREES, run_time=4)
            self.play(FadeOut(edge), FadeIn(flat))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])
