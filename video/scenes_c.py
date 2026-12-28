"""Scenes 5-8: step 5 (one simulation), step 6 (the fit test), step 7 (the sensitivities) and step 8.1 (the
fit-count landscape and the group search).

Every number on the screen comes from video/data/video_data.npz (prepare_data.py) or, where a comment says so, from the
log of the cluster run results_physical_laws. The narration sits in the voice blocks: the voice starts with the
block, and the scene waits for it at the end.
"""
import numpy as np
from manim import *

from video.common import *

# The measurement of the worked example (measurements.csv row 0; the step-5 log of the run).
EXAMPLE = "Asaba 1965:  2258 K,  0.40 atm,  1 % H2 / 3 % O2 / 96 % Ar"

# The two axes of the landscape: walk index 6 = ln k0(Ar) of H + O2 (+M) = HO2 at 1000 K (chain termination) and
# walk index 13 = ln k of H + O2 = O + OH at 1000 K (chain branching).
X_INDEX, Y_INDEX = 6, 13


def heat_image(values, low, high, colours=("#FFFFFF", ACTOR, INK), log=False):
    """Return an RGB image (rows from top to bottom) that maps values from low to high on a three-colour scale."""
    v = np.asarray(values, dtype=float)
    if log:
        v, low, high = np.log10(np.clip(v, low, high)), np.log10(low), np.log10(high)
    f = np.clip((v - low) / (high - low), 0, 1)
    rgb = [np.array(color_to_rgb(c)) for c in colours]
    lower = f[..., None] <= 0.5
    g = np.where(lower, f[..., None] * 2, (f[..., None] - 0.5) * 2)
    image = np.where(lower, rgb[0] + g * (rgb[1] - rgb[0]), rgb[1] + g * (rgb[2] - rgb[1]))
    return (image * 255).astype(np.uint8)


def fit_count(x, y, centre, slopes, miss, u):
    """Return the number of measurements that fit in the linear model at the point centre, on a grid of the two
    landscape parameters (the other parameters stay at centre): |miss_i + S_i,x dx + S_i,y dy| <= u_i."""
    dx = np.asarray(x) - centre[X_INDEX]
    dy = np.asarray(y) - centre[Y_INDEX]
    shape = np.broadcast(dx, dy).shape
    dx, dy = np.broadcast_to(dx, shape).ravel(), np.broadcast_to(dy, shape).ravel()
    predicted = miss[:, None] + slopes[:, X_INDEX, None] * dx[None] + slopes[:, Y_INDEX, None] * dy[None]
    return (np.abs(predicted) <= u[:, None]).sum(axis=0).reshape(shape)


class S05Simulation(Scene):
    def construct(self):
        top = tracker("5")
        self.add(top)
        title = question("What does one simulation give?  A predicted delay for one measurement")

        # the shock tube
        tube = Rectangle(width=6.0, height=0.8, color=INK, stroke_width=4).move_to(LEFT * 3.4 + UP * 1.45)
        driver = Rectangle(width=1.8, height=0.8, stroke_width=0, fill_color=FLOW, fill_opacity=0.35).align_to(tube, LEFT)
        driver.move_to([driver.get_center()[0], tube.get_center()[1], 0])
        diaphragm = Line(tube.get_corner(UL) + RIGHT * 1.8, tube.get_corner(DL) + RIGHT * 1.8, color=INK, stroke_width=4)
        gas = Rectangle(width=4.2, height=0.8, stroke_width=0, fill_color=ACTOR, fill_opacity=0.12).align_to(tube, RIGHT)
        gas.move_to([gas.get_center()[0], tube.get_center()[1], 0])
        tube_labels = VGroup(Text("driver gas", font_size=18, color=INK2).move_to(driver),
                             Text("test gas", font_size=18, color=ACTOR).move_to(gas))
        example = Text(EXAMPLE, font_size=18).next_to(tube, DOWN, buff=0.15, aligned_edge=LEFT)
        with voice(self, "Step five. What does one simulation give? Take one measurement: Asaba 1965, at 2258 kelvin "
                         "and 0.4 atmospheres, in a mixture of one percent hydrogen and three percent oxygen in argon."):
            self.play(FadeIn(title))
            self.play(Create(tube), FadeIn(driver, gas, diaphragm, tube_labels), FadeIn(example))
        shock = Line(diaphragm.get_top(), diaphragm.get_bottom(), color=FORBID, stroke_width=7)
        with voice(self, "In a shock tube, a diaphragm bursts. A shock wave runs into the test gas and reflects from "
                         "the end wall. Behind the reflected shock, the gas is hot and still."):
            self.play(FadeOut(diaphragm), shock.animate.move_to([tube.get_right()[0] - 0.05, tube.get_center()[1], 0]),
                      run_time=1.6, rate_func=rush_into)
        hot = Rectangle(width=0.9, height=0.8, stroke_width=0, fill_color=FORBID, fill_opacity=0.45).align_to(tube, RIGHT)
        hot.move_to([hot.get_center()[0], tube.get_center()[1], 0])
        eye = VGroup(Circle(radius=0.17, color=ACTOR, stroke_width=3), Dot(radius=0.06, color=ACTOR))
        eye.next_to(hot, UP, buff=0.12)
        eye_label = Text("OH light", font_size=18, color=ACTOR).next_to(eye, RIGHT, buff=0.1)
        card = word_card("ignition delay τ", "The time from the reflected shock\nto the peak of the OH signal.", 20)
        card.move_to(RIGHT * 3.6 + UP * 1.45)
        with voice(self, "A detector at the end wall watches the light of excited O H. The ignition delay is the time "
                         "from the reflected shock to the peak of the O H signal."):
            self.play(shock.animate.shift(LEFT * 0.9), FadeIn(hot), FadeIn(eye, eye_label), run_time=1.2)
            self.play(FadeIn(card))

        # the OH trace of Burke H2
        t_us = DATA["trace_t"] * 1e6
        oh = DATA["trace_oh"] * 1e3
        axes = Axes(x_range=[0, 230, 50], y_range=[0, 3.5, 1], x_length=6.4, y_length=2.6,
                    axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        axes.move_to(LEFT * 3.2 + DOWN * 1.45)
        x_labels = VGroup(*[Text(str(v), font_size=18).next_to(axes.c2p(v, 0), DOWN, buff=0.08) for v in (0, 50, 100, 150, 200)])
        y_labels = VGroup(*[Text(str(v), font_size=18).next_to(axes.c2p(0, v), LEFT, buff=0.08) for v in (0, 1, 2, 3)])
        x_title = Text("time after the shock (µs)", font_size=20).next_to(axes, DOWN, buff=0.35)
        y_title = Text("OH mole fraction (× 1000), Burke H2, Cantera", font_size=20).next_to(axes, UP, buff=0.4,
                                                                                            aligned_edge=LEFT)
        keep = t_us <= 230
        trace = VMobject(color=BURKE, stroke_width=5).set_points_as_corners(
            [axes.c2p(a, b) for a, b in zip(t_us[keep], oh[keep])])
        with voice(self, "We simulate the same conditions with Cantera and the Burke mechanism, in a reactor at "
                         "constant volume. This is the predicted O H mole fraction. It stays near zero while the "
                         "radical pool grows, then it rises fast."):
            self.play(Create(axes), FadeIn(x_labels, y_labels, x_title, y_title))
            self.play(Create(trace), run_time=3, rate_func=linear)
        tau_sim = float(DATA["trace_tau_sim"]) * 1e6
        tau_meas = float(DATA["trace_tau_meas"]) * 1e6
        sim_line = DashedLine(axes.c2p(tau_sim, 0), axes.c2p(tau_sim, 3.4), color=BURKE, stroke_width=3)
        meas_line = DashedLine(axes.c2p(tau_meas, 0), axes.c2p(tau_meas, 3.4), color=ACTOR, stroke_width=3)
        sim_label = Text(f"simulated {tau_sim:.2f} µs", font_size=18, color=BURKE, weight="BOLD").next_to(
            axes.c2p(tau_sim, 1.8), RIGHT, buff=0.12)
        meas_label = Text(f"measured {tau_meas:.2f} µs", font_size=18, color=ACTOR, weight="BOLD").next_to(
            axes.c2p(tau_meas, 3.4), UP, buff=0.05, aligned_edge=LEFT)
        with voice(self, f"The simulation ignites at {tau_sim:.1f} microseconds. The measurement gave "
                         f"{tau_meas:.1f} microseconds."):
            self.play(Create(sim_line), FadeIn(sim_label))
            self.play(Create(meas_line), FadeIn(meas_label))

        # the miss and the fit test
        miss = np.log(tau_sim / tau_meas)
        u = float(DATA["trace_u"])
        eqs = VGroup(
            MathTex(r"\text{miss} = \ln\tau_\mathrm{sim} - \ln\tau_\mathrm{meas}", font_size=32),
            MathTex(rf"= \ln\frac{{{tau_sim:.2f}}}{{{tau_meas:.2f}}} = {miss:.3f}", font_size=32),
            MathTex(r"u = \ln(1 + 2\sigma)", font_size=32),
            MathTex(rf"= \ln(1 + 2 \times {(np.exp(u) - 1) / 2:.2f}) = {u:.4f}", font_size=32),
            MathTex(r"\text{fits} \iff |\text{miss}| \le u", font_size=32),
            MathTex(rf"|\text{{miss}}|/u = {miss / u:.2f} > 1", font_size=32, color=FORBID),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.18).move_to(RIGHT * 3.6 + DOWN * 1.35)
        with voice(self, f"The miss is the difference of the logs, here {miss:.2f}. The uncertainty of this "
                         f"measurement gives a band with u equal to {u:.2f}. The miss is {miss / u:.2f} times u."):
            for m in eqs:
                self.play(FadeIn(m, shift=RIGHT * 0.2), run_time=0.7)
        pill = VGroup(RoundedRectangle(width=2.6, height=0.5, corner_radius=0.25, fill_color=FORBID, fill_opacity=1,
                                       stroke_width=0),
                      Text("does not fit", font_size=22, color=WHITE, weight="BOLD"))
        pill[1].move_to(pill[0])
        pill.next_to(eqs, DOWN, buff=0.2)
        with voice(self, "So, at the published rate constants, Burke does not fit this measurement."):
            self.play(FadeIn(pill, scale=1.3))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S06FitTest(Scene):
    def construct(self):
        top = tracker("6")
        self.add(top)
        title = question("How many of the 650 measurements does Burke H2 fit as published?")
        T, tau, ratio = DATA["meas_T"], DATA["meas_tau"], np.abs(DATA["fit_miss_u"])
        fits = ratio <= 1
        axes = Axes(x_range=[0.38, 1.02, 0.1], y_range=[-5.6, -2.0, 1], x_length=5.2, y_length=3.3,
                    axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        axes.move_to(LEFT * 3.3 + UP * 0.15)
        x_labels = VGroup(*[Text(f"{v:.1f}", font_size=18).next_to(axes.c2p(v, -5.6), DOWN, buff=0.08)
                            for v in (0.4, 0.6, 0.8, 1.0)])
        y_labels = VGroup(*[Text(s, font_size=18).next_to(axes.c2p(0.38, v), LEFT, buff=0.08)
                            for v, s in ((-5, "10 µs"), (-4, "100 µs"), (-3, "1 ms"))])
        x_title = Text("1000 / T  (1/K)", font_size=20).next_to(axes, DOWN, buff=0.32)
        y_title = Text("measured ignition delay", font_size=20).next_to(axes, UP, buff=0.1, aligned_edge=LEFT)
        dots = VGroup(*[Dot(axes.c2p(1000 / a, np.log10(b)), radius=0.035, color=ACTOR) for a, b in zip(T, tau)])
        with voice(self, "Step six. How many of the 650 measurements does Burke fit as published? We simulate every "
                         "measurement at the base point, and apply the fit test to each one."):
            self.play(FadeIn(title))
            self.play(Create(axes), FadeIn(x_labels, y_labels, x_title, y_title))
            self.play(FadeIn(dots), run_time=1.5)
        verdict = [d.animate.set_color(KEEP if f else FORBID) for d, f in zip(dots, fits)]
        with voice(self, "Green dots fit. Red dots do not."):
            self.play(*verdict, run_time=1.5)

        # the sorted misses
        order = np.argsort(ratio)
        bars_axes = Axes(x_range=[0, 650, 100], y_range=[0, 7, 1], x_length=5.4, y_length=3.3,
                         axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        bars_axes.move_to(RIGHT * 3.5 + UP * 0.15)
        b_x = VGroup(*[Text(str(v), font_size=18).next_to(bars_axes.c2p(v, 0), DOWN, buff=0.08) for v in (0, 200, 400, 600)])
        b_y = VGroup(*[Text(str(v), font_size=18).next_to(bars_axes.c2p(0, v), LEFT, buff=0.08) for v in (0, 1, 3, 5, 7)])
        b_xt = Text("measurements, sorted by |miss| / u", font_size=20).next_to(bars_axes, DOWN, buff=0.32)
        b_yt = Text("|miss| / u", font_size=20).next_to(bars_axes, UP, buff=0.1, aligned_edge=LEFT)
        bars = VGroup(*[Line(bars_axes.c2p(i + 0.5, 0), bars_axes.c2p(i + 0.5, min(ratio[j], 7)),
                             color=KEEP if fits[j] else FORBID, stroke_width=1.2) for i, j in enumerate(order)])
        one = DashedLine(bars_axes.c2p(0, 1), bars_axes.c2p(650, 1), color=INK, stroke_width=3)
        one_label = Text("u", font_size=20, weight="BOLD").next_to(bars_axes.c2p(650, 1), RIGHT, buff=0.08)
        with voice(self, "On the right, the measurements are sorted by their miss divided by u. Below the dashed line "
                         "at one, they fit."):
            self.play(Create(bars_axes), FadeIn(b_x, b_y, b_xt, b_yt))
            self.play(LaggedStart(*[Create(b) for b in bars], lag_ratio=0.004), run_time=3)
            self.play(Create(one), FadeIn(one_label))
        n_fit = int(fits.sum())
        result = VGroup(
            Text(f"{n_fit} of 650 fit ({100 * n_fit / 650:.0f} %)", font_size=24, color=KEEP, weight="BOLD"),
            Text(f"median |miss| = {np.median(ratio):.2f} u", font_size=22),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.1).move_to(bars_axes.c2p(60, 6.0), aligned_edge=UL)
        with voice(self, f"{n_fit} of the 650 fit, which is {100 * n_fit / 650:.0f} percent. The median miss is "
                         f"{np.median(ratio):.2f} times the uncertainty."):
            self.play(FadeIn(result))
        words = actions(["Simulate all 650 measurements at the base point.",
                         "A measurement fits when its miss is not larger than its uncertainty u.",
                         "No mechanism fits all as published: Burke H2 247, Glarborg 2018 228, GRI-Mech 3.0 245."],
                        size=19).to_edge(DOWN, buff=0.15)
        with voice(self, "No mechanism fits all the measurements as published. Burke fits 247, Glarborg 2018 fits 228, "
                         "and G R I Mech 3.0 fits 245. So the rate constants must move, or some measurements disagree "
                         "with the others, or both. The next steps find out which measurements can fit together, and "
                         "how far the rate constants can move."):
            self.play(FadeIn(words))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S07Sensitivities(Scene):
    def construct(self):
        top = tracker("7")
        self.add(top)
        title = question("Which numbers can move a prediction by more than its uncertainty?")
        eqs = VGroup(
            MathTex(r"S_{ij} = \frac{\partial \ln\tau_i}{\partial p_j} \approx "
                    r"\frac{\ln\tau_i(p + h e_j) - \ln\tau_i(p - h e_j)}{2h}", font_size=30),
            MathTex(r"c_{ij} = S_{ij}\,\frac{\text{high}_j - \text{low}_j}{u_i}", font_size=30),
            MathTex(r"p_j \text{ is active} \iff \max_i |c_{ij}| > 3", font_size=30, color=PICK),
        ).arrange(RIGHT, buff=0.6).next_to(title, DOWN, buff=0.25)
        if eqs.width > 13.4:
            eqs.scale_to_fit_width(13.4)
        with voice(self, "Step seven. Which numbers can move a prediction by more than its uncertainty? For each "
                         "measurement i and parameter j, we compute the sensitivity S i j. It is the change of the log "
                         "of the delay per change of the parameter, from two simulations, one on each side."):
            self.play(FadeIn(title))
            self.play(FadeIn(eqs[0]))
        card = word_card("c_ij", "How many uncertainties measurement i moves\nwhen parameter j sweeps its allowed range.", 20)

        # the matrix |c| (parameters x measurements, measurements sorted by temperature)
        c = np.abs(DATA["sens_c"])
        order = np.argsort(DATA["meas_T"])
        image = ImageMobject(heat_image(c[:, order], 0.01, 100, log=True))
        image.set_resampling_algorithm(RESAMPLING_ALGORITHMS["nearest"])
        image.stretch_to_fit_width(6.2).stretch_to_fit_height(3.6).move_to(LEFT * 3.2 + DOWN * 0.9)
        frame = SurroundingRectangle(image, buff=0, color=INK, stroke_width=3)
        m_label = Text("650 measurements, by temperature (1000 → 2554 K)", font_size=18).next_to(frame, DOWN, buff=0.1)
        p_label = Text("93 parameters", font_size=18).rotate(PI / 2).next_to(frame, LEFT, buff=0.1)
        scale = VGroup(*[VGroup(Square(0.22, fill_color=rgb_to_color(heat_image(np.array([v]), 0.01, 100, log=True)[0] / 255),
                                       fill_opacity=1, stroke_color=INK, stroke_width=1),
                                Text(s, font_size=16)).arrange(RIGHT, buff=0.08)
                         for v, s in ((0.01, "0.01"), (1, "1"), (100, "100"))]).arrange(RIGHT, buff=0.3)
        scale.next_to(frame, UP, buff=0.12, aligned_edge=RIGHT)
        scale_title = Text("|c|", font_size=18).next_to(scale, LEFT, buff=0.2)
        card.move_to(RIGHT * 3.6 + UP * 0.9)
        with voice(self, "Then we scale it. c i j is the sensitivity times the allowed width of the parameter, divided "
                         "by the uncertainty of the measurement. It says how many uncertainties a measurement moves "
                         "when the parameter sweeps its whole allowed range. The map shows c for 93 parameters and 650 "
                         "measurements. Dark means a large effect."):
            self.play(FadeIn(image), Create(frame), FadeIn(m_label, p_label, scale, scale_title), FadeIn(eqs[1]))
            self.play(FadeIn(card))
        runs = Text(f"93 parameters × 650 measurements × 2 = {93 * 650 * 2:,} simulations", font_size=20)
        runs.next_to(card, DOWN, buff=0.25)
        with voice(self, f"That needs two simulations for each pair: {93 * 650 * 2:,} simulations in all."):
            self.play(FadeIn(runs))

        # the largest |c| of each parameter
        largest = DATA["sens_largest"]
        order_p = np.argsort(largest)[::-1]
        bars_axes = Axes(x_range=[0, 93, 10], y_range=[-2, 2, 1], x_length=5.8, y_length=2.6,
                         axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        bars_axes.move_to(RIGHT * 3.4 + DOWN * 1.7)
        b_y = VGroup(*[Text(s, font_size=16).next_to(bars_axes.c2p(0, v), LEFT, buff=0.08)
                       for v, s in ((-2, "0.01"), (0, "1"), (2, "100"))])
        b_t = Text("largest |c| of each parameter", font_size=18).next_to(bars_axes, DOWN, buff=0.12)
        active = largest > 3
        bars = VGroup(*[Line(bars_axes.c2p(i + 0.5, -2), bars_axes.c2p(i + 0.5, np.log10(max(largest[j], 0.01))),
                             color=PICK if active[j] else FLOW, stroke_width=3) for i, j in enumerate(order_p)])
        limit = DashedLine(bars_axes.c2p(0, np.log10(3)), bars_axes.c2p(93, np.log10(3)), color=FORBID, stroke_width=3)
        limit_label = Text("3", font_size=18, color=FORBID, weight="BOLD").next_to(limit, RIGHT, buff=0.08)
        with voice(self, "The bars give the largest c of each parameter, from the largest down, on a log scale. A "
                         "parameter is active when it can move at least one measurement by more than three "
                         "uncertainties."):
            self.play(FadeOut(card), FadeOut(runs), Create(bars_axes), FadeIn(b_y, b_t))
            self.play(LaggedStart(*[Create(b) for b in bars], lag_ratio=0.01), run_time=2)
            self.play(Create(limit), FadeIn(limit_label), FadeIn(eqs[2]))
        top_row = int(DATA["sens_rows"][order_p[0]])
        top_measurement = int(np.argmax(c[order_p[0]]))
        note = VGroup(
            Text(f"{int(active.sum())} of 93 parameters are active.", font_size=22, color=PICK, weight="BOLD"),
            Text("The other 75 stay at their base values.", font_size=20),
            Text(f"Largest: |c| = {largest[order_p[0]]:.1f} for ln k0(Ar) of H + O2 (+M) → HO2", font_size=18),
            Text(f"at 1000 K (parameter row {top_row}), on a measurement at "
                 f"{DATA['meas_T'][top_measurement]:.0f} K.", font_size=18),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.08).next_to(bars_axes, UP, buff=0.25)
        with voice(self, f"{int(active.sum())} of the 93 parameters are active. The other {93 - int(active.sum())} stay "
                         f"at their base values from now on. The strongest is the low pressure rate of H plus O 2 "
                         f"giving H O 2, at 1000 kelvin, with c near {largest[order_p[0]]:.0f}. This reaction ends the "
                         f"chain, and it competes with the branching reaction H plus O 2 giving O plus O H."):
            self.play(FadeIn(note))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S08Landscape(ThreeDScene):
    def construct(self):
        top = tracker("8.1")
        title = question("What does the fit count look like across two of the 18 numbers?")
        self.add_fixed_in_frame_mobjects(top, title)
        lo, hi, base = DATA["low_active"], DATA["high_active"], DATA["published_active"]
        slopes, miss, u = DATA["base_slopes"], DATA["base_miss"], DATA["u_all"]
        x0, x1, y0, y1 = lo[X_INDEX], hi[X_INDEX], lo[Y_INDEX], hi[Y_INDEX]
        z0, z1 = 150, 320
        axes = ThreeDAxes(x_range=[x0, x1, 0.5], y_range=[y0, y1, 0.1], z_range=[z0, z1, 50], x_length=4.6, y_length=4.6,
                          z_length=2.4, axis_config={"color": INK, "stroke_width": 3, "include_ticks": False}, tips=False)
        axes.shift(IN * 1.0)
        self.set_camera_orientation(phi=62 * DEGREES, theta=-58 * DEGREES, zoom=0.75)

        surface = Surface(lambda a, b: axes.c2p(a, b, fit_count(a, b, base, slopes, miss, u)),
                          u_range=[x0, x1], v_range=[y0, y1], resolution=(56, 56), stroke_width=0.3,
                          stroke_color=WHITE, fill_opacity=0.95)
        surface.set_fill_by_value(axes=axes, colorscale=[(FLOW, 180), (ACTOR, 240), (KEEP, 300)], axis=2)
        base_count = int(fit_count(base[X_INDEX], base[Y_INDEX], base, slopes, miss, u))
        dot = Dot3D(axes.c2p(base[X_INDEX], base[Y_INDEX], base_count), radius=0.13, color=PICK)
        stem = DashedLine(axes.c2p(base[X_INDEX], base[Y_INDEX], z0), axes.c2p(base[X_INDEX], base[Y_INDEX], base_count),
                          color=PICK, stroke_width=3)
        legend = VGroup(
            Text("height = measurements that fit", font_size=20, weight="BOLD"),
            Text("linear model at the base point;\nthe other 16 numbers stay at base", font_size=17, color=INK2,
                 line_spacing=1),
            Text("x: ln k0(Ar)  H + O2 (+M) → HO2,\n    1000 K  (ends the chain)", font_size=17, line_spacing=1),
            Text("y: ln k  H + O2 → O + OH,\n    1000 K  (branches the chain)", font_size=17, line_spacing=1),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.12).to_corner(DL, buff=0.3)
        self.add_fixed_in_frame_mobjects(legend)
        with voice(self, "What does the fit count look like? Take two of the 18 active numbers. One axis is the low "
                         "pressure rate of H plus O 2 that ends the chain. The other axis is the reaction H plus O 2 "
                         "giving O plus O H, which branches the chain."):
            self.play(Create(axes), FadeIn(legend))
        with voice(self, "The height of the surface is the number of measurements that fit. We compute it with the "
                         "linear model at the base point, and we hold the other 16 numbers at their base values."):
            self.play(Create(surface), run_time=3)
        grid_x = np.linspace(x0, x1, 160)
        grid_y = np.linspace(y0, y1, 160)
        counts = fit_count(grid_x[None, :], grid_y[:, None], base, slopes, miss, u)
        peak = np.unravel_index(np.argmax(counts), counts.shape)
        base_text = Text(f"base point: {base_count} fit", font_size=22, color=PICK, weight="BOLD")
        peak_text = Text(f"highest point of\nthis slice: {counts.max()} fit", font_size=22, color=KEEP, weight="BOLD",
                         line_spacing=1)
        flat = Text("From above: the steps\nare the edges of the\nmeasurement slabs.", font_size=19, line_spacing=1)
        warn = Text("A slice is not the whole\nspace: the search moves\nall 18 numbers at once.", font_size=19,
                    color=FORBID, line_spacing=1)
        side = VGroup(base_text, peak_text, flat, warn).arrange(DOWN, aligned_edge=LEFT, buff=0.3)
        side.to_corner(DR, buff=0.35)
        self.add_fixed_in_frame_mobjects(base_text)
        with voice(self, f"The base point, in gold, fits {base_count}."):
            self.play(FadeIn(dot), Create(stem), FadeIn(base_text))
        self.begin_ambient_camera_rotation(rate=0.18)
        with voice(self, "As we turn the view, notice the shape. The surface is a staircase of flat terraces. Each "
                         "step up or down is one measurement that enters or leaves its band."):
            self.wait(6)
        self.stop_ambient_camera_rotation()
        peak_dot = Dot3D(axes.c2p(grid_x[peak[1]], grid_y[peak[0]], counts.max()), radius=0.13, color=KEEP)
        self.add_fixed_in_frame_mobjects(peak_text)
        with voice(self, f"The highest point of this slice, in green, fits {counts.max()}."):
            self.play(FadeIn(peak_dot), FadeIn(peak_text))
        with voice(self, "From above, the edges of the terraces are straight lines. Each measurement allows a slab "
                         "between two parallel walls. The fit count at a point is the number of slabs that cover it."):
            self.move_camera(phi=0, theta=-90 * DEGREES, zoom=0.8, run_time=3)
            self.add_fixed_in_frame_mobjects(flat)
            self.play(FadeIn(flat))
        with voice(self, "But a slice is not the whole space. The search moves all 18 numbers at once, and there many "
                         "more measurements can fit together than in any one slice."):
            self.move_camera(phi=70 * DEGREES, theta=20 * DEGREES, zoom=0.75, run_time=4)
            self.add_fixed_in_frame_mobjects(warn)
            self.play(FadeIn(warn))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S09Group(Scene):
    def construct(self):
        top = tracker("8.1")
        self.add(top)
        title = question("What is the largest group of measurements that one point can fit?")
        lo, hi, base = DATA["low_active"], DATA["high_active"], DATA["published_active"]
        slopes, miss, u = DATA["base_slopes"], DATA["base_miss"], DATA["u_all"]
        x0, x1, y0, y1 = lo[X_INDEX], hi[X_INDEX], lo[Y_INDEX], hi[Y_INDEX]
        plane = Axes(x_range=[x0, x1, 1], y_range=[y0, y1, 1], x_length=5.2, y_length=4.2,
                     axis_config={"color": INK, "stroke_width": 3, "include_ticks": False}, tips=False)
        plane.move_to(LEFT * 3.6 + DOWN * 0.7)
        grid_x = np.linspace(x0, x1, 200)
        grid_y = np.linspace(y1, y0, 200)
        counts = fit_count(grid_x[None, :], grid_y[:, None], base, slopes, miss, u)
        image = ImageMobject(heat_image(counts, 170, 310, colours=("#FFFFFF", "#9FD3B5", KEEP)))
        image.stretch_to_fit_width(5.2).stretch_to_fit_height(4.2).move_to(plane.c2p((x0 + x1) / 2, (y0 + y1) / 2))
        frame = Rectangle(width=5.2, height=4.2, color=INK, stroke_width=3).move_to(image)
        x_title = Text("ln k0(Ar)  H + O2 (+M) → HO2, 1000 K", font_size=18).next_to(frame, DOWN, buff=0.12)
        y_title = Text("ln k  H + O2 → O + OH, 1000 K", font_size=18).next_to(frame, UP, buff=0.08, aligned_edge=LEFT)
        with voice(self, "Step 8.1. What is the largest group of measurements that one point can fit? Here is the same "
                         "slice seen from above. Green marks high fit counts."):
            self.play(FadeIn(title))
            self.play(FadeIn(image), Create(frame), FadeIn(x_title, y_title))

        # each measurement is a slab
        edges = VGroup()
        for i in range(len(miss)):
            a, b = slopes[i, X_INDEX], slopes[i, Y_INDEX]
            centre = a * base[X_INDEX] + b * base[Y_INDEX]
            for side in (-1, 1):
                seg = clip_line(a, b, centre + side * u[i] - miss[i], x0, x1, y0, y1)
                if seg:
                    edges.add(Line(plane.c2p(*seg[0]), plane.c2p(*seg[1]), color=ACTOR, stroke_width=0.8,
                                   stroke_opacity=0.2))
        slab_eq = MathTex(r"|\text{miss}_i + S_i \cdot s| \le u_i", font_size=32).move_to(RIGHT * 3.4 + UP * 1.7)
        slab_text = Text(f"Each measurement keeps a slab between two flat walls.\n{len(edges)} walls cross this slice.",
                         font_size=20, line_spacing=1).next_to(slab_eq, DOWN, buff=0.2)
        base_dot = Dot(plane.c2p(base[X_INDEX], base[Y_INDEX]), radius=0.09, color=PICK)
        with voice(self, f"Each measurement keeps a slab, where its miss stays within plus or minus u. In this slice, "
                         f"{len(edges)} slab walls cross the window. The search starts at the base point, in gold."):
            self.play(LaggedStart(*[Create(e) for e in edges], lag_ratio=0.002), FadeIn(slab_eq), FadeIn(slab_text),
                      run_time=3)
            self.play(FadeIn(base_dot, scale=2))

        # the search: a MILP in a trust square
        milp = VGroup(
            MathTex(r"\max_{s,\,y}\ \sum_i y_i,\qquad y_i \in \{0, 1\}", font_size=28),
            MathTex(r"|\text{miss}_i + S_i \cdot s| \le u_i + \text{big}_i\,(1 - y_i)", font_size=28),
            MathTex(r"|s_j| \le \rho,\quad \text{low} \le p + s \le \text{high},\quad G s \le \max(h - G p,\,0)", font_size=28),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.15).next_to(slab_eq, DOWN, buff=0.25)
        card = word_card("y_i = 1", "measurement i must fit after the step;\ny_i = 0 switches its slab off.", 18)
        card.next_to(milp, DOWN, buff=0.2)
        with voice(self, "To find the point inside the most slabs, we solve a mixed integer linear program. Each "
                         "measurement gets a switch, y. When y is one, the measurement must fit after the step. When y "
                         "is zero, a large number switches its slab off. We maximize the number of switches that are "
                         "on, inside the allowed box, and with every law kept."):
            self.play(FadeOut(slab_text))
            self.play(FadeIn(milp), FadeIn(card))
        rho = 0.3
        square = Rectangle(width=plane.c2p(x0 + 2 * rho, y0)[0] - plane.c2p(x0, y0)[0],
                           height=plane.c2p(x0, y0 + 2 * rho)[1] - plane.c2p(x0, y0)[1],
                           color=PICK, stroke_width=3).move_to(base_dot)
        clip = frame.copy()
        square_shown = Intersection(square, clip, color=PICK, stroke_width=3, fill_opacity=0)
        rho_label = Text("trust square, ρ = 0.3", font_size=18, color=PICK).next_to(frame, LEFT, buff=0.1).shift(UP * 1.4)
        rho_label.rotate(PI / 2)
        with voice(self, "The linear model is good only near the current point. So each step stays inside a trust "
                         "square of half width rho, at first 0.3 in the log of k."):
            self.play(Create(square_shown), FadeIn(rho_label))
        self.play(FadeOut(card))

        # the rounds of the search (kept rounds: Burke_H2_group.npz history; the trust square halves after a
        # rejected round: 0.3, 0.15, 0.075, 0.0375, 0.01875, from the run log)
        history = [int(v) for v in DATA["group_history"]]
        rhos = [0.3, 0.3, 0.3, 0.3, 0.3, 0.15, 0.15, 0.15, 0.01875]
        chart = Axes(x_range=[0, 9, 1], y_range=[200, 450, 50], x_length=5.0, y_length=2.2,
                     axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False)
        chart.move_to(RIGHT * 3.5 + DOWN * 2.15)
        c_y = VGroup(*[Text(str(v), font_size=16).next_to(chart.c2p(0, v), LEFT, buff=0.06) for v in (250, 350, 450)])
        c_t = Text("measurements that fit, by direct simulation, after each kept step", font_size=16)
        c_t.next_to(chart, DOWN, buff=0.1)
        bars = VGroup()
        counter = Text(f"{history[0]} fit", font_size=26, color=PICK, weight="BOLD").next_to(chart, UP, buff=0.25)
        rho_now = Text("ρ = 0.3", font_size=22, color=PICK).next_to(counter, RIGHT, buff=0.5)
        with voice(self, "After each step, we simulate all 650 measurements directly. A step is kept only if more "
                         "measurements truly fit."):
            self.play(FadeOut(milp), slab_eq.animate.shift(UP * 0.1), Create(chart), FadeIn(c_y, c_t))
            self.play(FadeIn(counter, rho_now))
        with voice(self, f"The count climbs from {history[0]} to {history[-1]} in {len(history) - 1} kept steps. When "
                         f"a step does not help, the trust square shrinks by half, and the search tries again with a "
                         f"smaller step."):
            for k, (n, r) in enumerate(zip(history, rhos)):
                bar = Rectangle(width=0.4, height=chart.c2p(0, n)[1] - chart.c2p(0, 200)[1], stroke_width=0,
                                fill_color=KEEP if k else ACTOR, fill_opacity=1)
                bar.move_to(chart.c2p(k + 0.5, 200), aligned_edge=DOWN)
                bars.add(bar)
                new_counter = Text(f"{n} fit", font_size=26, color=PICK, weight="BOLD").move_to(counter)
                new_rho = Text(f"ρ = {r:g}", font_size=22, color=PICK).move_to(rho_now, aligned_edge=LEFT)
                self.play(FadeIn(bar, shift=UP * 0.2), Transform(counter, new_counter), Transform(rho_now, new_rho),
                          run_time=0.6)
        start = DATA["start"]
        start_dot = Dot(plane.c2p(start[X_INDEX], start[Y_INDEX]), radius=0.1, color=KEEP)
        path = Arrow(base_dot.get_center(), start_dot.get_center(), buff=0.08, color=PICK, stroke_width=4)
        start_label = Text("start point", font_size=18, color=KEEP, weight="BOLD").next_to(start_dot, RIGHT, buff=0.12)
        with voice(self, "The last kept point is the start point of the walks."):
            self.play(GrowArrow(path), FadeIn(start_dot), FadeIn(start_label), FadeOut(square_shown),
                      FadeOut(rho_label))
        group_ratio = np.abs(DATA["start_miss"]) / DATA["u_group"]
        outside = np.abs(DATA["start_miss_all"]) / DATA["u_all"]
        outside = outside[~DATA["group"]]
        summary = VGroup(
            Text(f"The group: {len(group_ratio)} of 650 measurements on 18 parameters.", font_size=20, color=KEEP,
                 weight="BOLD"),
            Text(f"In the group, |miss| / u runs from {group_ratio.min():.3f} to {group_ratio.max():.3f}.", font_size=18),
            Text(f"Outside the group, every |miss| / u is at least {outside.min():.3f}.", font_size=18),
            Text("The arrow shows only the end points; the search moved all 18 numbers.", font_size=18, color=INK2),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.08).move_to(RIGHT * 3.4 + UP * 1.55)
        if summary.width > 6.6:
            summary.scale_to_fit_width(6.6)
        with voice(self, f"The group is {len(group_ratio)} of the 650 measurements. Inside the group, the worst "
                         f"measurement sits right at the edge of its band. Outside the group, every measurement misses "
                         f"by at least its full uncertainty. The arrow shows only the two end points; the search moved "
                         f"all 18 numbers."):
            self.play(FadeOut(slab_eq), FadeIn(summary))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # why every step is checked by direct simulation
        title = question("Why is each step checked by direct simulation?")
        line = Axes(x_range=[0, 1, 0.25], y_range=[240, 420, 40], x_length=6.6, y_length=4.0,
                    axis_config={"color": INK, "stroke_width": 3, "tick_size": 0.05}, tips=False).move_to(LEFT * 3.0 + DOWN * 0.6)
        l_x = VGroup(*[Text(s, font_size=18).next_to(line.c2p(v, 240), DOWN, buff=0.08)
                       for v, s in ((0, "base point"), (0.5, "halfway"), (1, "start point"))])
        l_y = VGroup(*[Text(str(v), font_size=18).next_to(line.c2p(0, v), LEFT, buff=0.08) for v in (240, 320, 400)])
        l_t = Text("measurements that fit", font_size=20).next_to(line, UP, buff=0.1, aligned_edge=LEFT)
        model = VMobject(color=ACTOR, stroke_width=5).set_points_as_corners(
            [line.c2p(f, n) for f, n in zip(DATA["line_fraction"], DATA["line_count"])])
        line_end = int(DATA["line_count"][-1])
        with voice(self, f"Why is every step checked by direct simulation? Follow the straight line from the base point "
                         f"to the start point. The blue curve is the fit count that the linear model at the base point "
                         f"predicts. At the far end it predicts {line_end}."):
            self.play(FadeIn(title))
            self.play(Create(line), FadeIn(l_x, l_y, l_t))
            self.play(Create(model), run_time=2.5, rate_func=linear)
        direct = Dot(line.c2p(1, len(group_ratio)), radius=0.11, color=KEEP)
        m_label = Text(f"linear model at the base point: {int(DATA['line_count'][-1])}", font_size=20, color=ACTOR)
        m_label.move_to(line.c2p(0.6, 285))
        d_label = Text(f"direct simulation: {len(group_ratio)}", font_size=20, color=KEEP, weight="BOLD")
        d_label.next_to(direct, LEFT, buff=0.2).shift(UP * 0.1)
        with voice(self, f"Direct simulation at the start point gives {len(group_ratio)}. The model is off by "
                         f"{len(group_ratio) - line_end} measurements."):
            self.play(FadeIn(m_label))
            self.play(FadeIn(direct, scale=2), FadeIn(d_label))
        words = actions(["The slopes change as p moves:\neach slab is curved, not flat.",
                         "Each round uses the slopes\nat its own point.",
                         "Each new point is simulated.\nIt is kept only if more fit."],
                        size=20, width=5.0).next_to(line, RIGHT, buff=0.5)
        with voice(self, "The reason is that the slopes change as the point moves, so each slab is curved, not flat. "
                         "So each round uses the slopes at its own point, and each new point is simulated. A point is "
                         "kept only when more measurements truly fit."):
            self.play(FadeIn(words))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])
