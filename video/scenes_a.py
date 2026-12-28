"""Scenes 0-2: the question, step 1 (the measurements), steps 2 and 3 (the cores and the ATcT enthalpies).

The narration sits in the voice blocks: the voice starts with the block, and the scene waits for it at the end."""
import numpy as np
from manim import *

from video.common import *


class S00Intro(Scene):
    def construct(self):
        title = Text("Which rate constants agree with every\nshock-tube measurement and with physics?",
                     font=SERIF, font_size=40, weight="BOLD", line_spacing=1.1)
        sub = Text("k_ranges, steps 1 to 9.2, shown with the real numbers of Burke H2", font_size=28, color=INK2)
        VGroup(title, sub).arrange(DOWN, buff=0.4).move_to(UP * 2.1)
        with voice(self, "This video shows the k ranges method. It asks one question. Which rate constants agree "
                         "with every shock tube measurement, and with the laws of physics? Every number you see comes "
                         "from the real run of the Burke hydrogen mechanism."):
            self.play(FadeIn(title, shift=UP * 0.3), run_time=1.5)
            self.play(FadeIn(sub), run_time=1)

        chips = tracker(None).scale_to_fit_width(13.6).move_to(UP * 0.3)
        with voice(self, "The method has eleven steps, shown in the bar at the top of each scene. We collect the "
                         "measurements. We put the mechanisms on the same reactions and the same thermochemistry. We "
                         "define the space of rate parameters. Then we simulate, test the fit, and find the parameters "
                         "that matter. Last, we find the largest group of measurements that one point can fit, walk to "
                         "the edges of that group, and check every edge by simulation."):
            self.play(LaggedStart(*[FadeIn(c, shift=RIGHT * 0.2) for c in chips], lag_ratio=0.12), run_time=3)
        goal = actions([
            "A mechanism predicts each ignition delay from its rate constants.",
            "No published mechanism fits all 650 delays within their uncertainty.",
            "We find the largest set of delays that one choice of rate constants can fit.",
            "Then we measure how far each rate constant can move, with every law of physics kept.",
        ], size=24).next_to(chips, DOWN, buff=0.5)
        with voice(self, "Here is the problem. A mechanism predicts each ignition delay from its rate constants. No "
                         "published mechanism fits all 650 delays within their uncertainty. So first we find the "
                         "largest set of delays that one choice of rate constants can fit. Then we measure how far "
                         "each rate constant can move while that set still fits, and while every law of physics "
                         "holds."):
            self.play(LaggedStart(*[FadeIn(r, shift=UP * 0.15) for r in goal], lag_ratio=0.6), run_time=5)
        self.wait(1)
        self.play(FadeOut(VGroup(title, sub, chips, goal)))


class S01Measurements(Scene):
    def construct(self):
        top = tracker("1")
        title = question("Which measured delays do we compare with?")
        self.add(top)
        Y0 = -5.6
        axes = Axes(x_range=[0.38, 1.22, 0.1], y_range=[0, 7.4, 1], x_length=7.4, y_length=4.4,
                    axis_config={"color": INK, "stroke_width": 3, "include_ticks": True, "tick_size": 0.06},
                    tips=False).move_to(LEFT * 2.3 + DOWN * 0.45)
        x_labels = VGroup(*[Text(f"{v:.1f}", font_size=20).next_to(axes.c2p(v, 0), DOWN, buff=0.12)
                            for v in (0.4, 0.6, 0.8, 1.0, 1.2)])
        y_ticks = {-5: "10 µs", -4: "100 µs", -3: "1 ms", -2: "10 ms", -1: "0.1 s", 0: "1 s", 1: "10 s"}
        y_labels = VGroup(*[Text(t, font_size=20).next_to(axes.c2p(0.38, v - Y0), LEFT, buff=0.12)
                            for v, t in y_ticks.items()])
        x_title = Text("1000 / T  (1/K)", font_size=24).next_to(axes, DOWN, buff=0.5)
        y_title = Text("ignition delay τ", font_size=24).next_to(axes, UP, buff=0.15, aligned_edge=LEFT)
        with voice(self, "Step one. Which measured delays do we compare with? The plot shows ignition delay against "
                         "one thousand over the temperature. Hot experiments are on the left, and cooler ones are on "
                         "the right."):
            self.play(FadeIn(title))
            self.play(Create(axes), FadeIn(x_labels, y_labels, x_title, y_title), run_time=1.5)

        kept = VGroup(*[Dot(axes.c2p(1000 / t, np.log10(tau) - Y0), radius=0.035, color=ACTOR)
                        for t, tau in zip(DATA["meas_T"], DATA["meas_tau"])])
        left = VGroup(*[Dot(axes.c2p(1000 / t, np.log10(tau) - Y0), radius=0.035, color=ACTOR)
                        for t, tau in zip(DATA["left_T"], DATA["left_tau"])])
        n_all = len(DATA["meas_T"]) + len(DATA["left_T"])
        count = Text("786 shock-tube delays\nfrom 54 files", font_size=22, line_spacing=1)
        count.move_to(RIGHT * 2.3 + UP * 1.75, aligned_edge=LEFT)
        with voice(self, f"Each dot is one delay measured in a shock tube. We read {n_all} delays from 54 data files."):
            self.play(LaggedStart(*[FadeIn(d) for d in [*kept, *left]], lag_ratio=0.002), FadeIn(count), run_time=3)
        left_text = Text("136 left out:\n129 below 1000 K with no\npressure-rise data,\n7 with a misprint",
                         font_size=20, color=FORBID, line_spacing=1).next_to(count, DOWN, buff=0.3, aligned_edge=LEFT)
        with voice(self, f"We leave out {len(DATA['left_T'])} of them. 129 are below 1000 kelvin. There the pressure "
                         "rises during the delay, and the files give no data on that rise. We do not invent a "
                         "correction for it. Seven more delays have a misprint in their file."):
            self.play(left.animate.set_color(FORBID), FadeIn(left_text), run_time=1.5)
            self.wait(1)
            self.play(FadeOut(left), run_time=1.2)
        kept_text = Text("650 kept, 16 sources\n1000 to 2554 K, 0.23 to 87 atm", font_size=20, color=KEEP,
                         line_spacing=1).next_to(left_text, DOWN, buff=0.3, aligned_edge=LEFT)
        with voice(self, f"{len(DATA['meas_T'])} delays remain, from 16 sources. They cover 1000 to 2554 kelvin, and "
                         "0.23 to 87 atmospheres."):
            self.play(FadeIn(kept_text))

        # the uncertainty of each delay: a bar of +-u around ln tau
        bars = VGroup()
        rng = np.random.default_rng(3)
        for i in rng.choice(len(DATA["meas_T"]), 40, replace=False):
            x = 1000 / DATA["meas_T"][i]
            y = np.log10(DATA["meas_tau"][i])
            du = DATA["meas_u"][i] / np.log(10)
            bars.add(Line(axes.c2p(x, y - du - Y0), axes.c2p(x, y + du - Y0), color=INK, stroke_width=2))
        eq = MathTex(r"u_i = \ln(1 + 2\sigma_i)", font_size=36).next_to(kept_text, DOWN, buff=0.3, aligned_edge=LEFT)
        note = Text("σ: relative standard deviation of the delay", font_size=18, color=INK2).next_to(
            eq, DOWN, buff=0.12, aligned_edge=LEFT)
        with voice(self, "Every delay has an uncertainty. The files give sigma, the relative standard deviation of "
                         "the delay. We turn it into a band on the log of the delay. The half width of the band is u, "
                         "the log of one plus two sigma. The black bars show this band for forty of the delays."):
            self.play(Create(bars), Write(eq), FadeIn(note), run_time=2)
        rule = Text("A prediction fits a delay when |ln τ_sim − ln τ_meas| ≤ u", font_size=26, weight="BOLD")
        rule.to_edge(DOWN, buff=0.12).scale(0.9)
        with voice(self, "This gives the one test that the whole method uses. A prediction fits a measurement when the "
                         "log of the simulated delay is within u of the log of the measured delay."):
            self.play(FadeIn(rule))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])


class S02Cores(Scene):
    def construct(self):
        top = tracker("2")
        self.add(top)
        title = question("Which reactions can the measured mixtures reach?")
        names = ["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"]
        colours = [BURKE, GLARBORG, GRI]
        boxes = VGroup()
        for name, count, colour in zip(names, DATA["core_counts"], colours):
            box = RoundedRectangle(width=3.3, height=1.1, corner_radius=0.12, stroke_color=colour, stroke_width=4)
            label = VGroup(Text(name, font_size=26, weight="BOLD", color=colour),
                           Text(f"{count} core reactions", font_size=22)).arrange(DOWN, buff=0.08).move_to(box)
            boxes.add(VGroup(box, label))
        boxes.arrange(DOWN, buff=0.35).to_edge(LEFT, buff=0.6).shift(DOWN * 0.4)
        c = [int(v) for v in DATA["core_counts"]]
        with voice(self, f"Step two. Which reactions can the measured mixtures reach? We compare three mechanisms: "
                         f"Burke H 2, Glarborg 2018, and G R I Mech 3.0. Their hydrogen and oxygen cores have "
                         f"{c[0]}, {c[1]} and {c[2]} reactions."):
            self.play(FadeIn(title))
            self.play(LaggedStart(*[FadeIn(b, shift=RIGHT * 0.3) for b in boxes], lag_ratio=0.3), run_time=2)
        species = Text("10 species:  H  H2  O  OH  H2O  O2  HO2  H2O2  N2  Ar", font_size=24, weight="BOLD")
        keys = DATA["core_keys"]
        key_texts = VGroup(*[Text(str(k), font_size=18) for k in keys])
        columns = VGroup(VGroup(*key_texts[:10]).arrange(DOWN, aligned_edge=LEFT, buff=0.09),
                         VGroup(*key_texts[10:]).arrange(DOWN, aligned_edge=LEFT, buff=0.09)).arrange(RIGHT, buff=0.6,
                                                                                                        aligned_edge=UP)
        right = VGroup(species, Text("20 shared reaction keys", font_size=24, color=PICK, weight="BOLD"),
                       columns).arrange(DOWN, buff=0.22).to_edge(RIGHT, buff=0.5).shift(DOWN * 0.35)
        arrows = VGroup(*[Arrow(b.get_right(), right.get_left() + DOWN * 0.3, color=FLOW, stroke_width=3,
                                buff=0.15) for b in boxes])
        with voice(self, "The measured mixtures contain only ten species: hydrogen, oxygen and their compounds, with "
                         "nitrogen and argon as bath gases. So only the reactions among these species can change a "
                         "predicted delay. The rest of a large mechanism, such as the carbon chemistry of G R I Mech, "
                         "plays no part."):
            self.play(GrowArrow(arrows[0]), GrowArrow(arrows[1]), GrowArrow(arrows[2]), FadeIn(species))
        line = caption("Each reaction gets one key in all mechanisms. Thus one point of the space means the same "
                       "reaction in each.", 22)
        with voice(self, f"We match the reactions of the three mechanisms by their species and direction. "
                         f"{len(keys)} reaction keys are shared. One key names the same reaction in every mechanism. "
                         f"Thus one point of the parameter space means the same chemistry in each mechanism."):
            self.play(FadeIn(right[1]), LaggedStart(*[FadeIn(k) for k in key_texts], lag_ratio=0.08), run_time=3)
            self.play(FadeIn(line))
        self.play(*[FadeOut(m) for m in self.mobjects if m is not top])

        # step 3: the ATcT enthalpies
        top3 = tracker("3")
        title = question("Do all mechanisms use the same enthalpies of formation?")
        changes = DATA["thermo_changes"]
        shown = ["H", "O", "OH", "HO2", "H2O", "H2O2"]
        axes = Axes(x_range=[0, len(shown), 1], y_range=[-2, 1, 0.5], x_length=7.6, y_length=4,
                    axis_config={"color": INK, "stroke_width": 3, "include_ticks": False}, tips=False)
        axes.move_to(LEFT * 2.4 + DOWN * 0.7)
        y_labels = VGroup(*[Text(f"{v:+.1f}" if v else "0", font_size=20).next_to(axes.c2p(0, v), LEFT, buff=0.1)
                            for v in (-2, -1, 0, 1)])
        y_title = Text("ATcT − own ΔfH (kJ/mol)", font_size=22).next_to(axes, UP, buff=0.2, aligned_edge=LEFT)
        bars = VGroup()
        for i, s in enumerate(shown):
            for j, (name, colour) in enumerate(zip(["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"], colours)):
                value = float(changes[(changes[:, 0] == name) & (changes[:, 1] == s)][0, 2])
                x = i + 0.2 + 0.3 * j
                bar = Rectangle(width=0.26 * axes.x_length / len(shown), height=max(abs(value) * axes.y_length / 3, 0.01),
                                fill_color=colour, fill_opacity=0.9 if colour != GRI else 0.85, stroke_width=0)
                bar.move_to(axes.c2p(x + 0.13, value / 2))
                bars.add(bar)
            bars.add(Text(s, font_size=22).next_to(axes.c2p(i + 0.5, -2), DOWN, buff=0.1))
        legend = VGroup(*[VGroup(Square(0.25, fill_color=c, fill_opacity=0.9, stroke_width=0), Text(n, font_size=20))
                          .arrange(RIGHT, buff=0.12) for n, c in zip(["Burke H2", "Glarborg 2018", "GRI-Mech 3.0"],
                                                                       colours)]).arrange(DOWN, aligned_edge=LEFT)
        legend.move_to(RIGHT * 2.4 + UP * 1.2, aligned_edge=LEFT)
        values = changes[:, 2].astype(float)
        largest = int(np.argmax(np.abs(values)))
        second = float(np.sort(np.abs(values))[-2])
        with voice(self, "Step three. Do all mechanisms use the same enthalpies of formation? They do not. Each bar is "
                         "the change from the mechanism's own enthalpy of formation to the value of the Active "
                         "Thermochemical Tables, A T c T."):
            self.play(Transform(top, top3))
            self.play(FadeIn(title))
            self.play(Create(axes), FadeIn(y_labels, y_title, legend))
        with voice(self, f"The largest change is for O H in G R I Mech: {values[largest]:.1f} kilojoules per mole. "
                         f"Every other change is below {np.ceil(second * 10) / 10:.1f}. The changes are small, but a reverse rate depends "
                         f"on them through an exponential."):
            self.play(LaggedStart(*[GrowFromEdge(b, DOWN) if isinstance(b, Rectangle) else FadeIn(b) for b in bars],
                                  lag_ratio=0.05), run_time=3)
        why = actions(["Each species gets the ATcT ΔfH.", "Only a6 of NASA-7 moves.",
                       "Then k / Kc agrees between mechanisms."], size=20, width=4.6)
        why.next_to(legend, DOWN, buff=0.5, aligned_edge=LEFT)
        with voice(self, "So every species gets the A T c T enthalpy. Only the constant a 6 of the NASA polynomials "
                         "moves, so heat capacity and entropy stay as published. Then the equilibrium constant is the "
                         "same in every mechanism, and a reverse rate, k divided by K c, means the same thing in each."):
            self.play(FadeIn(why))
        self.wait(1)
        self.play(*[FadeOut(m) for m in self.mobjects])
