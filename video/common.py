"""Shared style, data and layout of the k_ranges video (Manim Community 0.22).

The colours keep one meaning in every scene (Prosper Storyboard roles):
  INK        text, axes, the allowed box;
  FORBID     a law, a point that does not fit, a removed point;
  KEEP       a point that fits, the feasible set, a verified range;
  PICK       the walk, the current point, the corners;
  FLOW       neutral arrows and guide lines;
  ACTOR      the measurements (their slabs and bars).
The mechanisms keep the colours of the report figures: Burke H2 blue, Glarborg 2018 sky, GRI-Mech 3.0 black.
"""
import hashlib
import json
import subprocess
import wave
from contextlib import contextmanager
from pathlib import Path

import numpy as np
from manim import (BLACK, DOWN, LEFT, RIGHT, UL, UP, WHITE, Circle, FadeIn, FadeOut, Line, MathTex, Rectangle,
                   RoundedRectangle, Tex, Text, VGroup, config)

DATA = dict(np.load(Path(__file__).resolve().parent / "data" / "video_data.npz"))

config.background_color = WHITE

INK = "#1F2933"
INK2 = "#4A5866"
PANEL = "#EEF2F4"
FORBID = "#C2410C"
KEEP = "#1F7A4D"
PICK = "#B7791F"
FLOW = "#7B8794"
ACTOR = "#2F6F8F"
BURKE = "#0072B2"
GLARBORG = "#2F7FB0"
GLARBORG_FILL = "#56B4E9"
GRI = "#000000"

SANS = "Helvetica Neue"
SERIF = "Georgia"

Text.set_default(color=INK, font=SANS)
MathTex.set_default(color=INK)
Tex.set_default(color=INK)

STEPS = [("1", "measurements"), ("2", "cores"), ("3", "ATcT"), ("4", "parameter space"), ("5", "one simulation"),
         ("6", "fit test"), ("7", "sensitivities"), ("8.1", "group"), ("8.2", "walks"), ("9", "verified range"),
         ("9.2", "widening")]

ACTIVE_NAMES = [
    r"\ln k\;\mathrm{H{+}H_2O_2},\,1000\,\mathrm{K}", r"\ln k\;\mathrm{H{+}H_2O_2},\,1437\,\mathrm{K}",
    r"\ln k\;\mathrm{H{+}HO_2{\to}2OH},\,1000", r"\ln k\;\mathrm{H{+}HO_2{\to}2OH},\,1437",
    r"F_\mathrm{cent}\;\mathrm{H{+}O_2},\,1000", r"F_\mathrm{cent}\;\mathrm{H{+}O_2},\,1437",
    r"\ln k_0(\mathrm{Ar})\;\mathrm{H{+}O_2},\,1000", r"\ln k_0(\mathrm{Ar})\;\mathrm{H{+}O_2},\,1437",
    r"\ln k_0(\mathrm{Ar})\;\mathrm{H{+}O_2},\,2554", r"\ln k_0(\mathrm{H_2})/k_0(\mathrm{Ar})",
    r"\ln k_0(\mathrm{H_2O})/k_0(\mathrm{Ar})", r"\ln k_0(\mathrm{N_2})/k_0(\mathrm{Ar})",
    r"\ln k_0(\mathrm{O_2})/k_0(\mathrm{Ar})", r"\ln k\;\mathrm{H{+}O_2{\to}O{+}OH},\,1000",
    r"\ln k\;\mathrm{H{+}O_2{\to}O{+}OH},\,1437", r"\ln k\;\mathrm{H_2{+}O{\to}H{+}OH},\,1000",
    r"\ln k_0(\mathrm{Ar})\;\mathrm{H_2O_2{\to}2OH},\,1000", r"\ln k\;\mathrm{HO_2{+}O},\,1000"]


# The narration: the macOS voice, its speed in words per minute, and the folder of the spoken files and transcripts.
VOICE = "Samantha"
VOICE_RATE = 168
VOICE_DIR = Path(__file__).resolve().parent / "media" / "voice"
_TRANSCRIPTS_STARTED = set()


def speech(text):
    """Return the path of a spoken file of the text and its length in seconds.

    The macOS command say makes the file once; later calls with the same text, voice and speed reuse it."""
    VOICE_DIR.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha1(f"{VOICE}|{VOICE_RATE}|{text}".encode()).hexdigest()[:16]
    path = VOICE_DIR / f"{key}.wav"
    if not path.exists():
        aiff = path.with_suffix(".aiff")
        subprocess.run(["say", "-v", VOICE, "-r", str(VOICE_RATE), "-o", str(aiff), text], check=True)
        subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-i", str(aiff), "-ar", "48000", "-ac", "1", str(path)],
                       check=True)
        aiff.unlink()
    with wave.open(str(path)) as sound:
        return path, sound.getnframes() / sound.getframerate()


@contextmanager
def voice(scene, text, pause=0.5):
    """Speak the text while the animations inside the block play.

    The voice starts with the block. When the animations end before the voice, the scene waits for the voice and
    a short pause, so that the words and the pictures stay together. Each line goes to the transcript of the scene
    (media/voice/<scene>.jsonl) with its start time, for the subtitles."""
    path, duration = speech(text)
    start = scene.renderer.time
    scene.add_sound(str(path))
    name = type(scene).__name__
    transcript = VOICE_DIR / f"{name}.jsonl"
    with open(transcript, "a" if name in _TRANSCRIPTS_STARTED else "w") as handle:
        handle.write(json.dumps({"start": start, "duration": duration, "text": text}) + "\n")
    _TRANSCRIPTS_STARTED.add(name)
    yield duration
    left = start + duration + pause - scene.renderer.time
    if left > 0:
        scene.wait(left)


def tracker(current):
    """Return the row of step chips at the top of the frame, with the current step marked."""
    chips = VGroup()
    index = [s for s, _ in STEPS].index(current) if current else -1
    for i, (number, name) in enumerate(STEPS):
        done, now = i < index, i == index
        box = RoundedRectangle(width=1.18, height=0.44, corner_radius=0.08, stroke_width=2,
                               stroke_color=PICK if now else FLOW, fill_color=PICK if now else (PANEL if done else WHITE),
                               fill_opacity=1)
        label = Text(f"{number} {name}", font_size=12, color=WHITE if now else (INK if done else INK2),
                     weight="BOLD" if now else "NORMAL")
        if label.width > 1.08:
            label.scale_to_fit_width(1.08)
        chips.add(VGroup(box, label.move_to(box)))
    chips.arrange(RIGHT, buff=0.06).to_edge(UP, buff=0.12)
    return chips


def question(text, size=34):
    """Return the scene title: the question that the step answers."""
    title = Text(text, font=SERIF, font_size=size, color=INK, weight="BOLD")
    if title.width > 13.4:
        title.scale_to_fit_width(13.4)
    return title.next_to(tracker("1"), DOWN, buff=0.22)


def actions(lines, size=24, width=13.4):
    """Return numbered actions as a block of short sentences."""
    rows = VGroup()
    for i, line in enumerate(lines, 1):
        number = VGroup(Circle(radius=0.19, color=PICK, fill_color=PICK, fill_opacity=1, stroke_width=0),
                        Text(str(i), font_size=18, color=WHITE, weight="BOLD"))
        number[1].move_to(number[0])
        text = Text(line, font_size=size, color=INK)
        if text.width > width - 0.6:
            text.scale_to_fit_width(width - 0.6)
        rows.add(VGroup(number, text).arrange(RIGHT, buff=0.18))
    return rows.arrange(DOWN, aligned_edge=LEFT, buff=0.14)


def caption(text, size=24):
    """Return one line of caption at the bottom of the frame."""
    line = Text(text, font_size=size, color=INK)
    if line.width > 13.4:
        line.scale_to_fit_width(13.4)
    return line.to_edge(DOWN, buff=0.25)


def word_card(term, meaning, size=22):
    """Return a 'new word' card: the term in bold and its meaning in one sentence."""
    head = Text(term, font_size=size + 2, weight="BOLD", color=PICK)
    body = Text(meaning, font_size=size, color=INK)
    content = VGroup(head, body).arrange(DOWN, aligned_edge=LEFT, buff=0.08)
    panel = RoundedRectangle(width=content.width + 0.4, height=content.height + 0.3, corner_radius=0.1,
                             fill_color=PANEL, fill_opacity=1, stroke_color=FLOW, stroke_width=1.5)
    return VGroup(panel, content.move_to(panel))


def clip_line(a, b, c, x0, x1, y0, y1):
    """Return the two end points of the line a x + b y = c inside the rectangle [x0, x1] x [y0, y1], or None."""
    points = []
    if abs(b) > 1e-12:
        for x in (x0, x1):
            y = (c - a * x) / b
            if y0 - 1e-9 <= y <= y1 + 1e-9:
                points.append((x, y))
    if abs(a) > 1e-12:
        for y in (y0, y1):
            x = (c - b * y) / a
            if x0 - 1e-9 <= x <= x1 + 1e-9:
                points.append((x, y))
    unique = []
    for p in points:
        if all(abs(p[0] - q[0]) + abs(p[1] - q[1]) > 1e-9 for q in unique):
            unique.append(p)
    return unique[:2] if len(unique) >= 2 else None


def clip_polygon(polygon, a, b, c):
    """Return the part of a convex polygon (list of (x, y)) on the side a x + b y <= c (Sutherland-Hodgman)."""
    out = []
    n = len(polygon)
    for i in range(n):
        p, q = polygon[i], polygon[(i + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if fp * fq < 0:
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def band_polygon(a, b, low, high, x0, x1, y0, y1):
    """Return the polygon of the band low <= a x + b y <= high inside the rectangle, or an empty list."""
    box = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    part = clip_polygon(box, a, b, high)
    return clip_polygon(part, -a, -b, -low) if part else []
