# The k_ranges method video

This folder makes a narrated video that shows the method of k_ranges from the measurements to the widened
verified ranges. The example is Burke H2 in the physical run with the laws A1 to A3 (`results_physical_laws`).
The widening scene uses the laptop test with law A4 (`results_physical_a4_old_limit`), because the cluster run did not
widen any range.

## Build

1. Collect the numbers (ratecamp environment, from the k_ranges folder):

   ```
   python -m video.prepare_data
   ```

   The script reads the result files and Cantera, and writes `video/data/video_data.npz`.
   It prints two values to compare with the run: the simulated delay of the first measurement (the run log gives
   72.56 µs) and ln k of H + O2 = O + OH at 1000 K (the run gives 24.5832).
2. Render and join the scenes (Manim Community 0.22 in the `video` environment):

   ```
   zsh video/build_video.sh
   ```

   The result is `video/k_ranges_method.mp4` at 1920 x 1080 and 30 frames per second, with the narration as an AAC
   track and the subtitles as a track that the viewer can switch on. The subtitles are also in
   `video/k_ranges_method.srt`.

## Narration

- The text of the narration is in the scene files, in the `with voice(self, "..."):` blocks. The voice starts with
  the block. When the animations of the block end before the voice, the scene waits for the voice and a pause of
  0.5 s. Thus a longer text makes the scene longer, and the pictures stay with the words.
- The macOS command `say` speaks the text (`VOICE` and `VOICE_RATE` in `common.py`; now Samantha at 168 words per
  minute). The spoken files go to `media/voice/`, with a name from the text, the voice and the speed. Thus a scene
  that renders again makes only the files of a changed text.
- Numbers in the narration come from the same data as the numbers on the screen (f-strings on `DATA`).
- Each scene writes `media/voice/<scene>.jsonl` (start, length and text of each block). `make_subtitles.py` makes the
  subtitles from these files.

## Scenes

| File | Scene | What it shows |
|---|---|---|
| scenes_a.py | S00Intro | The question and the steps |
| | S01Measurements | The 650 measured delays and the 136 delays that are left out |
| | S02Cores | The reactions of each core, and the ATcT enthalpies |
| scenes_b.py | S03Parameters | How three numbers at anchor temperatures set a rate curve, and the allowed box |
| | S04Laws | The collision limit, each law as a flat cut of the box, the base point |
| scenes_c.py | S05Simulation | One shock-tube simulation, the miss and the fit test |
| | S06FitTest | The fit test of all 650 measurements at the base point |
| | S07Sensitivities | The matrix of linear changes and the 18 active numbers |
| | S08Landscape | The fit count over two numbers as a 3-D surface (linear model) |
| | S09Group | The measurement slabs, the MILP search and the group of 414 |
| scenes_d.py | S10Walks | The 36 walks in three of the 18 numbers, with a zoom and camera turns |
| | S11WalkRound | One round of a walk: the trust box, the two LPs and the bisection |
| | S12Sheet | The thin sheet on which the group fits (singular directions) |
| scenes_e.py | S13Verified | The verified ranges as shadows of the checked points |
| | S14Widening | The widening of two limits in the laptop test |
| | S15Summary | From 786 delays to 18 verified ranges |

## Limits of the pictures

- A picture shows two or three of the 18 numbers. The other numbers either stay at one point (a slice) or are
  hidden (a projection). Each scene says which one it uses.
- The landscape and the slabs use the linear model at one point. The run checks every kept point by direct
  simulation.
- The walk paths are rebuilt from the order of the simulations in the walk files: a call of 36 points is a slope
  evaluation around an accepted point, and a call of one point is a trial point.
