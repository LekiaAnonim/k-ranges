"""Write the subtitles of the joined video (video/k_ranges_method.srt) from the narration transcripts.

Each scene writes media/voice/<scene>.jsonl while it renders: one line for each spoken block, with the start time of
the block in the scene, the length of the voice and the text. This script reads the scene list of the join
(media/concat.txt), adds the length of the earlier scene files to each start time, and splits each block into
sentences. The time of a block goes to its sentences in proportion to their length in characters.

Run from the k_ranges folder:  python video/make_subtitles.py
"""
import json
import re
import subprocess
from pathlib import Path

VIDEO = Path(__file__).resolve().parent
MEDIA = VIDEO / "media"


def length_of(movie):
    """Return the length of a movie file in seconds (ffprobe)."""
    out = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(movie)],
                         check=True, capture_output=True, text=True).stdout
    return float(out.strip())


def stamp(seconds):
    """Return a time in the SubRip form hours:minutes:seconds,milliseconds."""
    ms = int(round(seconds * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def main():
    cues = []
    offset = 0.0
    for line in (MEDIA / "concat.txt").read_text().splitlines():
        movie = Path(line.split("'")[1])
        transcript = MEDIA / "voice" / f"{movie.stem}.jsonl"
        if transcript.exists():
            for block in map(json.loads, transcript.read_text().splitlines()):
                sentences = [s for s in re.split(r"(?<=[.?!])\s+", block["text"].strip()) if s]
                total = sum(len(s) for s in sentences)
                start = offset + block["start"]
                for sentence in sentences:
                    end = start + block["duration"] * len(sentence) / total
                    cues.append((start, end, sentence))
                    start = end
        offset += length_of(movie)
    text = "".join(f"{k}\n{stamp(a)} --> {stamp(b)}\n{s}\n\n" for k, (a, b, s) in enumerate(cues, 1))
    (VIDEO / "k_ranges_method.srt").write_text(text)
    print(f"{len(cues)} subtitles, {offset:.1f} s")


if __name__ == "__main__":
    main()
