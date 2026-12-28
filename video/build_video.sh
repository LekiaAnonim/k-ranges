#!/bin/zsh
# Render every scene of the k_ranges video at 1920 x 1080, 30 frames per second, and join them into
# video/k_ranges_method.mp4. Run from the k_ranges folder:  zsh video/build_video.sh
# Set ONLY="S05Simulation S09Group" to render only these scenes and join them with the earlier renders.
# The scenes read video/data/video_data.npz; make it first with:  python -m video.prepare_data  (ratecamp environment).
MANIM=${MANIM:-/opt/anaconda3/envs/video/bin/manim}
MEDIA=${MEDIA:-video/media}
SCENES=(
  scenes_a.py:S00Intro scenes_a.py:S01Measurements scenes_a.py:S02Cores
  scenes_b.py:S03Parameters scenes_b.py:S04Laws
  scenes_c.py:S05Simulation scenes_c.py:S06FitTest scenes_c.py:S07Sensitivities scenes_c.py:S08Landscape
  scenes_c.py:S09Group
  scenes_d.py:S10Walks scenes_d.py:S11WalkRound scenes_d.py:S12Sheet
  scenes_e.py:S13Verified scenes_e.py:S14Widening scenes_e.py:S15Summary
)
LIST=$MEDIA/concat.txt
mkdir -p $MEDIA
: > $LIST
for item in $SCENES; do
  file=${item%%:*}; scene=${item##*:}
  if [[ -n $ONLY && " $ONLY " != *" $scene "* ]]; then
    echo "file '$PWD/$MEDIA/videos/${file%.py}/1080p30/$scene.mp4'" >> $LIST; continue
  fi
  if nice -n 15 $MANIM -r 1920,1080 --frame_rate 30 --disable_caching --media_dir $MEDIA video/$file $scene; then
    echo "rendered $scene"
  else
    echo "FAILED $scene"
  fi
  echo "file '$PWD/$MEDIA/videos/${file%.py}/1080p30/$scene.mp4'" >> $LIST
done
# Join the scenes. The video is copied; the narration is encoded again as one AAC track, so that small gaps between
# the scene files do not shift the voice. The subtitles of the narration go in as a track that the viewer can switch on.
ffmpeg -loglevel error -y -f concat -safe 0 -i $LIST -c:v copy -c:a aac -b:a 160k -ar 48000 $MEDIA/joined.mp4
/opt/anaconda3/envs/video/bin/python video/make_subtitles.py
ffmpeg -loglevel error -y -i $MEDIA/joined.mp4 -i video/k_ranges_method.srt -map 0 -map 1 -c copy -c:s mov_text \
  -metadata:s:s:0 language=eng video/k_ranges_method.mp4
ffprobe -v error -show_entries format=duration -of csv=p=0 video/k_ranges_method.mp4
