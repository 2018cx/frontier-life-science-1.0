# Frontier Life Science Bench — 82-second film

A code-rendered promotional film for **Frontier Life Science Bench 1.0 Seed**.

- **Runtime:** 82 s
- **Canvas:** 1920 × 1080, 30 fps
- **Language:** English on-screen / Chinese narration
- **Voice:** 2× (the 1× original is kept as `*_1x_*.mp4`)
- **Visual language:** paper, ink, teal, orange; no stock footage, no generated video model
- **Data source:** `../reward-v2-results.json`

## Watch

- `frontier-life-science-1.0-seed_1080p.mp4` — 1080p web encode, **2× narration** (≈10 MB)
- `frontier-life-science-1.0-seed_720p.mp4` — 720p web encode, **2× narration** (≈3 MB)
- `frontier-life-science-1.0-seed_1x_1080p.mp4` / `_1x_720p.mp4` — original 1× narration
- `poster.png` — 1920 × 1080 end-card poster
- `index.html` — standalone film page, published at `/video/`

The 180 MB ProRes-like master (`*_master.mp4`) and the intermediate chunks are
intentionally not committed.

## Rebuild

Requires Python 3 with Pillow and numpy, plus `ffmpeg` on `PATH`.

```bash
cd docs/video

# 1. Optional: regenerate the 18 narration lines (macOS `say`, Reed voice)
#    The committed WAVs are already trimmed, compressed and loudness-normalised.

# 2. Synthesize the score and mix narration (1×)
python3 make_audio.py

# 2b. 2× narration: time-stretch the 1× WAVs, keep the 82 s picture
#     (already committed under audio/vo/reed_2x/)
VO_DIR="$PWD/audio/vo/reed_2x" MIX_NAME=final_mix_2x python3 make_audio.py

# 3. Render four chunks
python3 render.py --start 0  --end 21 --out chunk_00.mp4 --crf 18
python3 render.py --start 21 --end 42 --out chunk_01.mp4 --crf 18
python3 render.py --start 42 --end 63 --out chunk_02.mp4 --crf 18
python3 render.py --start 63 --end 82 --out chunk_03.mp4 --crf 18

# 4. Concatenate and mux
printf "file 'chunk_00.mp4'\nfile 'chunk_01.mp4'\nfile 'chunk_02.mp4'\nfile 'chunk_03.mp4'\n" > concat.txt
ffmpeg -f concat -safe 0 -i concat.txt -c copy -fflags +genpts silent.mp4
ffmpeg -i silent.mp4 -i audio/final_mix_mastered.wav \
  -c:v copy -c:a aac -b:a 192k -shortest -movflags +faststart master.mp4

# For the 2× cut, use audio/final_mix_2x_mastered.wav instead.

# 5. Web encodes
ffmpeg -i master.mp4 -c:v libx264 -preset slow -crf 23 -pix_fmt yuv420p \
  -c:a aac -b:a 160k -movflags +faststart frontier-life-science-1.0-seed_1080p.mp4
ffmpeg -i master.mp4 -vf "scale=1280:720:flags=lanczos" -c:v libx264 -preset slow \
  -crf 23 -pix_fmt yuv420p -c:a aac -b:a 160k -movflags +faststart \
  frontier-life-science-1.0-seed_720p.mp4
```

Preview single frames without encoding:

```bash
python3 render.py --preview 3,18,38,48,66,78 --out previews
```

## Structure

| Time | Movement | On-screen |
|---|---|---|
| 0–7 s | The input | Three inputs. No answer key. |
| 7–17 s | The lock | Five sources. All blocked. |
| 17–31 s | The task | Build the chain, not the answer. |
| 31–43 s | The bottleneck | Retrieval is not proof. |
| 43–57 s | Reward v2 | Score the proof, not just the verdict. |
| 57–72 s | Results | 0/10 positive · 6/10 calibrated negative · 0.803 mean |
| 72–82 s | Seed release | The second link is still open. |

## Credits

- Direction, code, layout: Scaling
- Narration: macOS `say` — Reed (Chinese, Mainland)
- Score: synthesized in numpy (D minor pad, sub drone, pulse, bell motif, transition whooshes)
- Renderer: Pillow + ffmpeg
- Type: New York / Songti SC / Helvetica Neue / Menlo
