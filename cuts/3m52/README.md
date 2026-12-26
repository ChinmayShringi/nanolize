# Apollo 11 — Refined 3m52s Cut (`cuts/3m52`, Default)

This directory contains the reproducible edit, overlay, audio, and 4K conform pipeline for the **default 3m52s refined cut** (`03:52.417`, `5,578` frames @ 24 fps).

## Cut structure

- **Duration & frame count:** `5,578` frames (`232.416667 s`, `63` cuts) locked to all `21` original act and beat boundaries from `reference/edit.json` (including the 14-frame tail fade at `J.S6` and the 260-frame `T.S1` title/credits hold).
- **Refined coverage:** `4,496 / 5,578` frames (`80.6%`, `48` shot keys) rendered from `refine/` (monotonic launch `LB.S2 -> LB.S3` and `LC.Lift`, revised Saturn V / SLA / LM / radar hardware, lunar terrain, and descent/touchdown kinematics) plus `1,082` unchanged baseline frames (`11` keys: `LA.S2`, `E.S1–E.S4`, `H.S1–H.S3`, `I.S4`, `J.S5`, `T.S1`).
- **Overlays:** Uses the 42 original transparent PNG layers (`captions/layers/`), applying the exact 0.8-sigma premultiplied Gaussian blur to the 6 `J.S6` layers before single-generation 4K RGB24 compositing (`-sn`, zero softsubs).
- **Audio policy:** Defaults to the **public effects-only stereo track** (synthesized `out/audio/ambience.wav` with the continuous `LB.S2`/`LB.S3` stem swap from `out/audio/stems/LB/ambience.wav`, zero music). Users holding a separately licensed local score can opt in via `--with-music --score /path/to/score.mp3`.

## Scripts

| File | Role |
|---|---|
| `generate_edl.py` | Emits and validates the locked 5,578-frame / 63-cut EDL (`orig352.csv`), enforcing monotonic launch timing and exact V1 beat alignment. |
| `prepare_layers.py` | Stages the 42 caption PNG overlays (applying exact `J.S6` blur) for FFmpeg RGB24 compositing. |
| `build_audio.py` | Builds the 48 kHz stereo FLAC master (public effects-only by default; opt-in `--with-music` / `--score` for local BGM+SFX mix). |
| `build_film.py` | Single-generation 4K conform, RGB24 overlay composite, libx264 High CRF 16 encode (`bt709` TV range, `+faststart`), and full stream/black-endpoint/sync verification. |

## Usage

Run the complete default pipeline from the repository root:

```bash
./run_all.sh                 # default: --cut 3m52 (public effects-only stereo)
./run_all.sh --cut 3m52 all  # explicit form
```

Or run the `cuts/3m52/` stages individually after rendering baseline + refined plates (`refine/render_local.py --cut 3m52`) and building base sound (`./run_all.sh --cut baseline sound`):

```bash
python3 -B cuts/3m52/generate_edl.py --out out/refine/orig352
python3 -B cuts/3m52/prepare_layers.py --out out/refine/orig352
python3 -B cuts/3m52/build_audio.py --out out/refine/orig352
python3 -B cuts/3m52/build_film.py all --out out/refine
```

Outputs are written under `out/refine/film/apollo11_3m52_4k_no_music.mp4` (default public edition) or `out/refine/film/apollo11_3m52_4k.mp4` (when `--with-music` is supplied).
