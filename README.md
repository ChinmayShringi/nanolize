# Apollo 11 · The Eagle Has Landed

![Eagle in lunar orbit, frame 2943 of the final 4K film](assets/cover.jpg)

The film follows Apollo 11 from the last connections on the launch pad to the lunar module at Tranquility Base. Its closing title reads **The Eagle Has Landed**. The sets, machinery, effects, astronauts and cameras are built in Blender from Python.

[Watch the 4K film and explore the five chapters](https://nanolize.github.io/nano-apollo-11/) · [Shot list and reproduction notes](docs/REPRODUCTION.md) · [Sources and credits](docs/SOURCES.md) · [Engineering notes (ZH)](refine/docs/01-saturn.md)

## Two editions

This branch ships **two complete cuts** built on top of the immutable V1 base scenes (`scenes/`, `kit/`, `sound/`, `captions/`, `reference/`) and a shared, non-destructive physics and NASA-archive refinement layer (`refine/`):

| Edition | CLI flag | Runtime & frames | Cuts & sound | Pipeline entry |
|---|---|---|---|---|
| **3-minute cut (default)** | `--cut 3m52` *(default)* | **03:52.417** (`5,578` f @ 24 fps) | 63 cuts (`4,496` refined + `1,082` base frames), monotonic launch, 7 graphic overlays, public effects-only stereo default (optional `--with-music` / `--score`) | [cuts/3m52/](cuts/3m52/README.md) |
| **7-minute long documentary** | `--cut 7m` *(or `--cut documentary`)* | **07:01.667** (`10,120` f @ 24 fps) | 85 cuts (`68` refined + `11` base shots), 7 public NASA/AFJ/ALSJ archival radio recordings, `-19.2 LUFS` zero-BGM cinema mix, 613-event 4K burned-in ASS + EN/ZH SRT subtitles | [cuts/7m/](cuts/7m/README.md) |
| **Original V1 baseline** | `--cut baseline` | **03:52.417** (`5,578` f @ 24 fps) | Original 57-shot / 59-cut reconstruction with 16 synthesized sound stems (preserved for exact V1 verification) | `tools/` + `reference/` |

![Twelve frames from launch, separation, the flight to the Moon and landing](assets/shots.jpg)

### Repository layout

- `scenes/`, `kit/`, `sound/`, `captions/`, `reference/`: Immutable V1 baseline assets and verification contracts (`tools/validate.py`).
- `refine/`: Non-destructive physics, trajectory, hardware, fluid (`return_flow.cpp`), lunar terrain (`refine/data/`, pre-baked from public NASA PDS LROC & MIT/NASA SLDEM2015), archival radio (`radio.py`), documentary sound mix (`mix.py`), 4K subtitle generator (`subs.py`), OFL subtitle fonts (`refine/fonts/`), portable local renderer (`render_local.py`), and detailed technical notes (`refine/docs/01-saturn.md`–`04-eagle.md`).
- `cuts/3m52/`: Default refined 3m52s EDL, caption layer prep, audio builder, and 4K conform/encode/verify scripts.
- `cuts/7m/`: 7m02s long documentary 4K conform, ASS hardsub, encode, and verification script.

## Quick start

Use Linux x86-64, Bash and Python 3.10 or later. The first check works offline with the standard library.

```bash
git clone --single-branch --branch code2video-apollo-11 https://github.com/NVlabs/nanolize.git apollo-11
cd apollo-11
./run_all.sh check
```

### Install the inputs

Three processed Earth maps are included. The fetch step downloads the remaining 49 inputs from their public sources and verifies all 52 files against the [input manifest](assets/inputs.json). Allow extra space for temporary texture archives and the original NASA images. The tested conversion environment uses Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python3 -m pip install Pillow==13.0.0 numpy==2.5.5 scipy soundfile
./run_all.sh fetch
./run_all.sh inputs
# Optional (needed for the 7-minute documentary cut): fetch & verify the 7 public NASA/AFJ/ALSJ radio MP3s
python3 -B refine/radio.py --fetch
deactivate
```

Pre-baked public-domain lunar terrain, boulder, and trajectory arrays (`refine/data/`, 16 files derived from NASA PDS LROC, MIT/NASA SLDEM2015, and NASA Mission Report telemetry) and the 5 SIL OFL 1.1 documentary subtitle fonts (`refine/fonts/`) are included directly in Git and require no separate download.

For an offline installation from another verified checkout, use `./run_all.sh fetch --from-dir /path/to/checkout`. The directory must contain `assets/`. The downloader skips verified files and refuses to overwrite changed inputs.

### Optional launch simulations

The scene programs can build the launch volumes from scratch. If you already have the original primary bakes, set `C2V_SIMSTORE` to their `simstore/` directory and run `./run_all.sh volumes` to verify the 55 metadata files and 3,754 OpenVDB grids. The store is read-only. Secondary volumes are generated locally. Leave the variable unset for a fresh simulation.

Set `C2V_GAS_TMP` to a local disk with at least 2 GB free per simultaneous Blender process. It defaults to the system temporary directory. Use separate directories on different hosts.

### Set up the renderer

- Use the Linux distribution of **Blender 4.5.17 LTS** with bundled Python 3.11, NumPy 1.26.4, Mantaflow and OpenVDB. No add-on is required. The launcher locates the interpreter beside Blender. Set `C2V_PYTHON` to its full path for other layouts.
- Use **FFmpeg 9.0.2** with PNG, libx264, libass (for the 7-minute documentary ASS hardsubs), and AAC support.
- The refined audio builders (`cuts/3m52/build_audio.py`, `refine/mix.py`) require `numpy`, `scipy`, and `soundfile` in Python.
- Rendering uses Cycles on an NVIDIA CUDA GPU (`refine/render_local.py` also supports `--cpu` and `--preview` for local testing). The production machines used H100s with 80 GB each. The baseline source frames represent about 74 aggregate GPU-hours; the refined cuts add ~4,496 refined frames for `3m52` or ~9,030 refined frames for `7m`. Allow ample storage for packed scenes, simulations and 4K frames on a filesystem with symbolic links.
- Chrome is optional. The repository includes all 42 transparent label layers and the title masks. For browser dependencies and regeneration commands see [Repainting the graphics](docs/REPRODUCTION.md#repainting-the-graphics).

```bash
export BLENDER=/path/to/blender
export FFMPEG=/path/to/ffmpeg
./run_all.sh preview --shot T.S1     # build and render the credits
./run_all.sh verify --shot T.S1      # compare the saved baseline scene
./run_all.sh                         # default: rebuild the refined 3m52s cut (5,578 frames)
./run_all.sh --cut 7m                # rebuild the 7m02s long documentary (10,120 frames)
./run_all.sh --cut baseline          # rebuild the original V1 baseline (5,578 frames)
```

By default (`--cut 3m52`), `./run_all.sh` writes `out/refine/film/apollo11_3m52_4k_no_music.mp4` using the public effects-only stereo mix (pass `--with-music --score /path/to/score.mp3` if you hold a separately licensed recording). `--cut 7m` (or `./run_all.sh documentary`) writes `out/refine/film/apollo11_4k.mp4` with archival NASA radio and effects (zero BGM) plus 4K burned-in ASS subtitles (`en.srt` / `zh.srt` also emitted). `--cut baseline` writes `out/film/film_4k_no_music.mp4` and `out/film/film_1080_no_music.mp4`. No licensed production score is included in this repository.

## Individual steps

| Command after `./run_all.sh` | Result |
|---|---|
| `check` | Verify `SHA256SUMS`, syntax, shots, render batches, caption timing and baseline sound edits. |
| `inputs` or `volumes` | Check the required 52 inputs or the optional simulation store offline. |
| `fetch-radio` | Download and SHA-256-verify the 7 public NASA/AFJ/ALSJ archival radio MP3s for `--cut 7m`. |
| `prepare` | Check inputs and bake all seven motion candidates for Mission Control. |
| `build` | Prepare the inputs and pack each baseline scene into a Blender file. |
| `lock` | Set Cycles budgets and apply the selected lighting passes to 29 baseline shots. |
| `bake` | Re-bake modified scene groups via `refine/rebuild.py` for `--cut 3m52` or `--cut 7m`. |
| `verify` | Compare saved baseline scenes against the original Blender descriptions. |
| `preview` | Build, lock and render one frame per shot under `out/preview/`. |
| `render` | Render frames for the selected `--cut` (`3m52` default, `7m`, or `baseline`) via `tools/render.py` and `refine/render_local.py`. |
| `post` | Print the timed overlays on baseline plates (or prepare the 42 layers for `3m52`). |
| `sound` | Synthesize the 16 base stems and build the audio track for the selected `--cut` (`3m52` effects-only default, `7m` NASA archival radio mix, or `baseline`). |
| `subs` | Generate 4K ASS + EN/ZH SRT subtitles for `--cut 7m` (`refine/subs.py`). |
| `verify-sound` | Compare the baseline sound products to the reference hashes. |
| `film` | Conform, composite/hardsub, and encode the master for the selected `--cut` (`3m52` default, `7m`, or `baseline`). |
| `documentary` | Shorthand for `--cut 7m all` (end-to-end 7m02s long documentary build). |
| `verify-film` | Check the encoded streams/MP4s (`baseline` against `reference/masters.json`; `3m52`/`7m` full conform & sync verification). |
| `verify-seq` | Compare every conformed baseline PNG to the original file hashes. |

Use `--cut {3m52,7m,documentary,baseline}` to choose the edition (default `3m52`), `--shot H.S2` with a scene step, or `--out /path/to/work` to change the working directory. The renderer resumes completed frames. Use `--force` after changing a shot. To check the baseline sound or recut an existing baseline PNG sequence without running Blender's renderer, use:

```bash
./run_all.sh --cut baseline sound
./run_all.sh --cut baseline verify-sound
./run_all.sh --cut baseline verify-seq --sequence /path/to/sequence
./run_all.sh --cut baseline recut --sequence /path/to/sequence --variant 1080
```

[Reproduction notes](docs/REPRODUCTION.md) cover the edit, effects, sound and encoding. [Verification results](VERIFIED.md) record what was rebuilt and where new renders can vary.
