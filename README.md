# Planet Nine Hunter

An open-source, high-throughput **Shift-and-Stack (Digital Tracking)** pipeline in C and Python designed to search for faint outer Solar System bodies (Planet Nine / Planet X2 candidates, ~250–750 AU) in public **ZTF (Zwicky Transient Facility)** optical imaging across the Galactic Plane (Orion/Taurus), cross-matched against **Gaia DR4**.

## Overview

Traditional moving-object pipelines struggle in the crowded Galactic Plane (`RA ~ 75°–85°`, `Dec ~ +12°–+18°`), where dense background star fields cause false positives. **Planet Nine Hunter** addresses this by:

1. **Pre-processing & Gaia DR4 Star Masking (`prep/fetch_and_pack.py`)**:
   - Queries **Gaia DR4** (`gaiadr4.gaia_source`, with `gaiadr3.gaia_source` fallback) via ESA TAP and masks known stars down to `G < 21.5` using a magnitude-scaled radius (`3–14 px`).
   - Fetches calibrated ZTF `zr`-band cutouts (`1024 × 1024 px`, `~17.2' × 17.2'`) spanning 6+ years via the IRSA IBE API.
   - Packs background-subtracted `float32` image cubes with exact MJD timestamps and barycentric Earth positions (`astropy`) into flat binary tiles.

2. **Phase A — 10-Core Shift-and-Stack C Engine (`src/phase_a_stacker.c`)**:
   - Memory-maps (`mmap`) each tile and parallelizes orbit evaluation across all Apple Silicon Performance + Efficiency cores via **Grand Central Dispatch (`libdispatch`)**.
   - Evaluates a fine `step_px = 2` starting grid across `11` heliocentric distances (`250–750 AU` in `50 AU` steps) and `41 × 31` proper-motion vectors (`vra` in `[-2.5, +1.5] "/yr`, `vdec` in `[-1.5, +1.5] "/yr`), computing exact annual Earth-parallax trajectories and bilinear sub-pixel interpolation.
   - Applies per-frame `5σ` outlier clipping and requires `>= 70%` valid frame coverage to reject cosmic rays, unmasked star halos, and edge artifacts.

3. **Phase B — Orbital Physics & Gaia Cross-Match (`src/phase_b_verifier.c`)**:
   - Computes specific orbital energy (`ε = v_tan² / 2 - GM/r`) to filter for gravitationally bound Solar System orbits (`bound_orbit = 1`) and derives minimum semi-major axis (`a`) and eccentricity (`e`).
   - Cross-matches candidate coordinates against the tile's Gaia DR4 source list (`min_gaia_arcsec`).

4. **Producer–Consumer Overnight Pipeline (`run_pipeline.sh`)**:
   - Downloads upcoming tiles in the background while the C engine processes completed tiles at full CPU utilization, logging results continuously to `data/master_discoveries.csv` and tracking progress in `data/completed_tiles.txt`.

## Build & Run

### Prerequisites
- macOS on Apple Silicon with `clang` and Xcode Command Line Tools (`libdispatch`, `Accelerate`)
- Python 3.10+ with `numpy`, `astropy`, `astroquery`, `requests`

### Setup
```zsh
python3 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install numpy astropy astroquery requests
make
```

### Run the Pipeline
```zsh
./run_pipeline.sh
```
Press `Ctrl + C` at any time to stop cleanly; completed tiles are recorded in `data/completed_tiles.txt` and automatically skipped on the next run.

## Results & Provenance

- `data/master_discoveries.csv`: Top candidates per tile with SNR, orbital parameters (`r_au`, `a_au`, `ecc`, `vra`, `vdec`), sky coordinates (`ra_deg`, `dec_deg`), valid frame count, and nearest Gaia DR4 source distance.
- `data/completed_tiles.txt`: Log of all processed `0.25° × 0.25°` sky tiles.

## License

- **Code** (`src/`, `prep/`, scripts, `Makefile`): licensed under the [MIT License](LICENSE).
- **Data & Candidate Catalogs** (`data/`): licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](data/LICENSE). Please credit the author and repository when using or citing results from `data/master_discoveries.csv`.

