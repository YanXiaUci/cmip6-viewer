# CMIP6 Ocean & Atmosphere Viewer

An interactive local web app for downloading, regridding, and visualising **CMIP6** climate model output from the [Pangeo cloud catalog](https://pangeo.io/).

Supports **21 variables** (ocean, sea ice, atmosphere) across **historical** and **SSP** scenarios, regridded to a common 1°×1° grid and rendered as Robinson-projection global maps.

---

## Features

- **Download any CMIP6 variable** from Pangeo — no account needed, data streams anonymously from Google Cloud Storage
- **Supported variables**
  - 🌊 Ocean (Omon): `thetao`, `tos`, `sos`, `so`, `uo`, `vo`, `zos`, `mlotst`, `hfds`
  - 🧊 Sea Ice (SImon): `siconc`, `sithick`
  - 🌤 Atmosphere (Amon): `tas`, `pr`, `psl`, `ua`, `va`, `huss`, `clt`, `rsds`, `rlut`, `zg`
- **Supported experiments**: `historical` (1850–2014), `ssp126`, `ssp245`, `ssp370`, `ssp585` (2015–2100)
- **Regridding**: bilinear interpolation to 1°×1° using `xarray.interp` (regular grids) or `scipy` Delaunay triangulation (curvilinear/unstructured grids)
- **Cartopy maps**: Robinson projection, per-model PNGs + multi-model summary panel
- **Live progress log**: Server-Sent Events stream download progress in real time
- **Fully offline after setup** — runs entirely on your local machine

---

## Requirements

- **Python 3.9+** — [python.org](https://www.python.org) or `brew install python`
- Internet connection (to download data from Pangeo / Google Cloud Storage)
- ~500 MB disk space per variable per year (varies by model)

---

## Quick Start (macOS)

```bash
# 1. Clone the repo
git clone https://github.com/YanXiaUci/cmip6-viewer.git
cd cmip6-viewer

# 2. Double-click the launcher  ← easiest way
open launch_cmip6_viewer.command

# OR run manually:
python3 -m venv .venv_cmip6
source .venv_cmip6/bin/activate
pip install -r requirements.txt
python3 cmip6_server.py
```

The first run installs dependencies into a local virtual environment (`.venv_cmip6/`). Subsequent starts are instant.

A browser tab opens automatically at **http://localhost:8080**.

---

## Quick Start (Windows / Linux)

```bash
git clone https://github.com/YanXiaUci/cmip6-viewer.git
cd cmip6-viewer
python -m venv .venv_cmip6

# Windows
.venv_cmip6\Scripts\activate

# Linux / macOS
source .venv_cmip6/bin/activate

pip install -r requirements.txt
python cmip6_server.py
```

Then open **http://localhost:8080** in your browser.

---

## Usage

| Step | Action |
|------|--------|
| ① | Select an **experiment** (Historical / SSP1-2.6 / SSP2-4.5 / SSP3-7.0 / SSP5-8.5) |
| ② | Click a **variable card** (ocean / sea ice / atmosphere) |
| ③ | Click **Query Pangeo** to see available models |
| ④ | Choose models (or leave empty for all) and set a **year range** |
| ⑤ | Click **Download + Regrid + Plot** and watch the live log |
| ⑥ | Switch to the **View Maps** tab to browse per-model global maps |

Downloaded data is saved to `cmip6_zarr/` next to the scripts and persists across sessions.

---

## File Structure

```
cmip6-viewer/
├── cmip6_server.py          # Local HTTP server (routes + plotting)
├── cmip6_download.py        # Download + regrid pipeline
├── CMIP6_Viewer_App.html    # Web UI (served by the server)
├── requirements.txt         # Python dependencies
├── launch_cmip6_viewer.command  # macOS double-click launcher
└── cmip6_zarr/              # Created on first download (gitignored)
    ├── {var}_1deg/          # Regridded 1°×1° zarr stores
    ├── {var}_raw/           # Native-grid zarr (can be deleted to save space)
    └── plots_cartopy/       # Generated PNG maps
```

---

## Notes

- The `AWI-CM-1-1-MR` model is skipped automatically (unstructured grid with 830 K cells causes OOM).
- `*_raw/` directories can be deleted after regridding to save disk space — they are not needed for viewing.
- The server binds to `127.0.0.1:8080` (local only). It is not exposed to the network.
