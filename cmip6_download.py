"""
cmip6_download.py — Generalised CMIP6 download + regrid module
==============================================================
Downloads any Omon/SImon variable from the Pangeo CMIP6 catalog,
saves the native-grid zarr, then regrids to 1°×1° and saves a second zarr.

Designed to be called from the Streamlit app OR from the command line.
Progress is reported via a callback(msg: str) so the UI can stream it live.
"""
import warnings, traceback, gc, shutil, logging
from pathlib import Path
from typing import Callable, List, Optional

import numpy as np
import xarray as xr
import dask, dask.diagnostics
import zarr
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay

warnings.filterwarnings("ignore")

# ─── Paths & constants ────────────────────────────────────────────────────────
# Always store data next to this script so the tool works from any directory
BASE_DIR   = Path(__file__).parent.resolve() / "cmip6_zarr"
CATALOG_URL = "https://storage.googleapis.com/cmip6/pangeo-cmip6.json"

DEPTH_DIMS = {"lev","olevel","rho","depth","z_t","deptht","nz",
              "sigma","s_rho","nz1"}

TARGET_LAT = np.arange(-89.5,  90.0, 1.0)   # 180 pts
TARGET_LON = np.arange(  0.5, 360.0, 1.0)   # 360 pts
TGT_LON2D, TGT_LAT2D = np.meshgrid(TARGET_LON, TARGET_LAT)
TGT_PTS = np.column_stack([TGT_LAT2D.ravel(), TGT_LON2D.ravel()])

COMP = zarr.Blosc(cname="lz4", clevel=5, shuffle=zarr.Blosc.SHUFFLE)

# Skip models known to cause OOM (unstructured, 830K cells)
SKIP_MODELS = {"AWI-CM-1-1-MR"}

# Variable → (table_id, long description)
VARIABLE_INFO = {
    # Ocean — monthly (Omon)
    "thetao":  ("Omon",  "Sea Water Potential Temperature"),
    "tos":     ("Omon",  "Sea Surface Temperature"),
    "sos":     ("Omon",  "Sea Surface Salinity"),
    "so":      ("Omon",  "Sea Water Salinity (3D)"),
    "uo":      ("Omon",  "Eastward Sea Water Velocity"),
    "vo":      ("Omon",  "Northward Sea Water Velocity"),
    "zos":     ("Omon",  "Sea Surface Height Above Geoid"),
    "mlotst":  ("Omon",  "Ocean Mixed Layer Thickness"),
    "hfds":    ("Omon",  "Downward Heat Flux at Sea Water Surface"),
    # Sea Ice — monthly (SImon)
    "siconc":  ("SImon", "Sea Ice Area Fraction"),
    "sithick": ("SImon", "Sea Ice Thickness"),
    # Atmosphere — monthly (Amon)
    "tas":     ("Amon",  "Near-Surface Air Temperature"),
    "pr":      ("Amon",  "Precipitation"),
    "psl":     ("Amon",  "Sea Level Pressure"),
    "ua":      ("Amon",  "Eastward Wind (3D)"),
    "va":      ("Amon",  "Northward Wind (3D)"),
    "huss":    ("Amon",  "Near-Surface Specific Humidity"),
    "clt":     ("Amon",  "Total Cloud Cover Percentage"),
    "rsds":    ("Amon",  "Surface Downwelling Shortwave Radiation"),
    "rlut":    ("Amon",  "TOA Outgoing Longwave Radiation"),
    "zg":      ("Amon",  "Geopotential Height (3D)"),
}

# Valid year ranges per experiment
EXPERIMENT_YEARS = {
    "historical": (1850, 2014),
    "ssp126":     (2015, 2100),
    "ssp245":     (2015, 2100),
    "ssp370":     (2015, 2100),
    "ssp585":     (2015, 2100),
    "piControl":  (1, 500),
    "abrupt-4xCO2": (1, 150),
}


# ─── Helpers ──────────────────────────────────────────────────────────────────

def _log(msg: str, cb: Optional[Callable] = None):
    logging.info(msg)
    if cb:
        cb(msg)


def _normalise_coords(ds: xr.Dataset) -> xr.Dataset:
    rename = {}
    for a in ("latitude","nav_lat","y","yt_ocean","lat_rho","nlat"):
        if a in ds.coords and "lat" not in ds.coords:
            rename[a] = "lat"; break
    for a in ("longitude","nav_lon","x","xt_ocean","lon_rho","nlon"):
        if a in ds.coords and "lon" not in ds.coords:
            rename[a] = "lon"; break
    if rename:
        ds = ds.rename(rename)
    if "lon" in ds.coords and float(ds["lon"].min()) < 0:
        ds = ds.assign_coords(lon=(ds["lon"] % 360))
    return ds


def _detect_grid(ds: xr.Dataset) -> str:
    lat = ds.coords.get("lat")
    lon = ds.coords.get("lon")
    if lat is None or lon is None:
        return "unknown"
    if lat.ndim == 2:
        return "curvilinear"
    if lat.ndim == 1:
        return "regular" if lat.dims[0] != lon.dims[0] else "unstructured"
    return "unknown"


def _squeeze_extra(da: xr.DataArray) -> xr.DataArray:
    spatial = {"lat", "lon", "time"} | DEPTH_DIMS
    sq = [d for d in da.dims if d not in spatial and da.sizes[d] == 1]
    if sq:
        da = da.squeeze(sq)
    return da


def _smart_chunks(ds: xr.Dataset, var: str) -> dict:
    da = ds[var]
    depth_dim = next((d for d in DEPTH_DIMS if d in da.dims), None)
    chunks: dict = {}
    if "time" in da.dims:
        chunks["time"] = 1
    if depth_dim:
        n = da.sizes[depth_dim]
        chunks[depth_dim] = max(1, min(10, n))
    return chunks or "auto"


# ─── Regrid ───────────────────────────────────────────────────────────────────

def _regrid_regular(da: xr.DataArray) -> xr.DataArray:
    lat_dim = da["lat"].dims[0]
    lon_dim = da["lon"].dims[0]
    out = da.interp(
        {lat_dim: TARGET_LAT, lon_dim: TARGET_LON},
        method="linear",
        kwargs={"bounds_error": False, "fill_value": np.nan},
    )
    if lat_dim != "lat": out = out.rename({lat_dim: "lat"})
    if lon_dim != "lon": out = out.rename({lon_dim: "lon"})
    return out


def _regrid_nonregular(da: xr.DataArray,
                       src_lat: np.ndarray,
                       src_lon: np.ndarray,
                       cb: Optional[Callable] = None) -> Optional[xr.DataArray]:
    src_lat_f = src_lat.ravel().astype(np.float64)
    src_lon_f = src_lon.ravel().astype(np.float64)
    data  = np.asarray(da, dtype=np.float32)
    extra = list(da.dims[:-2]) if da.ndim >= 2 else []
    n_extra = [da.sizes[d] for d in extra]

    # Build triangulation from first valid slice
    interp = valid = None
    for idx in (np.ndindex(*n_extra) if n_extra else [()]):
        s = data[idx] if n_extra else data
        v = np.isfinite(s.ravel())
        if v.sum() < 10: continue
        try:
            pts    = np.column_stack([src_lat_f[v], src_lon_f[v]])
            tri    = Delaunay(pts)
            interp = LinearNDInterpolator(tri, s.ravel()[v].astype(np.float64),
                                          fill_value=np.nan)
            valid  = v
            break
        except Exception as e:
            _log(f"    Triangulation failed: {e}", cb); return None

    if interp is None:
        _log("    No valid slice for triangulation", cb); return None

    out_shape = (n_extra or []) + [len(TARGET_LAT), len(TARGET_LON)]
    out = np.full(out_shape, np.nan, dtype=np.float32)
    total = int(np.prod(n_extra)) if n_extra else 1

    for k, idx in enumerate(np.ndindex(*n_extra) if n_extra else [()]):
        s = data[idx] if n_extra else data
        interp.values = s.ravel()[valid].astype(np.float64).reshape(-1, 1)
        out[idx] = interp(TGT_PTS).reshape(len(TARGET_LAT), len(TARGET_LON))
        if cb and ((k+1) % max(1, total//5) == 0 or k == total-1):
            cb(f"    Regridding … {k+1}/{total} slices")

    out_coords = {d: da.coords[d] for d in extra if d in da.coords}
    out_coords["lat"] = ("lat", TARGET_LAT, {"units": "degrees_north"})
    out_coords["lon"] = ("lon", TARGET_LON, {"units": "degrees_east"})
    return xr.DataArray(out, dims=(extra or []) + ["lat", "lon"],
                        coords=out_coords, attrs=da.attrs)


def _save_zarr(da_out: xr.DataArray, ds_src: xr.Dataset,
               var: str, out_path: Path):
    ds_out = da_out.to_dataset(name=var)

    # Drop non-dimension scalar coords that break zarr encoding
    KEEP = set(ds_out.dims) | {"lat", "lon", "time"} | DEPTH_DIMS
    drop = [c for c in list(ds_out.coords) if c not in KEEP]
    if drop:
        ds_out = ds_out.drop_vars(drop)

    ds_out.attrs.update({k: v for k, v in ds_src.attrs.items()
                         if isinstance(v, (str, int, float))})
    ds_out.attrs["regrid_method"] = "bilinear (xarray.interp / scipy)"
    ds_out.attrs["regrid_target"] = "1deg x 1deg"

    enc = {var: {"compressor": COMP, "dtype": "float32",
                 "_FillValue": float("nan")}}
    if "time" in ds_out.coords:
        src_enc = ds_src["time"].encoding
        enc["time"] = {
            "units":    str(src_enc.get("units",    "days since 1850-01-01")),
            "calendar": str(src_enc.get("calendar", "proleptic_gregorian")),
            "dtype":    "float64",
        }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    ds_out.to_zarr(str(out_path), mode="w", encoding=enc, consolidated=True)
    zarr.consolidate_metadata(str(out_path))


# ─── Public API ───────────────────────────────────────────────────────────────

def query_models(var: str, experiment: str = "historical") -> List[str]:
    """Return list of source_ids that have data for this variable."""
    import intake
    info = VARIABLE_INFO.get(var)
    if info is None:
        raise ValueError(f"Unknown variable '{var}'. "
                         f"Choose from: {list(VARIABLE_INFO)}")
    table_id, _ = info
    cat = intake.open_esm_datastore(CATALOG_URL)
    sub = cat.search(
        experiment_id=experiment,
        table_id=table_id,
        variable_id=var,
        member_id="r1i1p1f1",
        grid_label="gn",
    )
    if sub.df.empty:
        sub = cat.search(
            experiment_id=experiment,
            table_id=table_id,
            variable_id=var,
            member_id="r1i1p1f1",
        )
    models = sorted(sub.df["source_id"].unique().tolist())
    return [m for m in models if m not in SKIP_MODELS]


def download_and_regrid(
    var: str,
    models: Optional[List[str]] = None,
    experiment: str = "historical",
    year_start: int = 2000,
    year_end: int = 2000,
    cb: Optional[Callable[[str], None]] = None,
    skip_existing: bool = True,
) -> dict:
    """
    Download raw zarr + regrid to 1°×1° for each model.

    Parameters
    ----------
    var           : CMIP6 variable id (e.g. 'thetao', 'tos', 'uo')
    models        : list of source_ids; None → all available
    experiment    : CMIP6 experiment id
    year_start    : first year to download (inclusive)
    year_end      : last year to download (inclusive)
    cb            : callback(msg) for streaming progress to the UI
    skip_existing : skip models whose 1deg zarr already exists

    Returns
    -------
    dict with keys 'ok', 'skipped', 'failed'
    """
    time_slice = slice(str(year_start), str(year_end))
    import intake

    info = VARIABLE_INFO.get(var)
    if info is None:
        raise ValueError(f"Unknown variable '{var}'")
    table_id, long_name = info

    raw_dir = BASE_DIR / f"{var}_raw"
    deg_dir = BASE_DIR / f"{var}_1deg"
    raw_dir.mkdir(parents=True, exist_ok=True)
    deg_dir.mkdir(parents=True, exist_ok=True)

    _log(f"Opening Pangeo CMIP6 catalog …", cb)
    cat = intake.open_esm_datastore(CATALOG_URL)

    # Query
    sub = cat.search(experiment_id=experiment, table_id=table_id,
                     variable_id=var, member_id="r1i1p1f1", grid_label="gn")
    if sub.df.empty:
        sub = cat.search(experiment_id=experiment, table_id=table_id,
                         variable_id=var, member_id="r1i1p1f1")

    if sub.df.empty:
        _log(f"No data found for {var}/{table_id}/{experiment}", cb)
        return {"ok": [], "skipped": [], "failed": [f"No catalog entries for {var}"]}

    all_models = sorted(sub.df["source_id"].unique().tolist())
    all_models = [m for m in all_models if m not in SKIP_MODELS]
    if models:
        all_models = [m for m in all_models if m in models]

    _log(f"Found {len(all_models)} models for {var}", cb)

    ok, skipped, failed = [], [], []

    for i, source_id in enumerate(all_models, 1):
        raw_path = raw_dir / f"{source_id}_{experiment}_r1i1p1f1_{var}_native.zarr"
        deg_path = deg_dir / f"{source_id}_{experiment}_r1i1p1f1_{var}_1deg.zarr"

        _log(f"\n[{i}/{len(all_models)}] {source_id}", cb)

        if skip_existing and deg_path.exists():
            _log(f"  ↷ already exists, skipping", cb)
            skipped.append(source_id)
            continue

        # ── Step 1: Download raw ───────────────────────────────────────────
        try:
            _log(f"  Downloading {var} from Pangeo …", cb)
            model_sub = sub.search(source_id=source_id)
            dsets = model_sub.to_dataset_dict(
                zarr_kwargs={"consolidated": True},
                storage_options={"token": "anon"},
                progressbar=False,
            )
            if not dsets:
                raise ValueError("No datasets returned from catalog")

            ds_key = next(iter(dsets))
            ds = dsets[ds_key]
            ds = _normalise_coords(ds)

            # Time slice — sort first to handle non-monotonic time axes
            if "time" in ds.dims:
                try:
                    ds = ds.sortby("time")
                except Exception:
                    pass
                ds = ds.sel(time=time_slice)
                if ds.sizes.get("time", 0) == 0:
                    raise ValueError("No time steps in requested slice")

            chunks = _smart_chunks(ds, var)
            ds = ds.chunk(chunks)

            # Save raw
            if raw_path.exists():
                shutil.rmtree(raw_path)
            _log(f"  Saving native zarr …", cb)

            # Keep only the target variable; drop all bounds/auxiliary coords
            # that carry stale chunk encodings larger than our time slice.
            drop_vars = [v2 for v2 in ds.data_vars if v2 != var]
            ds_save = ds.drop_vars(drop_vars)

            # Drop bounds coordinates (time_bnds, lat_bnds, lon_bnds, …)
            # they have encoding['chunks'] set to the full-file size which
            # raises ValueError when the actual data is much smaller.
            bounds_coords = [
                c for c in list(ds_save.coords)
                if any(c.endswith(s) for s in ("_bnds", "_bounds", "bnds", "bounds"))
                or c in ("vertices_latitude", "vertices_longitude",
                         "lat_vertices", "lon_vertices")
            ]
            if bounds_coords:
                ds_save = ds_save.drop_vars(bounds_coords, errors="ignore")

            # Clear all inherited encodings so zarr uses sensible defaults.
            # (Inherited chunks may be larger than the sliced dimension.)
            for vname in list(ds_save.data_vars) + list(ds_save.coords):
                ds_save[vname].encoding.clear()

            # Fix conflicting _FillValue / missing_value on the main variable
            attrs = ds_save[var].attrs
            if "_FillValue" in attrs and "missing_value" in attrs:
                attrs.pop("missing_value", None)

            ds_save.to_zarr(str(raw_path), mode="w", consolidated=True)
            zarr.consolidate_metadata(str(raw_path))

            sz_raw = sum(f.stat().st_size for f in raw_path.rglob("*")
                         if f.is_file()) / 1e6
            _log(f"  Raw saved: {sz_raw:.1f} MB", cb)

        except Exception:
            tb = traceback.format_exc()
            msg = tb.splitlines()[-1][:100]
            _log(f"  ✗ Download failed: {msg}", cb)
            failed.append(f"{source_id}: download: {msg}")
            if raw_path.exists():
                shutil.rmtree(raw_path, ignore_errors=True)
            gc.collect()
            continue

        # ── Step 2: Regrid to 1°×1° ────────────────────────────────────────
        try:
            _log(f"  Regriding to 1°×1° …", cb)
            ds_raw = xr.open_zarr(str(raw_path), consolidated=True)
            ds_raw = _normalise_coords(ds_raw)
            grid   = _detect_grid(ds_raw)
            _log(f"  Grid type: {grid}", cb)

            da = ds_raw[var]
            da = _squeeze_extra(da)

            if grid == "regular":
                da_out = _regrid_regular(da)
            elif grid in ("curvilinear", "unstructured"):
                mb = sum(f.stat().st_size for f in raw_path.rglob("*")
                         if f.is_file()) / 1e6
                if mb > 2000:
                    raise MemoryError(f"Store too large for non-regular regrid: {mb:.0f} MB")
                with dask.diagnostics.ProgressBar(dt=10):
                    da = da.compute()
                da_out = _regrid_nonregular(
                    da,
                    ds_raw["lat"].values,
                    ds_raw["lon"].values,
                    cb=cb,
                )
                if da_out is None:
                    raise ValueError("Regrid returned None (triangulation failed)")
            else:
                raise ValueError(f"Unknown grid type: {grid}")

            if deg_path.exists():
                shutil.rmtree(deg_path)
            _log(f"  Saving 1deg zarr …", cb)
            _save_zarr(da_out, ds_raw, var, deg_path)

            sz_deg = sum(f.stat().st_size for f in deg_path.rglob("*")
                         if f.is_file()) / 1e6
            _log(f"  ✓ {sz_deg:.1f} MB → {deg_path.name}", cb)
            ok.append(source_id)

        except Exception:
            tb = traceback.format_exc()
            msg = tb.splitlines()[-1][:100]
            _log(f"  ✗ Regrid failed: {msg}", cb)
            failed.append(f"{source_id}: regrid: {msg}")
            if deg_path.exists():
                shutil.rmtree(deg_path, ignore_errors=True)

        finally:
            gc.collect()

    _log(f"\n✓ {len(ok)}  ↷ {len(skipped)}  ✗ {len(failed)}", cb)
    return {"ok": ok, "skipped": skipped, "failed": failed}


if __name__ == "__main__":
    import sys
    var = sys.argv[1] if len(sys.argv) > 1 else "tos"
    print(f"Querying models for {var} …")
    mods = query_models(var)
    print(f"Found {len(mods)} models: {mods[:5]} …")
    result = download_and_regrid(var, models=mods[:3], cb=print)
    print(result)
