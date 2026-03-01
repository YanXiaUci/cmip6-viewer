"""
cmip6_server.py — CMIP6 Ocean Viewer local server
===================================================
Serves the HTML viewer AND handles download requests via Server-Sent Events (SSE).

Run:
    python3 cmip6_server.py          # opens browser automatically
    python3 cmip6_server.py --port 8080 --no-browser
"""
import sys, os, json, threading, traceback, time, webbrowser, argparse
from pathlib import Path
from http.server import HTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlparse, parse_qs

# ── Work in the directory where this script lives ──────────────────────────
BASE = Path(__file__).parent.resolve()
os.chdir(BASE)
sys.path.insert(0, str(BASE))

PORT = 8080

# ── Variable catalogue — keep in sync with cmip6_download.py ────────────────
VARIABLE_INFO = {
    # Ocean
    "thetao":  {"desc": "Sea Water Potential Temperature",      "unit": "°C",       "table": "Omon",  "cat": "ocean"},
    "tos":     {"desc": "Sea Surface Temperature",              "unit": "°C",       "table": "Omon",  "cat": "ocean"},
    "sos":     {"desc": "Sea Surface Salinity",                 "unit": "PSU",      "table": "Omon",  "cat": "ocean"},
    "so":      {"desc": "Sea Water Salinity (3-D)",             "unit": "PSU",      "table": "Omon",  "cat": "ocean"},
    "uo":      {"desc": "Eastward Sea Water Velocity",          "unit": "m/s",      "table": "Omon",  "cat": "ocean"},
    "vo":      {"desc": "Northward Sea Water Velocity",         "unit": "m/s",      "table": "Omon",  "cat": "ocean"},
    "zos":     {"desc": "Sea Surface Height",                   "unit": "m",        "table": "Omon",  "cat": "ocean"},
    "mlotst":  {"desc": "Mixed Layer Thickness",                "unit": "m",        "table": "Omon",  "cat": "ocean"},
    "hfds":    {"desc": "Heat Flux at Sea Surface",             "unit": "W/m²",     "table": "Omon",  "cat": "ocean"},
    # Sea Ice
    "siconc":  {"desc": "Sea Ice Area Fraction",                "unit": "fraction", "table": "SImon", "cat": "ice"},
    "sithick": {"desc": "Sea Ice Thickness",                    "unit": "m",        "table": "SImon", "cat": "ice"},
    # Atmosphere
    "tas":     {"desc": "Near-Surface Air Temperature",         "unit": "K",        "table": "Amon",  "cat": "atmos"},
    "pr":      {"desc": "Precipitation",                        "unit": "kg/m²/s",  "table": "Amon",  "cat": "atmos"},
    "psl":     {"desc": "Sea Level Pressure",                   "unit": "Pa",       "table": "Amon",  "cat": "atmos"},
    "ua":      {"desc": "Eastward Wind (3-D)",                  "unit": "m/s",      "table": "Amon",  "cat": "atmos"},
    "va":      {"desc": "Northward Wind (3-D)",                 "unit": "m/s",      "table": "Amon",  "cat": "atmos"},
    "huss":    {"desc": "Near-Surface Specific Humidity",       "unit": "kg/kg",    "table": "Amon",  "cat": "atmos"},
    "clt":     {"desc": "Total Cloud Cover",                    "unit": "%",        "table": "Amon",  "cat": "atmos"},
    "rsds":    {"desc": "Surface Downwelling SW Radiation",     "unit": "W/m²",     "table": "Amon",  "cat": "atmos"},
    "rlut":    {"desc": "TOA Outgoing LW Radiation",            "unit": "W/m²",     "table": "Amon",  "cat": "atmos"},
    "zg":      {"desc": "Geopotential Height (3-D)",            "unit": "m",        "table": "Amon",  "cat": "atmos"},
}

DEPTH_DIMS = {"lev","olevel","rho","depth","z_t","deptht","nz","sigma","s_rho","nz1"}

# Track ongoing downloads so we don't double-start
_download_lock = threading.Lock()
_active_downloads: set = set()


# ── Helper: list downloaded vars / models ────────────────────────────────────
def get_downloaded_vars(experiment="historical"):
    """
    Scan cmip6_zarr/{var}_1deg/ for stores matching the given experiment.
    Filename pattern: {model}_{experiment}_r1i1p1f1_{var}_1deg.zarr
    """
    result = {}
    for v in VARIABLE_INFO:
        d = BASE / "cmip6_zarr" / f"{v}_1deg"
        if d.exists():
            # Match only stores for this experiment
            stores = list(d.glob(f"*_{experiment}_r1i1p1f1_{v}_1deg.zarr"))
            if not stores:
                # Legacy stores have no experiment tag: {model}_historical_..._1deg.zarr
                # Fall back to old pattern for historical only
                if experiment == "historical":
                    stores = list(d.glob(f"*_historical_r1i1p1f1_{v}_1deg.zarr"))
                    # Also pick up very old stores: {model}_{v}_1deg.zarr
                    if not stores:
                        stores = list(d.glob(f"*_{v}_1deg.zarr"))
            if stores:
                models = sorted(s.name.split("_")[0] for s in stores)
                result[v] = models
    return result


def get_plot_models(var, experiment="historical"):
    """Models that have a cartopy PNG already generated for this experiment."""
    plot_dir = BASE / "cmip6_zarr" / "plots_cartopy"
    # Standard naming: {model}_{experiment}_{var}_surface.png
    suffix = f"_{experiment}_{var}_surface.png"
    pngs = sorted(plot_dir.glob(f"*{suffix}"))
    return [p.name[: -len(suffix)] for p in pngs if "summary" not in p.name]


# ── Plotting (inline, no subprocess needed) ──────────────────────────────────
def run_plots_for_var(var, models, cb, experiment="historical"):
    """Generate cartopy PNGs for models of a given variable."""
    import warnings, math, gc
    import numpy as np
    import xarray as xr
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mticker
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    warnings.filterwarnings("ignore")

    try:
        import cmocean
        CMAP = cmocean.cm.thermal
    except ImportError:
        CMAP = "RdYlBu_r"

    PROJ     = ccrs.Robinson(central_longitude=180)
    DATA_CRS = ccrs.PlateCarree()
    plot_dir = BASE / "cmip6_zarr" / "plots_cartopy"
    plot_dir.mkdir(parents=True, exist_ok=True)

    for i, model in enumerate(models, 1):
        cb(f"  Plotting [{i}/{len(models)}] {model} …")
        store = BASE / "cmip6_zarr" / f"{var}_1deg" / f"{model}_{experiment}_r1i1p1f1_{var}_1deg.zarr"
        out_png = plot_dir / f"{model}_{experiment}_{var}_surface.png"
        if not store.exists():
            continue
        try:
            ds = xr.open_zarr(str(store), consolidated=True)
            if var not in ds.data_vars:
                continue
            da = ds[var]
            sq = [d for d in da.dims
                  if d not in ({"lat","lon","time"} | DEPTH_DIMS) and da.sizes[d] == 1]
            if sq: da = da.squeeze(sq)
            ld = next((d for d in DEPTH_DIMS if d in da.dims), None)
            if ld: da = da.isel({ld: 0})
            if "time" in da.dims: da = da.mean("time")
            da2d = da.squeeze().compute()

            vals = da2d.values[np.isfinite(da2d.values)]
            if len(vals) == 0: continue
            vmin = float(np.percentile(vals, 2))
            vmax = float(np.percentile(vals, 98))
            lon  = da2d["lon"].values
            lat  = da2d["lat"].values
            lon_e = np.append(lon - 0.5, lon[-1] + 0.5)
            lat_e = np.append(lat - 0.5, lat[-1] + 0.5)
            LON_E, LAT_E = np.meshgrid(lon_e, lat_e)

            fig = plt.figure(figsize=(12, 5.5))
            ax  = fig.add_subplot(1, 1, 1, projection=PROJ)
            ax.set_global()
            im = ax.pcolormesh(LON_E, LAT_E, da2d.values, transform=DATA_CRS,
                               cmap=CMAP, vmin=vmin, vmax=vmax, rasterized=True, zorder=1)
            ax.add_feature(cfeature.LAND,      facecolor="#c8c8c8", edgecolor="none",  zorder=2)
            ax.add_feature(cfeature.COASTLINE, linewidth=0.6, edgecolor="white",       zorder=3)
            gl = ax.gridlines(crs=DATA_CRS, draw_labels=True, linewidth=0.4,
                              color="white", alpha=0.5, linestyle="--")
            gl.top_labels = gl.right_labels = False
            gl.xlabel_style = gl.ylabel_style = {"size": 7}
            units = ds[var].attrs.get("units", "")
            cbar = fig.colorbar(im, ax=ax, orientation="horizontal",
                                pad=0.05, fraction=0.035, shrink=0.75, aspect=35)
            cbar.set_label(f"{var}  ({units})", fontsize=9)
            ax.set_title(f"CMIP6 {model} · {var} · surface · annual-mean (2000) · 1°×1°", fontsize=10)
            fig.tight_layout(pad=0.5)
            fig.savefig(str(out_png), dpi=140, bbox_inches="tight")
            plt.close(fig)
            gc.collect()
        except Exception as e:
            cb(f"  ✗ Plot failed for {model}: {e}")

    cb(f"  ✓ Plots saved to {plot_dir}")


# ── HTTP Handler ─────────────────────────────────────────────────────────────
class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass  # silence default access log

    # ── CORS for local dev ─────────────────────────────────────────────────
    def send_cors(self):
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Cache-Control", "no-cache")

    # ── Route ─────────────────────────────────────────────────────────────
    def do_GET(self):
        parsed = urlparse(self.path)
        params = parse_qs(parsed.query)
        path   = parsed.path

        routes = {
            "/":             self.serve_html,
            "/index.html":   self.serve_html,
            "/api/vars":     lambda: self.api_vars(params),
            "/api/models":   lambda: self.api_models(params),
            "/api/query":    lambda: self.api_query(params),
            "/api/download": lambda: self.api_download(params),
        }

        # Static PNG files
        if path.startswith("/plots/"):
            return self.serve_png(path)

        handler = routes.get(path)
        if handler:
            try:
                handler()
            except Exception:
                self.send_error(500, traceback.format_exc())
        else:
            self.send_error(404, f"Not found: {path}")

    # ── Static HTML ────────────────────────────────────────────────────────
    def serve_html(self):
        html_path = BASE / "CMIP6_Viewer_App.html"
        if not html_path.exists():
            self.send_error(404, "CMIP6_Viewer_App.html not found")
            return
        content = html_path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", len(content))
        self.end_headers()
        self.wfile.write(content)

    # ── Static PNG ─────────────────────────────────────────────────────────
    def serve_png(self, url_path):
        rel = url_path[len("/plots/"):]        # strip leading "/plots/" exactly once
        png_path = BASE / "cmip6_zarr" / "plots_cartopy" / rel
        if not png_path.exists():
            # Fallback: strip experiment tag from new-style name
            # e.g. "MODEL_historical_thetao_surface.png" → "MODEL_thetao_surface.png"
            EXPS = ("historical","ssp126","ssp245","ssp370","ssp585","piControl")
            parts = rel.split("_")
            if len(parts) >= 3 and parts[1] in EXPS:
                legacy = parts[0] + "_" + "_".join(parts[2:])
                legacy_path = BASE / "cmip6_zarr" / "plots_cartopy" / legacy
                if legacy_path.exists():
                    png_path = legacy_path
        if not png_path.exists():
            self.send_error(404)
            return
        data = png_path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", "image/png")
        self.send_header("Content-Length", len(data))
        self.send_cors()
        self.end_headers()
        self.wfile.write(data)

    # ── API: downloaded vars ────────────────────────────────────────────────
    def api_vars(self, params=None):
        params     = params or {}
        experiment = params.get("experiment", ["historical"])[0]
        dvars      = get_downloaded_vars(experiment)
        enriched   = {}
        for v, models in dvars.items():
            info = VARIABLE_INFO.get(v, {})
            enriched[v] = {
                "models":      models,
                "n_models":    len(models),
                "desc":        info.get("desc", ""),
                "unit":        info.get("unit", ""),
                "table":       info.get("table", ""),
                "experiment":  experiment,
                "plot_models": get_plot_models(v, experiment),
            }
        body = json.dumps(enriched).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_cors()
        self.end_headers()
        self.wfile.write(body)

    # ── API: models for a var ──────────────────────────────────────────────
    def api_models(self, params):
        var = params.get("var", ["thetao"])[0]
        dvars = get_downloaded_vars()
        models = dvars.get(var, [])
        body = json.dumps({"var": var, "models": models}).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_cors()
        self.end_headers()
        self.wfile.write(body)

    # ── API: query Pangeo catalog ──────────────────────────────────────────
    def api_query(self, params):
        var        = params.get("var",        ["thetao"])[0]
        experiment = params.get("experiment", ["historical"])[0]
        try:
            from cmip6_download import query_models
            models = query_models(var, experiment=experiment)
            body = json.dumps({"var": var, "experiment": experiment, "available": models}).encode()
            self.send_response(200)
        except Exception as e:
            body = json.dumps({"error": str(e)}).encode()
            self.send_response(500)
        self.send_header("Content-Type", "application/json")
        self.send_cors()
        self.end_headers()
        self.wfile.write(body)

    # ── API: download + plot (SSE) ─────────────────────────────────────────
    def api_download(self, params):
        var          = params.get("var",        ["thetao"])[0]
        models_param = params.get("models",     [None])[0]
        skip_param   = params.get("skip",       ["true"])[0]
        year_start   = int(params.get("year_start",  ["2000"])[0])
        year_end     = int(params.get("year_end",    ["2000"])[0])
        experiment   = params.get("experiment", ["historical"])[0]
        skip_existing = skip_param.lower() != "false"

        models = None
        if models_param and models_param != "all":
            models = [m.strip() for m in models_param.split(",") if m.strip()]

        # SSE headers
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream")
        self.send_header("Cache-Control", "no-cache")
        self.send_cors()
        self.end_headers()

        def emit(event_type: str, data: dict):
            try:
                payload = f"event: {event_type}\ndata: {json.dumps(data)}\n\n"
                self.wfile.write(payload.encode())
                self.wfile.flush()
            except Exception:
                pass

        def cb(msg: str):
            emit("log", {"msg": msg})

        # Prevent duplicate downloads
        key = (var, tuple(sorted(models or [])))
        with _download_lock:
            if key in _active_downloads:
                emit("error", {"msg": f"{var} download already in progress"})
                return
            _active_downloads.add(key)

        try:
            emit("log", {"msg": f"Starting download: {var}  experiment={experiment}  ({year_start}–{year_end})"})

            # Step 1 — Download + regrid
            from cmip6_download import download_and_regrid
            result = download_and_regrid(
                var=var, models=models,
                experiment=experiment,
                year_start=year_start, year_end=year_end,
                skip_existing=skip_existing, cb=cb,
            )
            emit("progress", {"phase": "download", "result": result})

            # Step 2 — Plot
            ok_models = result.get("ok", [])
            skip_models = result.get("skipped", [])
            to_plot = [m for m in (ok_models + skip_models)
                       if not (BASE / "cmip6_zarr" / "plots_cartopy" /
                               f"{m}_{experiment}_{var}_surface.png").exists()]
            if to_plot:
                emit("log", {"msg": f"\nGenerating {len(to_plot)} cartopy plots …"})
                run_plots_for_var(var, to_plot, cb, experiment=experiment)
            else:
                emit("log", {"msg": "\nAll plots already exist — skipping."})

            emit("done", {
                "var": var,
                "ok":  len(ok_models),
                "skipped": len(skip_models),
                "failed":  len(result.get("failed", [])),
                "plot_models": get_plot_models(var),
            })

        except Exception:
            tb = traceback.format_exc()
            emit("error", {"msg": tb})
        finally:
            with _download_lock:
                _active_downloads.discard(key)


# ── Entry point ───────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port",       type=int, default=PORT)
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args()

    server = HTTPServer(("127.0.0.1", args.port), Handler)
    url    = f"http://localhost:{args.port}"

    print(f"\n🌊  CMIP6 Ocean Viewer")
    print(f"   Server running at  {url}")
    print(f"   Data folder:       {BASE}")
    print(f"   Press Ctrl-C to stop\n")

    if not args.no_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nServer stopped.")


if __name__ == "__main__":
    main()
