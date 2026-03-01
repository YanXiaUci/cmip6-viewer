#!/bin/bash
# ──────────────────────────────────────────────────────────────────────────────
# CMIP6 Ocean & Atmosphere Viewer — 双击启动 / Double-click to start
#
# macOS 第一次使用：右键点击本文件 → 打开 → 打开
# First time on macOS: right-click → Open → Open
# ──────────────────────────────────────────────────────────────────────────────

# Always run from the folder where this script lives
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

echo ""
echo "🌊  CMIP6 Ocean & Atmosphere Viewer"
echo "════════════════════════════════════"
echo "   Data folder: $SCRIPT_DIR/cmip6_zarr"
echo ""

# ── 1. Locate Python 3.9+ ──────────────────────────────────────────────────
PY=""
for candidate in python3 python3.12 python3.11 python3.10 python3.9; do
  if command -v "$candidate" &>/dev/null; then
    ver=$("$candidate" -c "import sys; print(sys.version_info >= (3,9))" 2>/dev/null)
    if [ "$ver" = "True" ]; then
      PY=$(command -v "$candidate")
      break
    fi
  fi
done

if [ -z "$PY" ]; then
  echo "❌  Python 3.9 or newer not found."
  echo ""
  echo "   Please install Python from https://www.python.org"
  echo "   or via Homebrew:  brew install python"
  echo ""
  read -p "Press Enter to exit…"
  exit 1
fi

PY_VER=$("$PY" -c "import sys; print('.'.join(map(str,sys.version_info[:3])))")
echo "✓  Python $PY_VER  ($PY)"

# ── 2. Create / reuse virtual environment ─────────────────────────────────
VENV="$SCRIPT_DIR/.venv_cmip6"

if [ ! -f "$VENV/bin/activate" ]; then
  echo ""
  echo "⏳  Creating virtual environment (first-run only, ~1 min)…"
  "$PY" -m venv "$VENV" || { echo "❌  Failed to create venv."; exit 1; }
fi

source "$VENV/bin/activate"
VENV_PY="$VENV/bin/python"

# ── 3. Install / update dependencies ──────────────────────────────────────
echo ""
echo "⏳  Checking / installing dependencies…"
"$VENV_PY" -m pip install --quiet --upgrade pip
"$VENV_PY" -m pip install --quiet -r requirements.txt

# Quick sanity check
if ! "$VENV_PY" -c "import xarray, zarr, intake, cartopy" 2>/dev/null; then
  echo "⚠️   Core packages missing — running full install (this may take a few minutes)…"
  "$VENV_PY" -m pip install -r requirements.txt
fi

echo "✓  All dependencies ready"

# ── 4. Launch server ───────────────────────────────────────────────────────
echo ""
echo "🚀  Starting CMIP6 Viewer on http://localhost:8080"
echo "    A browser tab will open automatically."
echo ""
echo "    ┌──────────────────────────────────────────────┐"
echo "    │  This window = the server.  Keep it open.    │"
echo "    │  Press Ctrl-C here to stop.                  │"
echo "    └──────────────────────────────────────────────┘"
echo ""

"$VENV_PY" cmip6_server.py
