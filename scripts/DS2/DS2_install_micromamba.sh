#!/usr/bin/env bash
# DS_code64 DS2: user-level micromamba installation via TUNA mirror.
# Does not touch system Python or Windows configuration.
set -euo pipefail

echo "=== DS2 micromamba install (user-level) ==="
PREFIX="$HOME/micromamba"
BIN="$PREFIX/bin"
mkdir -p "$BIN"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

TUNA="https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/linux-64"
OFFICIAL="https://micro.mamba.pm/api/micromamba/linux-64/latest"

echo "[1/5] Resolve micromamba package from TUNA conda-forge mirror"
PKG=""
if curl -fsSL --max-time 60 "$TUNA/" -o "$TMP/listing.html"; then
  PKG="$(grep -oE 'micromamba-[0-9][^"<> ]*\.tar\.bz2' "$TMP/listing.html" | sort -V | tail -n 1 || true)"
fi
if [[ -n "$PKG" ]]; then
  URL1="$TUNA/$PKG"
  URL2="https://conda.anaconda.org/conda-forge/linux-64/$PKG"
else
  echo "WARN: TUNA directory listing unavailable; using conda-forge direct URL"
  URL1="$OFFICIAL"
  URL2="https://conda.anaconda.org/conda-forge/linux-64/"
fi
echo "  primary URL : $URL1"
echo "  fallback URL: $URL2"

echo "[2/5] Download micromamba"
ok=0
for u in "$URL1" "$URL2"; do
  [[ "$u" == */ ]] && continue
  if curl -fSL --retry 3 --connect-timeout 15 --max-time 300 -o "$TMP/micromamba.tar.bz2" "$u"; then
    ok=1
    break
  fi
done
[[ "$ok" -eq 1 ]] || { echo "ERROR: micromamba download failed from both URLs"; exit 1; }

echo "[3/5] Extract binary (Python bz2; no bzip2 binary required)"
python3 - "$TMP/micromamba.tar.bz2" "$TMP/micromamba_extracted" <<'PY'
import pathlib
import sys
import tarfile

archive = pathlib.Path(sys.argv[1])
dest = pathlib.Path(sys.argv[2])
dest.mkdir(parents=True, exist_ok=True)
with tarfile.open(archive, "r:bz2") as tf:
    for member in tf.getmembers():
        if not member.isfile() or pathlib.Path(member.name).name != "micromamba":
            continue
        src = tf.extractfile(member)
        if src is None:
            continue
        (dest / "micromamba").write_bytes(src.read())
PY
EXE="$TMP/micromamba_extracted/micromamba"
[[ -f "$EXE" ]] || { echo "ERROR: micromamba binary not found in archive"; exit 1; }
cp "$EXE" "$BIN/micromamba"
chmod +x "$BIN/micromamba"

echo "[4/5] Initialize bash shell"
"$BIN/micromamba" shell init -s bash -p "$PREFIX" || echo "WARN: shell init returned non-zero; continue"

echo "[5/5] Configure TUNA channels"
cat > "$HOME/.condarc" <<'EOF'
channels:
  - https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge
  - https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/bioconda
  - defaults
channel_alias: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
show_channel_urls: true
auto_activate_base: false
EOF
cp "$HOME/.condarc" "$HOME/.mambarc"

echo "OK: micromamba installed at $BIN/micromamba"
"$BIN/micromamba" --version
echo "OK: ~/.condarc and ~/.mambarc configured"
