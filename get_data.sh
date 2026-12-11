#!/usr/bin/env bash
# Download the archived field maps and signal events from Zenodo and unpack them into $RPC_DATA
# (default: data/ in the repository root).
#
#   bash get_data.sh            analysis inputs only (enough for steps 7-8)
#   bash get_data.sh --all      also the full set of production field maps (needed to rerun step 5)
#
# Needs curl, tar and sha256sum. Downloads resume if interrupted; run the script again.
set -euo pipefail

ZENODO_RECORD=${ZENODO_RECORD:-25080421}          # filled in at release; can be overridden
ZENODO_URL=${ZENODO_URL:-https://zenodo.org}

cd "$(dirname "$0")"
DATA=${RPC_DATA:-$PWD/data}
DL=${RPC_DOWNLOADS:-$PWD/downloads}

if [ -z "$ZENODO_RECORD" ]; then
    echo "ZENODO_RECORD is not set. Use: ZENODO_RECORD=<record number> bash get_data.sh" >&2
    exit 1
fi

FILES=(rpc-trishul-analysis-inputs.tar.gz)
[ "${1:-}" = "--all" ] && FILES+=(rpc-trishul-fieldmaps.tar.gz)

mkdir -p "$DL" "$DATA"
get() {
    echo "downloading $1"
    curl -fL --progress-bar --retry 5 -C - -o "$DL/$1" "$ZENODO_URL/records/$ZENODO_RECORD/files/$1?download=1"
}
get SHA256SUMS
for f in "${FILES[@]}"; do
    if [ -f "$DL/$f" ] && (cd "$DL" && grep " $f\$" SHA256SUMS | sha256sum -c --status); then
        echo "$f already downloaded"
    else
        get "$f"
    fi
done

echo "checking checksums"
(cd "$DL" && for f in "${FILES[@]}"; do grep " $f\$" SHA256SUMS; done | sha256sum -c)

# data/ may still hold the links of step 0 (data/study -> ../solvers); the archive needs real folders
for l in "$DATA/study" "$DATA/elmer_conv"; do
    if [ -L "$l" ]; then echo "removing link $l (the archive provides this folder)"; rm "$l"; fi
done

for f in "${FILES[@]}"; do
    echo "unpacking $f into $DATA"
    tar -xzmf "$DL/$f" -C "$DATA"
done
echo "done. Run the analysis with:  export RPC_DATA=$DATA   (steps 7-8 of README.md)"
