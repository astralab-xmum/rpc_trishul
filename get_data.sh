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
RECORD_URL="$ZENODO_URL/records/$ZENODO_RECORD"
manual() {
    cat >&2 <<EOF

The download from Zenodo was refused or interrupted ($1).
Download these files in a web browser from $RECORD_URL
and put them in $DL :
    SHA256SUMS
$(printf '    %s\n' "${FILES[@]}")
Then run this script again; it checks and unpacks files that are already there.
EOF
    exit 1
}
get() {   # $1 = file name; resumes a partial download
    echo "downloading $1"
    curl -fL --progress-bar --retry 3 -C - -o "$DL/$1" "$RECORD_URL/files/$1?download=1" || manual "$1"
}

# checksum list: fetched fresh each time, a copy already in $DL is used if Zenodo cannot be reached
if curl -fsSL --retry 3 -o "$DL/SHA256SUMS.new" "$RECORD_URL/files/SHA256SUMS?download=1"; then
    mv "$DL/SHA256SUMS.new" "$DL/SHA256SUMS"
else
    rm -f "$DL/SHA256SUMS.new"
    [ -f "$DL/SHA256SUMS" ] && echo "Zenodo not reachable; using $DL/SHA256SUMS" || manual SHA256SUMS
fi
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
