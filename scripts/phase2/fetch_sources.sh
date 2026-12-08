#!/usr/bin/env bash
# Run from the repository root. Uses only public source data and model weights.
set -euo pipefail

sources=${1:-data/phase2/sources}
model_size=${2:-1m}
case "$model_size" in
    1m) checkpoint_dir=0001M_params; checkpoint_limit=125829120 ;;
    89m) checkpoint_dir=0089M_params; checkpoint_limit=1400000000 ;;
    *) echo "Model must be 1m or 89m" >&2; exit 2 ;;
esac
brick=1501p020
legacy=https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8/south
astropt=https://raw.githubusercontent.com/Smith42/astroPT/9b4daa78b27c6c5ded86028837f958eeae1da6c3/src
checkpoint=https://huggingface.co/Smith42/astroPT/resolve/33a28a624b8d06ac8ec24e052179defd73d0a46b/models/fully_trained/$checkpoint_dir/030000_ckpt.pt
mkdir -p "$sources/astropt-v1" "$sources/dr8-$brick"

download() {
    local url=$1 target=$2 size_limit=${3:-125829120} timeout=${4:-150}
    if [[ -s "$target" ]]; then
        return
    fi
    curl --fail --location --silent --show-error --retry 2 --max-time "$timeout" --max-filesize "$size_limit" \
        "$url" --output "$target.part"
    mv "$target.part" "$target"
}

weight_path="$sources/astropt-$model_size-030000.pt"
download "$checkpoint" "$weight_path" "$checkpoint_limit" 1200
if [[ "$model_size" == 89m ]]; then
    printf '%s  %s\n' '3b4450ee8b3ca94ad7b9d632e7998a044f6bbe1548d3ef9cbb2802cd93ad972c' "$weight_path" | sha256sum --check
fi
for file in model.py local_datasets.py; do
    download "$astropt/$file" "$sources/astropt-v1/$file"
done
for band in g r z; do
    for product in image invvar psfsize model; do
        file="legacysurvey-$brick-$product-$band.fits.fz"
        download "$legacy/coadd/150/$brick/$file" "$sources/dr8-$brick/$file"
    done
done
file="legacysurvey-$brick-maskbits.fits.fz"
download "$legacy/coadd/150/$brick/$file" "$sources/dr8-$brick/$file"
download "$legacy/tractor/150/tractor-$brick.fits" "$sources/dr8-$brick/tractor-$brick.fits"
