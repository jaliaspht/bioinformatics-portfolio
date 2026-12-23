#!/usr/bin/env bash
# The PharmCAT jar is 32 MB, so it is not kept in git. Run this once before the
# test profile; CI does the same.
set -euo pipefail
version="${1:-3.5.1}"
here="$(cd "$(dirname "$0")" && pwd)"
refs="$here/data/refs"
base="https://github.com/PharmGKB/PharmCAT/releases/download/v${version}"

if [ ! -s "$refs/pharmcat.jar" ]; then
    echo "fetching PharmCAT $version"
    curl -fsSL --retry 5 -o "$refs/pharmcat.jar" "$base/pharmcat-${version}-all.jar"
fi

if [ ! -x "$refs/preprocessor/pharmcat_vcf_preprocessor" ]; then
    curl -fsSL --retry 5 -o "$refs/preprocessor.tar.gz" \
        "$base/pharmcat-preprocessor-${version}.tar.gz"
    tar xzf "$refs/preprocessor.tar.gz" -C "$refs"
    rm -f "$refs/preprocessor.tar.gz"
    chmod +x "$refs/preprocessor/pharmcat_vcf_preprocessor" "$refs/preprocessor/pharmcat_pipeline"
fi

echo "test bundle ready in $refs"
