#!/usr/bin/env bash
# Build the submission files from the markdown source.
# Usage: ./build.sh            -> manuscript_Byeon_v6.docx and .html
# Outputs are git-ignored; regenerate them whenever they are needed.
set -euo pipefail
cd "$(dirname "$0")"
pandoc ms_v6.md -o ../manuscript_Byeon_v6.docx
pandoc ms_v6.md -o ../manuscript_Byeon_v6.html --standalone --embed-resources --mathml --metadata title="Development and application of a fungicide resistance model for the pepper anthracnose pathogen, Colletotrichum scovillei"
echo "built: manuscript_Byeon_v6.docx, manuscript_Byeon_v6.html"
