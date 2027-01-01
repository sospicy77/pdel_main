#!/usr/bin/env bash
# Build the submission files from the markdown source.
# Usage: ./build.sh     -> manuscript_Byeon_v6.docx and manuscript_Byeon_v6.html
# Every output here is git-ignored, including the Word template; regenerate
# them whenever they are needed.
set -euo pipefail
cd "$(dirname "$0")"

TITLE="Development and application of a fungicide resistance model for the pepper anthracnose pathogen, Colletotrichum scovillei"

python3 make-template.py

pandoc ms_v6.md -o ../manuscript_Byeon_v6.docx \
  --reference-doc=submission-template.docx

pandoc ms_v6.md -o ../manuscript_Byeon_v6.html \
  --standalone --embed-resources --mathml --metadata title="$TITLE"

echo "built: manuscript_Byeon_v6.docx, manuscript_Byeon_v6.html"
