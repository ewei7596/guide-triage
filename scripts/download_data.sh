#!/usr/bin/env bash
# Download a genome + annotation into data/ using NCBI's `datasets` CLI.
# Install it with:  conda install -c conda-forge ncbi-datasets-cli
# Usage: scripts/download_data.sh GCF_000001215.4     (D. melanogaster, start here)
#        scripts/download_data.sh GCF_009870125.1     (D. pseudoobscura)
#        scripts/download_data.sh GCF_003369915.1     (D. miranda)
set -euo pipefail
ACC="${1:?Provide an assembly accession, e.g. GCF_000001215.4}"
mkdir -p data
cd data
datasets download genome accession "$ACC" --include genome,gff3 --filename "${ACC}.zip"
unzip -o "${ACC}.zip" -d "${ACC}"
echo "Files:"
find "${ACC}" -name "*.fna" -o -name "*.gff"
