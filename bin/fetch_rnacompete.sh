#!/usr/bin/env bash
# RNAcompete: 379 RBPs on one shared 241,357-probe pool.
# Ray et al. 2013 (Nature) + Sasse et al. 2026 (Nat Biotechnol), Hughes lab.
# Openly downloadable, no auth. Not committed: ~400 MB.
set -euo pipefail
DIR="${1:?usage: fetch_rnacompete.sh <target-dir>}"
mkdir -p "$DIR"; cd "$DIR"
B=https://hugheslab.ccbr.utoronto.ca/supplementary-data
UA="research-client/1.0"
echo "array design (probe id, RNA, dot-bracket, MFE) ..."
curl -fsSL -A "$UA" "$B/RNAcompete_eukarya/RBD_v3_design_unified.txt" -o design.txt
echo "244-experiment matrix ..."
curl -fsSL -A "$UA" "$B/RNAcompete_eukarya/norm_data.txt.gz"          -o full_244.txt.gz
echo "176-experiment matrix ..."
curl -fsSL -A "$UA" "$B/RBPZoo/norm_probe_scores.txt.gz"              -o full_176.txt.gz
for f in full_244.txt.gz full_176.txt.gz; do
  gunzip -t "$f" && echo "  $f OK" || { echo "  $f TRUNCATED — rerun"; exit 1; }
done
wc -c design.txt full_244.txt.gz full_176.txt.gz
