#!/bin/bash
# Re-runs Figure 1 from the checksummed inputs. Usage: bash run_all.sh   (verifies inputs first)
set -e
cd "$(dirname "$0")"
(cd inputs && sha256sum -c MANIFEST.sha256)
for s in 00_variable_set.py 01_outlier_calls.py 02_promoter_island.py 03_fig1_main.py; do echo "== $s"; python $s; done
(cd outputs && find . -type f \( -name '*.csv' \) -print0 | sort -z | xargs -0 sha256sum > OUTPUT_SHA256.txt)
echo done
