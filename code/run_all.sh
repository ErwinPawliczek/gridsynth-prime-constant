#!/usr/bin/env bash
# Re-run every check and regenerate every table and figure from the stored data (about 30 seconds).
set -euo pipefail
cd "$(dirname "$0")"
python compute_constant.py
python verify_derivation.py
python analyze_enumeration.py
python analyze_stream.py
python analyze_sequence.py          # rewrites ../data/sequence_r3/analysis.json (identical to the committed file)
python extract_per_run.py           # rewrites ../data/sequence_r3/per_run.json (identical to the committed file)
python make_figures.py              # rewrites ../figures/*.png and ../data/impact_numbers.json
python test_enumerator.py           # brute-force validation of the exact grid enumerator
python validate_solvability_rule.py # solvability rule vs pygridsynth's Diophantine solver
