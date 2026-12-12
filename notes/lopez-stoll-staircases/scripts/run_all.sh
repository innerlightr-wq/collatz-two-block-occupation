#!/bin/sh
# Reproduces every numerical statement in staircase.pdf.
# Standard-library Python 3 only; no network access.  Exits nonzero on any failure.
set -e
cd "$(dirname "$0")"
python3 verify_identities.py
python3 verify_exponents.py
python3 verify_reflection.py
python3 verify_two_places.py
echo
echo "All four verifiers passed."
