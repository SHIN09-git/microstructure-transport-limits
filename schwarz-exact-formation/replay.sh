#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
echo '--- exact constants and analytic remainder ---'
python3 verify_constants.py
echo '--- exact P geometry Fourier enclosure ---'
python3 verify_geometry_P.py 128 22 48
echo '--- exact D geometry Fourier enclosure ---'
python3 verify_geometry_D.py 128 22 48
echo '--- exact rational P trial ---'
python3 verify_variational_P.py
echo '--- exact rational D trial ---'
python3 verify_variational_D.py
