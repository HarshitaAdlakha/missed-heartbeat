#!/bin/sh
# Download the MIT-BIH Arrhythmia Database (v1.0.0) from PhysioNet into data/mitdb/.
# Licence: Open Data Commons Attribution License v1.0. Cite Moody & Mark (2001)
# and Goldberger et al. (2000).
set -e
mkdir -p data/mitdb
cd data/mitdb
wget -r -N -c -np -nH --cut-dirs=3 https://physionet.org/files/mitdb/1.0.0/
