#!/bin/zsh
set -e

make
mkdir -p data

if [[ ! -f "data/data_cube.bin" ]]; then
    echo "Geen data_cube.bin gevonden; genereer eerst synthetische testkubus..."
    .venv/bin/python prep/fetch_and_pack.py --synthetic
fi

echo "Start Planet Nine Hunter op alle M5-cores..."
caffeinate -i ./planet_hunter data/data_cube.bin | tee data/run.log
