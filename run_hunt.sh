#!/bin/zsh
set -e

make
mkdir -p data
touch data/completed_tiles.txt

echo "=== START DOORLOPENDE PLANET NINE JACHT (HERVATBAAR) ==="
echo "Al voltooid: $(wc -l < data/completed_tiles.txt | tr -d ' ') tegels"
echo "Stoppen in de ochtend: druk op Ctrl + C"
echo "--------------------------------------------------------"

RA_START=75.0
DEC_START=12.0
STEP=0.25

caffeinate -i zsh -c 'set -e; 
CURRENT_TILE=""
CURRENT_GAIA=""

cleanup() {
    echo ""
    echo "[Stop] Afgebroken door gebruiker. Ruim onafgemaakte tegel op..."
    [[ -n "$CURRENT_TILE" ]] && rm -f "$CURRENT_TILE"
    [[ -n "$CURRENT_GAIA" ]] && rm -f "$CURRENT_GAIA"
    echo "[Stop] Klaar. Start de volgende nacht gewoon opnieuw met ./run_hunt.sh"
    exit 0
}
trap cleanup INT TERM

for iy in {0..24}; do
    for ix in {0..39}; do
        RA=$(.venv/bin/python -c "print(f'\''{75.0 + $ix * 0.25:.2f}'\'')")
        DEC=$(.venv/bin/python -c "print(f'\''{12.0 + $iy * 0.25:.2f}'\'')")
        TAG=$(echo "${RA}_${DEC}" | tr "." "p" | tr "-" "m")

        # Sla over als deze tegel in een eerdere nacht al is gedaan
        if grep -qx "$TAG" data/completed_tiles.txt; then
            continue
        fi

        CURRENT_TILE="data/tile_${TAG}.bin"
        CURRENT_GAIA="data/tile_${TAG}_gaia.bin"

        echo "=== [$(date "+%H:%M:%S")] Start tegel RA=$RA Dec=$DEC ==="
        .venv/bin/python prep/fetch_and_pack.py --ra-start "$RA" --dec-start "$DEC" --nx 1 --ny 1

        if [[ -f "$CURRENT_TILE" ]]; then
            ./planet_hunter "$CURRENT_TILE" --no-inject "$CURRENT_GAIA"
            rm -f "$CURRENT_TILE" "$CURRENT_GAIA"
        fi

        # Markeer als voltooid (ook als er te weinig ZTF-frames waren, zodat hij die niet blijft proberen)
        echo "$TAG" >> data/completed_tiles.txt
        CURRENT_TILE=""
        CURRENT_GAIA=""
    done
done
' | tee -a data/overnight_hunt.log
