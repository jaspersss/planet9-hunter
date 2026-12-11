#!/bin/zsh
setopt pipefail null_glob
BUFFER_SIZE=${1:-2}

make || exit 1
mkdir -p data
touch data/completed_tiles.txt data/skipped_tiles.txt data/downloader.log
rm -f data/*.tmp data/.all_downloaded

caffeinate -i -w $$ &
CAFF_PID=$!

buffer_downloader() {
    for iy in {0..24}; do
        for ix in {0..39}; do
            while true; do
                READY=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | wc -l | tr -d ' ')
                if (( READY < BUFFER_SIZE )); then
                    break
                fi
                sleep 5
            done

            RA=$(.venv/bin/python -c "print(f'{75.0 + $ix * 0.25:.2f}')")
            DEC=$(.venv/bin/python -c "print(f'{12.0 + $iy * 0.25:.2f}')")
            TAG=$(echo "${RA}_${DEC}" | tr '.' 'p' | tr '-' 'm')
            TILE="data/tile_${TAG}.bin"

            if grep -qx "$TAG" data/completed_tiles.txt || grep -qx "$TAG" data/skipped_tiles.txt || [[ -f "$TILE" ]]; then
                continue
            fi

            echo "[$(date '+%H:%M:%S')] [DL] Start RA=$RA Dec=$DEC (buffer: $READY/$BUFFER_SIZE)" >> data/downloader.log
            nice -n 10 .venv/bin/python -u prep/fetch_and_pack.py --ra-start "$RA" --dec-start "$DEC" --nx 1 --ny 1 --max-frames 50 >> data/downloader.log 2>&1
            RC=$?

            if (( RC == 0 )); then
                if [[ ! -f "$TILE" ]]; then
                    echo "$TAG" >> data/skipped_tiles.txt
                fi
            else
                echo "[$(date '+%H:%M:%S')] [DL] Tijdelijke netwerkfout (code $RC) bij RA=$RA Dec=$DEC, wacht 20s..." >> data/downloader.log
                sleep 20
            fi
        done
    done
    touch data/.all_downloaded
}

DL_PID=""
cleanup() {
    echo ""
    echo "[Stop] Pipeline netjes afsluiten..."
    if [[ -n "$DL_PID" ]]; then
        pkill -P "$DL_PID" 2>/dev/null
        kill "$DL_PID" 2>/dev/null
        wait "$DL_PID" 2>/dev/null
    fi
    kill "$CAFF_PID" 2>/dev/null
    rm -f data/*.tmp
    READY=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | wc -l | tr -d ' ')
    DONE=$(wc -l < data/completed_tiles.txt | tr -d ' ')
    echo "[Stop] Klaar. Voltooid: $DONE tegels | Nog in buffer voor volgende nacht: $READY tegels."
    exit 0
}
trap cleanup INT TERM

echo "=== PLANET NINE PIPELINE (BUFFER: $BUFFER_SIZE TEGELS) ==="
echo "Voltooid tot nu toe: $(wc -l < data/completed_tiles.txt | tr -d ' ') tegels"
echo "Download-log live volgen: tail -f data/downloader.log"
echo "Stoppen in de ochtend: druk op Ctrl + C"
echo "---------------------------------------------------------"

buffer_downloader &
DL_PID=$!

READY=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | wc -l | tr -d ' ')
if (( READY < 1 )); then
    echo "Wachten op eerste tegel (bufferdoel: $BUFFER_SIZE tegels) voordat het rekenen start..."
    while true; do
        READY=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | wc -l | tr -d ' ')
        LAST_LINE=$(tail -n 1 data/downloader.log 2>/dev/null | tr -d '\r')
        printf "\r\033[K[Buffer: %2d/%d] %s" "$READY" "$BUFFER_SIZE" "${LAST_LINE:0:85}"
        if (( READY >= 1 )) || [[ -f data/.all_downloaded ]]; then
            echo ""
            break
        fi
        sleep 3
    done
fi

while true; do
    TILE=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | sort | head -n 1)

    if [[ -z "$TILE" ]]; then
        if [[ -f data/.all_downloaded ]]; then
            echo "=== Alle 1.000 tegels zijn gedownload en doorgerekend! ==="
            cleanup
        fi
        echo "[$(date '+%H:%M:%S')] Buffer tijdelijk leeg, wacht 10s op downloader..."
        sleep 10
        continue
    fi

    TAG=$(basename "$TILE" .bin | sed 's/^tile_//')
    GAIA="data/tile_${TAG}_gaia.bin"
    READY=$(find data -maxdepth 1 -name 'tile_*.bin' ! -name '*_gaia.bin' | wc -l | tr -d ' ')

    echo "=== [$(date '+%H:%M:%S')] Reken tegel $TAG (buffer: $READY/$BUFFER_SIZE) ===" | tee -a data/overnight_hunt.log
    if ./planet_hunter "$TILE" --no-inject "$GAIA" | tee -a data/overnight_hunt.log; then
        echo "$TAG" >> data/completed_tiles.txt
        rm -f "$TILE" "$GAIA"
    else
        cleanup
    fi
done
