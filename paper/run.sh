#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
export BRIDGE="$root/bridge"
mode=${1:?usage: run.sh cneo|dft|cc|500K|cc500K|g16|hdcpt2|mst NEW_DIRECTORY}
out=${2:?supply a new output directory}
case $mode in
  mst) : "${MSTOR:?absolute path to mstor.exe}" ;;
  hdcpt2) command -v g16 >/dev/null ;;
  cneo|dft|cc|g16|500K|cc500K) : "${GAUSSRATE:?absolute path to gaussrate.exe}" ;;
  *) exit 2 ;;
esac
backend=${DFT_BACKEND:-pyscf}
case $mode in
  g16|cc|cc500K) backend=g16 ;;
  dft|500K) [[ $backend == pyscf || $backend == g16 ]] || {
    echo "Expected DFT_BACKEND=pyscf or g16" >&2
    exit 2
  } ;;
  *) backend=pyscf ;;
esac
if [[ $backend == g16 ]]; then command -v g16 >/dev/null; fi
mkdir "$out"
out=$(cd "$out" && pwd)
case $mode in
  mst) exec "${PYTHON:-python3}" "$root/paper/prepare.py" mst "$out" "${3:-$out/../cneo}" "${4:-$out/../dft}" ;;
  hdcpt2) exec "${PYTHON:-python3}" "$root/paper/prepare.py" hdcpt2 "$out" "${3:-$out/../dft}" ;;
esac
cd "$root/inputs"
for deck in */*/*tr*.dat; do
  base=${deck%.dat}
  case $mode in
    cneo) [[ $base == */cneo_* ]] || continue ;;
    dft) [[ $base == */g16_m* ]] || continue ;;
    cc) [[ $base == */g16_CC_* ]] || continue ;;
    cc500K) [[ $base == H2+D/g16_CC_* ]] || continue ;;
    g16) [[ $base == */g16_* ]] || continue ;;
    500K) [[ $base == H2+D/* && $base != */g16_CC_* ]] || continue ;;
  esac
  dir=${base%/*}
  dest="$out/$dir"
  echo "$dir"
  mkdir -p "$dest"
  cp "$base.dat" "$dest/poly.fu5"
  for unit in {70..75}; do cp "$base.$unit" "$dest/esp.fu$unit"; done
  cp "$BRIDGE/mg3s.gbs" "$dest/"
  sed -i 's/ GRRESTART/ NOGRRESTART/' "$dest/esp.fu70"
  export METHOD=cneo
  if [[ $dir == *_epc ]]; then export METHOD=cneo-epc; fi
  if [[ $base == */g16_* ]]; then export METHOD=dft; fi
  if [[ $METHOD == dft && $backend == g16 ]]; then
    export METHOD=gaussian
  fi
  cp "$BRIDGE/shuttle" "$dest/"
  chmod +x "$dest/shuttle"
  if [[ $mode == 500K || $mode == cc500K ]]; then
    sed -i 's/^505\.18134715025906$/500.0/' "$dest/poly.fu5"
  fi
  (cd "$dest" && "$GAUSSRATE" > console 2>&1)
  if [[ $base == */g16_* ]]; then
    grep -q 'CVT/SCT' "$dest/poly.fu6"
    if grep -q 'ZPE is disabled' "$dest/poly.fu6"; then exit 1; fi
  else
    grep -q 'ZPE is disabled' "$dest/poly.fu6"
  fi
  grep -q 'END OF POLYRATE LONG OUTPUT' "$dest/poly.fu6"
  grep -q 'Forward rates' "$dest/poly.fu6"
  if [[ $METHOD == cneo-epc ]]; then
    "${PYTHON:-python3}" "$root/paper/prepare.py" epc "$dir" "$dest"
  fi
  if [[ $base == */ch4ohtr7 ]]; then test -s "$dest/TS.FChk"; fi
  cp "$dest/poly.fu6" "$out/$base.fu6"
done
