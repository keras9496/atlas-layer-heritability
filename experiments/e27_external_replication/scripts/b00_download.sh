#!/usr/bin/env bash
# e27 b00: 외부 GWAS 요약통계 내려받기. 형질마다 폴더 하나(exp4b/raw/<key>/). 이어받기와 재시도.
# 실행: bash b00_download.sh [k K]   (자료 뿌리는 AGA_DATA_POSIX; k K를 주면 번호를 K로 나눈 나머지가 k인 형질만)
set -u
kk="${1:-0}"; KK="${2:-1}"   # 여러 줄로 나눠 받을 때: bash b00_download.sh <k> <K>
HERE="$(cd "$(dirname "$0")" && pwd)"; D="${AGA_DATA_POSIX:-/d/AD_GWAS_Atlas_data}/exp4b"; mkdir -p "$D/raw" "$D/logs"
# 탭은 read가 공백으로 보아 빈 칸(controls)이 있으면 열이 밀린다. 그래서 탭을 '|'로 바꿔 읽는다.
tail -n +2 "$HERE/../external_gwas.tsv" | tr -d '\r' | tr '\t' '|' | while IFS='|' read -r key trait src build typ n1 n2 grp url; do
  [ -z "$url" ] && { echo "$key: 주소가 비어 있다"; continue; }
  num=$((10#${key#X})); [ $((num % KK)) -ne "$kk" ] && continue
  dir="$D/raw/$key"; mkdir -p "$dir"; f="$dir/$(basename "$url")"; [ "$key" = "X16" ] && f="$dir/ocd_noUKB_no23andMe.gz"
  [ -f "$f.done" ] && { echo "$key 있음"; continue; }
  ok=0
  for try in 1 2 3 4 5 6 7 8; do
    if curl -L -sS --fail -C - -A "curl" --retry 3 --retry-delay 20 --connect-timeout 60 -o "$f" "$url"; then ok=1; break; fi
    echo "$key 재시도 $try"; sleep 30
  done
  if [ $ok = 1 ]; then touch "$f.done"; echo "$key 완료 $(stat -c %s "$f") bytes $(date +%H:%M:%S)"; else echo "$key 실패"; fi
  sleep 5
done
echo "끝 $(date +%H:%M:%S)"
