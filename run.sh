#!/bin/bash
# Solve 4x4, 6x6, 8x8 from scratch, each size guiding the next. "./run.sh 10" goes on to 10x10.
set -e; cd "$(dirname "$0")"; mkdir -p out; top=${1:-8}
for n in 4 6 8 10 12 14; do
  [ $n -gt $top ] && break
  g++ -O3 -march=native -fopenmp -DN=$n search.cpp -o out/search$n
  python3 start_family.py $((n/2)) > out/start$n.txt
  case $n in
    4) out/search4 --width 2000 --passes 6 --out out/sol4.txt < out/start4.txt;;
    6) out/search6 --width 300000 --passes 14 --beta 0.4 --alpha 1 --out out/sol6.txt < out/start6.txt;;
    8) uv run -q --with numpy python guide.py 8 out/guide8.bin 1:6:out/sol6.txt
       out/search8 --width 400000 --passes 16 --beta 0.6 --want 500 --guide out/guide8.bin --out out/sol8.txt < out/start8.txt;;
    *) uv run -q --with numpy python guide.py $n out/guide$n.bin 0.8:$((n-2)):out/sol$((n-2)).txt 0.2:$((n-4)):out/sol$((n-4)).txt
       out/search$n --width 400000 --passes 16 --beta 0.4 --alpha 0.3 --want 500 --guide out/guide$n.bin --out out/sol$n.txt < out/start$n.txt;;
  esac
  if [ $n = 4 ] || [ $n = 6 ]; then
    g++ -O3 -march=native -fopenmp -DN=$n expand.cpp -o out/expand$n
    out/expand$n out/start$n.txt out/sol$n.txt out/all$n.txt $([ $n = 4 ] && echo 60 || echo 80); mv out/all$n.txt out/sol$n.txt
  fi
  python3 verify.py $n out/sol$n.txt
done
