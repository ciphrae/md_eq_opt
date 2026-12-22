# md-optimal sliding puzzle solver

Finds solutions whose length equals the Manhattan distance (md), so they are optimal.
It cannot solve positions whose optimum is longer than md, and failing to find a
solution does not prove there is none.

Needs g++ with OpenMP, Python 3, and numpy (through `uv`) for guide.py.

    ./run.sh        # 4x4, 6x6, 8x8 from scratch
    ./run.sh 10     # continues to 10x10 (long, about 40 GB RAM)

## How it works
1. Every move must bring the moved tile closer to its goal. Boards with two tiles in
   their goal line in the wrong order are dropped.
2. `search.cpp` runs a beam through those boards, merging duplicates and keeping a
   random sample. Passes alternate start->goal and goal->start.
3. Each pass is steered by where the tiles were, at the same depth, in earlier passes.
4. `guide.py` stretches tile movements from smaller boards into a first guide.
5. `expand.cpp` grows a set of solutions by adding all md-optimal detours.

## Your own start position
    g++ -O3 -march=native -fopenmp -DN=6 search.cpp -o search6
    ./search6 --out sol.txt < start.txt          # numbers row by row, 0 = blank
    python3 verify.py 6 sol.txt start.txt

Goal: 1,2,3,... with the blank bottom right. N up to 15. guide.py only fits the
start_family.py positions (even sizes).

## Options of search
- `--width`   boards kept per depth (300000). More is slower but reaches further; memory is printed at startup
- `--passes`  number of passes (12)
- `--want`    stop after this many solutions
- `--beta`    pull of the guide (0.5); `--alpha` preference for boards with many paths (0.6)
- `--seed`, `--samples` (solutions extracted per successful pass), `--guide`, `--out`

"estimate" is a very noisy estimate of the total number of solutions; 0 means the pass died early.
