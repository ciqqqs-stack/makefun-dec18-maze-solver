[![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ciqqqs-stack/makefun-dec18-maze-solver/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ciqqqs-stack/makefun-dec18-maze-solver/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

# Fastest Python 3.13 Maze Shortest-Path Solver

Reads the mazes from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes one shortest-path length (or -1) per maze to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`). Hybrid solver: Manhattan distance for wall-free grids, bucket-queue A* (Manhattan heuristic, with expansion/f-growth caps and fallback) for low wall density, and smaller-frontier bidirectional BFS over a padded byte grid otherwise.

Referral code: jp78xf82
