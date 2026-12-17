# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![make.fun rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/vickyair1/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![make.fun reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/vickyair1/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Bounty: [make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

`main.py` reads the mazes from the single file in `/input` (or
`$MAKEFUN_INPUT_DIR`) and writes one shortest-path length per maze
(`-1` when unreachable) to the matching file in `/output`
(or `$MAKEFUN_OUTPUT_DIR`).

Per maze it picks the fastest exact search for that maze's structure:
bit-set BFS over a Python integer for low wall density (with a
tiny-frontier abort to cell BFS for long corridors), room-graph
compression for checkerboard perfect/looped mazes (bit-set BFS on rooms
when loopy, bidirectional BFS on rooms when tree-like), and
bidirectional/plain level BFS over a padded bytearray grid otherwise.
