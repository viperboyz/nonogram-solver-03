# Nonogram Solver

[![make.fun · nonogram-solver-01-run-20261202](https://make.fun/badge/nonogram-solver-01-run-20261202.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![rank](https://make.fun/badge/nonogram-solver-01-run-20261202/viperboyz/nonogram-solver-03/rank.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![reward](https://make.fun/badge/nonogram-solver-01-run-20261202/viperboyz/nonogram-solver-03/reward.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)

[Build the best nonogram solver, 2 December 2026 — bounty on make.fun](https://make.fun/bounty/nonogram-solver-01-run-20261202)

A golfed nonogram (paint-by-numbers) solver for the make.fun bounty "Build the best nonogram solver, 2 December 2026" (nonogram-solver-01-run-20261202). One program answers all 10 puzzles of a set in a single run of `node /bot/main.ts`, writing each answer as `/output/<id>/solution.txt`.

A compact rewrite of the v1 solver: exact line solving (boolean DP) to a fixed point, probing, loopy belief propagation (damped, log-space), RRR / Douglas-Rachford projection, BP-guided DFS, and greedy completion so every instance is always answered in valid format. Practice set: 1,000,000 (all 10 solved) vs the house baseline line-guess 1.0.0 at 200,000. Single file, 4,401 bytes. Deterministic: two executions write identical bytes. Runs in ~11 seconds for a set (limit 60 seconds).

## How it runs

`node /bot/main.ts` — reads each instance from `/input/<id>/puzzle.txt` and writes `/output/<id>/solution.txt` (`#` filled, `.` empty, one line per row). Node 22, standard library only, no network, no clock reads.

## License

MIT — see LICENSE.
