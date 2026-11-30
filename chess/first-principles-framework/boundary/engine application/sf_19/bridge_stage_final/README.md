# Stockfish 19 bridge, final stage

**Patch:** `bridge_stage_final.patch`. It applies by itself to unchanged Stockfish 19, tag `sf_19` (commit `edb0d9d`), and replaces every earlier stage patch.

The engine changes are those of `stage2_r2.patch`. This patch adds a note in `src/goal.h` and the sanity game files.

## What the bridge provides

- A goal file, written in C++, is loaded while the engine runs (`GoalFile` setting).
- The engine asks it at points through the search. The points and their limits are written in `src/goal.h`.
- A goal file has the engine's full access.
- With no goal loaded, the engine behaves natively.

## What the bridge does not specify

The variable goal front and the formation of the priors are outside the scope of the bridge. The patch holds no F, P, loop or priors. These are goal code, and none is written yet beyond the tests. A missing call point would take an engine rebuild.

## How the goal pool works

A **master goal file** orchestrates. It includes the pieces it uses, decides which is used when and what passes between them, and carries the one `STOCKFISH_GOAL` line. Pieces leave that line out. The engine holds one goal at a time and fixes no order among pieces.

Example: `src/goals/null_game_goal.cpp` (master) includes `src/goals/game.h` (piece). One command builds the master with its pieces.

## Apply and build

From the Stockfish folder, with `<path>` replaced by where the patch is:

```
git apply <path>/bridge_stage_final.patch
cd src
make objclean
make -j 4 build goals=yes
make goal GOAL=goals/null_game_goal.cpp goals=yes
```

Without `goals=yes`, goal loading is left out. After rebuilding the engine, build the goal files again.

## Sanity test: a null game

From `src`:

```
./stockfish bench 2>&1 | grep Nodes
printf 'setoption name GoalFile value goals/null_game_goal.so\nsetoption name GoalFile value goals/null_game_goal.so\nquit\n' | ./stockfish 2>&1 | grep "null game"
```

The goal changes no move. Loading it plays one game with the engine's own moves, from king and rook against king, each move searched to depth 10. The start and depth are test values, not choices of the program. The command loads it twice, which shows whether the same game repeats.

The game piece is a test, not F. It ends on mate, stalemate, the 50-move rule, threefold repetition, or a lone minor piece or less. Both sides share one search memory.

**Expected:** `bench` 2497913, and two games each ending with a result.

## Results

| Run | Where | Outcome |
|---|---|---|
| `stage2_r2.patch`, `bench`, no goal | MacBook Air, 29 November 2026 | 2497913, 1799649 per second, one run |
| `stage2_r2.patch`, `bench`, counting goal | MacBook Air, 29 November 2026 | 2497913, 1793189 per second, one run |
| Null game with this patch | session, made-up network | played to a result, same game both times |
| This patch, `bench`, no goal | MacBook Air, 29 November 2026 | 2497913, 1824626 per second, one run |
| Null game with this patch | MacBook Air, 29 November 2026 | drawn by the 50-move rule after 100 half moves, the same game both times |

About these results:

- The engine code is that of `stage2_r2.patch`. It ran at 1799649 per second then and 1824626 now, one run each, which suggests the earlier lower figure came from the machine and not the added call.
- The game was drawn with White still a rook ahead. Near the end, White's mates in 4, 3 and 2 moves each needed one half move more than the 50-move rule allowed. This check found no fault in the test piece.
- The game's moves were not compared with a run of the engine without the patch.
