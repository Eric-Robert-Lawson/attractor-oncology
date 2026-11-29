# Bridge stage 2

**Base:** Stockfish 19, tag `sf_19` (commit `edb0d9d`), unchanged. `stage2_r2.patch` applies to it by itself and includes stage 1. It replaces `stage2.patch`.

**What it adds:** a goal file can be loaded while the engine runs (`GoalFile` setting), and the engine asks it at points through the search. The points and their limits are written in `src/goal.h`.

## Correction in `stage2_r2.patch`

`stage2.patch` had no call when the engine finishes a board state. This is a search call, so it belongs to stage 2 and was added on 29 November.

- The goal receives the result about to be handed back and can change it. Allowing the change was the session's choice.
- The search memory keeps the engine's own result.
- It is not asked at the root or in a singular search.

## One goal file for both sides

Each search call shows whose move it is at the board state and whose search it is, so one goal file can serve both sides.

## Apply and build

From the Stockfish folder, with `<path>` replaced by where the patch is:

```
git apply <path>/stage2_r2.patch
cd src
make objclean
make -j 4 build goals=yes
make goal GOAL=goals/empty_goal.cpp goals=yes
make goal GOAL=goals/counting_goal.cpp goals=yes
```

## Check

From `src`:

```
./stockfish bench 2>&1 | grep Nodes
printf 'setoption name GoalFile value goals/counting_goal.so\nbench\nquit\n' | ./stockfish 2>&1 | grep -E "Nodes|counting"
```

## Result: 29 November 2026, MacBook Air

| Run | Board states searched | Per second |
|---|---|---|
| Unchanged release (stage 0) | 2497913 | 1869695 |
| `stage2.patch`, no goal | 2497913 | 1855804 |
| `stage2.patch`, counting goal | 2497913 | 1817986 |
| `stage2_r2.patch`, no goal | 2497913 | 1799649 |
| `stage2_r2.patch`, counting goal | 2497913 | 1793189 |

Each row is one run. Both `stage2_r2.patch` runs are about 3% below the `stage2.patch` run without a goal, and below the earlier goal-build runs. Whether the added call or the machine's state causes this is not established.

| Counting goal, `stage2_r2.patch` | Count |
|---|---|
| searches started | 51 |
| board states reached | 1980035 |
| end of line reached | 636121 |
| draw checks | 2702450 |
| shortcuts asked | 8096175 |
| first moves asked | 1136603 |
| moves asked | 4878070 |
| depths asked | 2249293 |
| evaluations | 951268 |
| stop checks | 4039 |
| moves chosen | 49 |
| results handed back | 2660277 |

The other eleven counts are the same as with `stage2.patch`.

## Note

The counting goal is a **sanity check** that the implementation behaves as it should and of its effect on speed. It is not a goal of the program. It is asked at the points and changes nothing.

In one run each, the change in speed between no goal and the counting goal was negligible. This does not exclude that the architecture changes speed within the window of acceptable deviation between runs.

The check shows that the calls are reached and that a goal which changes nothing leaves the search the same. It does not show that a goal which does change something has its intended effect on this machine.

## Not reached by stage 2

Batch, game start and end, P, holding priors, telling board states and segments apart.

## Carried to stage 3 and later

- Games may repeat (bridge file, statement 17 and reading 13).
- A pool of goal files under a protocol (bridge file, statement 18 and reading 14). Separately built goal files loaded together need a loader addition.
