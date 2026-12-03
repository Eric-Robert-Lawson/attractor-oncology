# Survey code, stage B: how to run

Stage B covers step 4 of the plan: the walk back from the conditions, the certification check, and a placeholder catalog. It holds no priors, plays no move and starts no search. Stage A is unchanged and its files stay as they are. Five files go in the same folder, `src/goals/priors/` (`boundary.h`, `conditions.h` and `krvk.h` are stage A's, unchanged, included so this zip stands alone).

**Everything here is a demonstration of principle, not a requirement of the survey's code.** The choices it follows (C6, C16, C17, C18, C22) are practical and replaceable. The catalog's records (C19) are an open integrated specification: the record in this code is a placeholder. The table of working distances is scaffolding of this boundary and is not the approach's storage. Each file that carries one of these says so at its head.

## 1. What you need beyond stage A

The Syzygy files for KRvK (`KRvK.rtbw` and `KRvK.rtbz`) in one folder. The goal uses them only to compare against. If it does not find them it prints `syzygy not_checked` and still runs, but `check_b.py` needs them.

## 2. Copy and build

```
SF="$HOME/path/to/Stockfish"
cp -R goals/priors "$SF/src/goals/"
cd "$SF/src"
make goal GOAL=goals/priors/krvk_b.cpp goals=yes
```

## 3. Run

```
printf 'setoption name SyzygyPath value /path/to/syzygy/folder\nsetoption name GoalFile value goals/priors/krvk_b.so\nquit\n' | ./stockfish 2>&1 | tee stageB_output.txt
```

The default takes about four to five minutes on the machine I used. The slow part is the pass with no catalog at window 4, and the checks run again from their inputs. The last lines are `result PASS failures 0 syzygy agree` and `GoalFile: ... in use`.

**The window is a setting.** Add it to the build line to fit your machine, for example:

```
make goal GOAL=goals/priors/krvk_b.cpp goals=yes EXTRACXXFLAGS="-DSTAGE_B_WINDOWS=2,4,6 -DSTAGE_B_SCRATCH_MAX=2 -DSTAGE_B_REGENERATE_ROOTS=100"
```

`STAGE_B_WINDOWS` is the list of windows tried, in plies. `STAGE_B_SCRATCH_MAX` is the largest window also checked with no catalog, where each check stands alone. That pass takes about thirteen times longer for each two plies (window 6 took six minutes on mine and window 8 would take hours), so it stays small. `STAGE_B_REGENERATE_ROOTS` is how many board states have their checks run again from their inputs.

## 4. The independent check

`check_b.py` shares no code with the goal files. It builds the board states again with python-chess, takes every distance from the tables, folds by the eight symmetries its own way, and compares the layer counts, totals and certified counts that the goal printed.

```
pip3 install chess
python3 check_b.py stageB_output.txt /path/to/syzygy/folder     # about 40 seconds
```

It ends with `check_b.py PASS` or `FAIL`. It reads the windows that were run from the output, so it works with whatever settings you used.

## 5. Send me

`stageB_output.txt`, and the last lines `check_b.py` printed.

## Revision 2: the fix for drawn board states, and how to check it

**The bug.** A board state with White to move that is never won has no working distance (-1). The test logic read -1 as "within the window", so on a boundary with drawn White-to-move board states it reported them as missed. KRvK has none, so its results were right. A bishop or a knight alone has only draws, and showed it.

**The fix** is in `krvk_b.cpp` only: a distance counts as within the window only if it exists and is at most the window, and never-won board states are ordered last in the "nearest first" pass. The code of `walk.h` and `certify.h` is unchanged. The goal also takes the unit as a setting now, `STAGE_B_UNIT` (Rook by default, or Queen, Bishop, Knight), and names the boundary in each line. The KRvK figures are checked only for the rook. `check_b.py` takes the unit as a third word (R, Q, B or N, R if left out).

**Run the check.** Rebuild as in section 2 (the build line below is for the test), then run it for the bishop:

```
make goal GOAL=goals/priors/krvk_b.cpp goals=yes EXTRACXXFLAGS="-DSTAGE_B_UNIT=Bishop -DSTAGE_B_WINDOWS=2,4,6 -DSTAGE_B_SCRATCH_MAX=2 -DSTAGE_B_REGENERATE_ROOTS=50"
printf 'setoption name GoalFile value goals/priors/krvk_b.so\nquit\n' | ./stockfish 2>&1 | tee stageB_bishop.txt | grep -E "walk seeds|with_catalog|result"
```

It takes a few seconds. Expected: `KBvK walk seeds 0 ...`, `uncertain 24178 missed 0 wrong 0 wrong_move 0` at each window, and `result PASS failures 0`. With the old file the same run gave `missed 24178` and `result FAIL failures 96713`. Without the bishop table files it prints `syzygy not_checked`, and the result is still `PASS`. The file `expected_bishop_output.txt` is what I got.

Then rebuild the default (the plain build line of section 2) and run it again as in section 3. Its output should be the same as before apart from time. It is, in my session. The default run does not exercise the fix, since KRvK has no drawn White-to-move board state.

`session_output.txt` here is the default run after the fix. Not tested: a boundary with both won and drawn White-to-move board states, since the three-piece boundaries here are one or the other.

## What the goal file does

| Step | What it checks |
|---|---|
| Walk back (`walk.h`) | From the mates of the numbered conditions, nearest first. For each step back the goal names the board state before and the move; the engine's own move generator then plays forward from there, and the step counts only if one of its moves leads to where the walk came from. Black's board states join once every reply is won, one layer further. The working distances are compared with Syzygy over every board state. |
| Certification check (`certify.h`) | From each board state with White to move, every move of both sides is walked to the window, using only the engine's move generator. A line ends at mate, stalemate, the unit taken, a record that answers for the plies left, or the limit. The window deepens from 1 (C16). The answer is compared with the working distance (C22): a board state is certified exactly when its working distance is within the window, with the same distance and a first move that lands one layer nearer. |
| With the catalog | The same checks, nearest first, ending lines at records of earlier checks. The answers must be the same as with no catalog (where that was run), and match the working distances. |
| Run again | A sample of the checks, and of the other records, are run again from their inputs and must give the same record. |
| Ledger | The measured size of each part, and where the approach puts it. |

## The ledger

| Part | In this example | In the approach |
|---|---|---|
| Working distances (47,219 board states, 6 bits each, 283,314 bits) | memory | scaffolding of this boundary, not the approach's storage |
| Catalog records (placeholder, 25 bits each plus 12 per move) | memory | kept outside the priors, regenerable (exact check 28) |
| Check working memory (largest tree) | memory | transient during one check |
| Walk time | none | the progression's cost |

The catalog line is printed as a measured figure to show that a record per board state met is large at this size. It is a placeholder, and what a record should hold is open.

## Results

| | Mine | Yours |
|---|---|---|
| result | PASS failures 0 | PASS failures 0 |
| walk: reached_white / won_black / longest | 21959 / 25260 / 32 | same |
| syzygy | agree | not_checked (no table files found); agreed with your KRvK files in my session |
| certified at windows 2, 4, 6, 8, 10 | 189, 776, 1260, 1498, 2105 | same |
| missed / wrong / wrong_move (every window) | 0 / 0 / 0 | 0 / 0 / 0 |
| check_b.py | PASS | PASS (run in my session on your output with your files) |
