# KRvK survey: how to run

Four files that go in your Stockfish `src/goals/` folder: `numbering.h`, `distance.h`, `survey.h`, `survey_krvk.cpp`. No engine or bridge file changes, so no engine rebuild. They need the engine you already built with the final bridge patch and `goals=yes`.

## You need

`KRvK.rtbw` and `KRvK.rtbz` together in one folder. If you do not have them, the Lichess tablebase server (tablebase.lichess.ovh) hosts the Syzygy files.

## 1. Set the two folders

In Terminal, replace both paths with yours. These last until the window is closed.

```
SF="$HOME/path/to/Stockfish"
TB="$HOME/path/to/tables"
```

## 2. Copy the files

Run this from the folder that holds the unzipped `goals` folder.

```
cp goals/numbering.h goals/distance.h goals/survey.h goals/survey_krvk.cpp "$SF/src/goals/"
cd "$SF/src"
```

## 3. Trial run (every 100th board state, 247 of them)

```
make goal GOAL=goals/survey_krvk.cpp goals=yes EXTRACXXFLAGS=-DSURVEY_EVERY=100
printf 'setoption name SyzygyPath value %s\nsetoption name GoalFile value goals/survey_krvk.so\nquit\n' "$TB" | ./stockfish
```

It is working if you see these, in order:

- `399112 legal board states, 50015 after folding`
- progress lines
- `batch written to survey_KRvK_..._trial.txt`

If you see `stopped:`, send me that line. If `make` shows an error, send me the output.

## 4. Full run (24,692 board states)

Only after the trial works. Keep the Mac awake and plugged in. Nothing can be typed until it ends. Ctrl-C stops it, keeping the lines written so far, and it cannot resume.

```
make goal GOAL=goals/survey_krvk.cpp goals=yes
printf 'setoption name SyzygyPath value %s\nsetoption name GoalFile value goals/survey_krvk.so\nquit\n' "$TB" | caffeinate -i ./stockfish
```

## 5. Send me

The `survey_KRvK_...txt` file from `src` (not the trial one).

## Reading the file

- Lines starting with `#` give the setup. The **last** line gives the totals and the time taken.
- Each other line is one deviation: number, position, engine's move, kind, distance to mate before and after.
- Distances are in half-moves and count the engine's move.
- Kinds: `lost the win`, `slower`, `gave up the draw`.

## Settings (top of `survey_krvk.cpp`)

| Setting | Now | Meaning |
|---|---|---|
| `SURVEY_PIECE` | `ROOK` | `QUEEN` surveys KQvK |
| `SURVEY_NODES` | 100000 | positions searched per board state, a test value standing for t |
| `SURVEY_EVERY` | 1 | 100 is the trial |

## Where this differs from the plan you saw

- The time taken is on the last line, not at the top. It is not known until the run ends, and lines are written as they are found.
- The top of the file has a few extra lines: the build stamp, the counts, a line naming the judge, and the column names.
- The engine's `Threads`, `SyzygyProbeLimit` and `MultiPV` are set for the run and put back afterwards.

## What was checked here

Made-up network, Linux. **Move results from here mean nothing.**

| Check | Result |
|---|---|
| Builds with g++, passes a clang syntax check | no warnings |
| Numbers convert back; folding and unfolding (KRvK, KQvK) | no failures |
| Every legal move judgement against python-chess (KRvK, KQvK) | no differences |
| Distances against Syzygy (KRvK, KQvK) | agree |
| Two full KRvK runs at a small search size (1000) | same 18,353 lines |
| Every line of that batch against the checked judgements | no mismatches |
| Trial at the default search size | completed, 247 board states |
| No table path, or no `.rtbz` | stops with a message |

Not checked: the build on macOS, and the processor name line, which uses a macOS-only call.
