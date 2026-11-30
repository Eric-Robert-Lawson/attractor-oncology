# Survey and prior construction in one pass: how to run

Survey goal file, statement 23. Six files that go in Stockfish `src/goals/`: `survey_build.cpp` and five `sb_*.h`. No engine or bridge file changes. Your 29 November survey files stay as they are.

## 1. Set the two folders

```
SF="$HOME/chess/boundary/stockfish"
TB="$HOME/chess/boundary/syzygy/tables"
```

## 2. Copy the files

Run from the folder that holds the unzipped `goals` folder.

```
cp goals/survey_build.cpp goals/sb_*.h "$SF/src/goals/"
cd "$SF/src"
```

## 3. Trial (mates up to 13 half-moves, 4,990 board states)

```
make goal GOAL=goals/survey_build.cpp goals=yes EXTRACXXFLAGS=-DSB_UPTO=13
printf 'setoption name SyzygyPath value %s\nsetoption name GoalFile value goals/survey_build.so\nquit\n' "$TB" | caffeinate -i ./stockfish
```

It is working if you see: the counts, `4990 board states to be asked`, `record of what each search reached: exact`, `round 1 done`, further rounds with fewer asks, `complete after ... rounds`, `written:`.

A board state is asked in the first round, and after that only when its last search reached a board state that has since gained a prior.

If you see `stopped:`, send me that line. If `make` shows an error, send me the output.

## 4. Full run

```
make goal GOAL=goals/survey_build.cpp goals=yes
printf 'setoption name SyzygyPath value %s\nsetoption name GoalFile value goals/survey_build.so\nquit\n' "$TB" | caffeinate -i ./stockfish
```

Keep the Mac awake and plugged in. The priors file is written only at the end, so a stopped run cannot resume.

## 5. Send me

Both files from `src`: `priors_KRvK_...txt` and `build_record_KRvK_...txt`.

## Settings

Added to the `make` line, as in `EXTRACXXFLAGS="-DSB_UPTO=13 -DSB_NODES=100000"`.

| Setting | Default | Meaning |
|---|---|---|
| `SB_MATERIAL` | `KRvK` | material, such as `KQvK` |
| `SB_NODES` | 100000 | positions searched per board state, a test value standing for t |
| `SB_UPTO` | 0 | trial bound in half-moves; 0 is everything |
| `SB_DEPTH_LIMIT` | 31 | written as d; a shorter limit than White's longest mate stops the run |
| `SB_MEMORY_MB` | 512 | memory for what each search reached; KRvK needs about 76 |
| `SB_CONFIRM` | 0 | 1 asks everything again after closure, as a check; costs about one more round |

## Playing with the priors

They stay in use after the run for as long as that engine session is open. Run `./stockfish` without `quit`, then give `position` and `go`. Loading a saved priors file is not built.

## What was checked here

Made-up network, Linux. **How many priors came out here means nothing.**

| Check | Result |
|---|---|
| Builds with g++, passes a clang syntax check | no warnings |
| Full KRvK at 1,000 positions per board state, against the previous code | same priors and record; 43,474 asks instead of 64,068 |
| Trial up to 7 half-moves at 100,000 positions, against the previous code | same priors and record; 3,797 asks instead of 9,219 |
| Everything asked again after closure (full run and trials) | no different move, no search that reached something else, no deviation |
| All 20,520 priors of the full run, by a separate Python program | no failures |
| Low memory (`SB_MEMORY_MB=1`) | same priors; more asks |
| KQvK, KBBvK short trials; pawns and KQvKR | run completed; stop with a message |

Not checked: macOS, the real network, KBBvK priors by the separate program. Playing the prior's move was tested on the previous code, and that part is unchanged.
