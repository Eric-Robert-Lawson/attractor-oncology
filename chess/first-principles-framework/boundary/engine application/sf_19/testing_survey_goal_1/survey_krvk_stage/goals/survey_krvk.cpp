// Master goal file: the survey of KRvK. Loading it runs the survey once.
//
// Build, from the src folder:  make goal GOAL=goals/survey_krvk.cpp goals=yes
// Then, in the engine:         setoption name SyzygyPath value <folder of the tables>
//                              setoption name GoalFile value goals/survey_krvk.so
//
// The settings below are first-run choices and test values. Change them here, or add
// them to the build line, as in EXTRACXXFLAGS=-DSURVEY_EVERY=100

#include "goal.h"

#include "survey.h"

#ifndef SURVEY_PIECE
    #define SURVEY_PIECE ROOK  // QUEEN surveys KQvK
#endif
#ifndef SURVEY_NODES
    #define SURVEY_NODES 100000  // test value, stands for t
#endif
#ifndef SURVEY_EVERY
    #define SURVEY_EVERY 1  // 100 is the trial: every hundredth, nearest to mate first
#endif

namespace {

using namespace Stockfish;

void loaded(Engine& engine) {
    survey::run(engine, {SURVEY_PIECE, SURVEY_NODES, SURVEY_EVERY});
}

Move choose(Search::Worker&, Move native) {
    survey::chosen = native;
    return native;
}

const Goal goal = [] {
    Goal g;
    g.loaded = loaded;
    g.choose = choose;
    return g;
}();

}  // namespace

STOCKFISH_GOAL(goal)
