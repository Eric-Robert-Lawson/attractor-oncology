// Master goal file: survey and construction of priors in one pass. Loading it runs it
// once. The priors then stay in use in that engine session until the goal is let go.
//
// Build, from the src folder:  make goal GOAL=goals/survey_build.cpp goals=yes
// Then, in the engine:         setoption name SyzygyPath value <folder of the tables>
//                              setoption name GoalFile value goals/survey_build.so
//
// The settings below are test values. Change them here, or add them to the build line,
// as in EXTRACXXFLAGS=-DSB_UPTO=13

#include "goal.h"

#include "sb_run.h"

#ifndef SB_MATERIAL
    #define SB_MATERIAL KRvK
#endif
#ifndef SB_NODES
    #define SB_NODES 100000  // stands for t
#endif
#ifndef SB_UPTO
    #define SB_UPTO 0  // trial bound in half-moves; 0 is everything
#endif
#ifndef SB_DEPTH_LIMIT
    #define SB_DEPTH_LIMIT 31  // half-moves
#endif
#ifndef SB_MEMORY_MB
    #define SB_MEMORY_MB 512  // for the record of what each search reached
#endif
#ifndef SB_CONFIRM
    #define SB_CONFIRM 0  // 1: after closure, ask everything again as a check
#endif

#define SB_TEXT_(x) #x
#define SB_TEXT(x) SB_TEXT_(x)

namespace {

using namespace Stockfish;

sb::SyzygyReference reference;  // what judges a move
sb::Priors          priors;

void loaded(Engine& engine) {
    sb::run(engine,
            {SB_TEXT(SB_MATERIAL), SB_NODES, SB_UPTO, SB_DEPTH_LIMIT, SB_MEMORY_MB, SB_CONFIRM != 0},
            reference, priors);
}

bool arrive(Search::Worker&, Position& pos, Search::Stack* ss, Value, Value, Depth, Value& result) {
    return priors.arrive(pos, ss->ply, result);
}

void searchStarts(Position& root, Search::RootMoves& moves, Search::LimitsType&) {
    priors.root(root, moves);
}

Move choose(Search::Worker&, Move native) {
    sb::chosen = native;
    return native;
}

const Goal goal = [] {
    Goal g;
    g.loaded       = loaded;
    g.arrive       = arrive;
    g.searchStarts = searchStarts;
    g.choose       = choose;
    return g;
}();

}  // namespace

STOCKFISH_GOAL(goal)
