// A piece, not a goal file by itself. The survey as an operation of F.
//
//   priors    the judge: the distances built back from the mates, checked against Syzygy.
//             The engine never sees them. Both sides are judged against the same ones.
//   engines   the engine under test, in both places
//   goal      what is searched, how a move is judged, what is kept in the batch
//
// Each representative is searched on its own: the count of the 50-move rule at zero,
// no move history, search memory cleared, one thread, the engine's own table use off.
// The engine is asked in the representative's orientation only.
//
// What it keeps (the batch): one line for each deviation.
//   White: lost the win, or wins more slowly.
//   Black: gave up a draw it had.
// It builds no priors, certifies nothing and writes no d.

#ifndef SURVEY_SURVEY_H_INCLUDED
#define SURVEY_SURVEY_H_INCLUDED

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <sys/utsname.h>
#ifdef __APPLE__
    #include <sys/sysctl.h>
#endif

#include "engine.h"
#include "goal.h"
#include "misc.h"
#include "search.h"
#include "syzygy/tbprobe.h"
#include "thread.h"
#include "uci.h"

#include "distance.h"
#include "numbering.h"

namespace survey {

struct Settings {
    PieceType     piece;  // ROOK or QUEEN
    std::uint64_t nodes;  // board states the engine may search for each one surveyed (stands for t)
    int           every;  // 1 surveys all; 100 surveys every hundredth, as a trial
};

// The master's choose point hands in the move the engine settled on
inline Move chosen = Move::none();

inline double milliseconds() {
    return std::chrono::duration<double, std::milli>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

inline void say(const std::string& text) { sync_cout << "info string survey: " << text << sync_endl; }

inline std::string option(Engine& engine, const char* name) {
    return std::string(engine.get_options()[name]);
}

inline int number_option(Engine& engine, const char* name) {
    return int(engine.get_options()[name]);
}

inline void set_option(Engine& engine, const std::string& name, const std::string& value) {
    std::istringstream is("name " + name + " value " + value);
    engine.get_options().setoption(is);
}

// Settings the survey needs, put back afterwards. Search output is silenced.
class Quiet {
   public:
    explicit Quiet(Engine& e) :
        engine(e),
        threads(std::to_string(number_option(e, "Threads"))),
        probeLimit(std::to_string(number_option(e, "SyzygyProbeLimit"))),
        multiPv(std::to_string(number_option(e, "MultiPV"))),
        updates(e.updateContext),
        verify(e.onVerifyNetwork) {
        set_option(e, "Threads", "1");
        set_option(e, "SyzygyProbeLimit", "0");
        set_option(e, "MultiPV", "1");
        e.set_on_update_no_moves([](const auto&) {});
        e.set_on_update_full([](const auto&) {});
        e.set_on_iter([](const auto&) {});
        e.set_on_bestmove([](std::string_view, std::string_view) {});
        e.set_on_verify_network([](std::string_view) {});
    }
    ~Quiet() {
        engine.wait_for_search_finished();
        engine.updateContext   = updates;
        engine.onVerifyNetwork = verify;
        set_option(engine, "Threads", threads);
        set_option(engine, "SyzygyProbeLimit", probeLimit);
        set_option(engine, "MultiPV", multiPv);
    }

   private:
    Engine&                               engine;
    std::string                           threads, probeLimit, multiPv;
    Search::SearchManager::UpdateContext  updates;
    std::function<void(std::string_view)> verify;
};

struct Answer {
    Move          move;
    std::uint64_t nodes;
    bool          usedTables;
};

// The engine under test, asked about one board state with nothing carried over
inline Answer ask(Engine& engine, const std::string& position, std::uint64_t nodes) {
    engine.wait_for_search_finished();

    // The two parts of the engine's own clearing that hold search memory.
    // (search_clear also reopens the table files, which holds none.)
    engine.tt.clear(engine.threads);
    engine.threads.clear();

    engine.set_position(position, {});

    Search::LimitsType limits;
    limits.startTime = now();
    limits.nodes     = nodes;

    chosen = Move::none();
    engine.go(limits);
    engine.wait_for_search_finished();

    const auto& worker = *engine.threads.main_thread()->worker;
    return {chosen, engine.threads.nodes_searched(),
            worker.tbConfig.rootInTB || engine.threads.tb_hits() > 0};
}

struct Unit {
    int number;
    int order;  // distance to mate, nearest first
};

// The goal's choice of what is searched: every White to move board state, and Black to
// move only where Black can both hold the draw and give it up. Back to front.
inline std::vector<Unit> units(PieceType piece, const Distances& distances) {
    std::vector<Unit> out;

    for (int n : distances.representatives)
    {
        const State s = state(n);

        if (s.side == WHITE)
        {
            if (distances.won(n))
                out.push_back({n, distances.to_mate(n)});
            continue;
        }

        if (distances.won(n))
            continue;  // no draw to give up

        int nearest = -1;
        for (const Reply& r : replies(piece, s).list)
            if (r.next >= 0 && distances.won(r.next)
                && (nearest < 0 || distances.to_mate(r.next) < nearest))
                nearest = distances.to_mate(r.next);

        if (nearest >= 0)
            out.push_back({n, nearest + 1});
    }

    std::stable_sort(out.begin(), out.end(),
                     [](const Unit& a, const Unit& b) { return a.order < b.order; });
    return out;
}

// The goal's judgement of a move. `before` and `after` are distances to mate, counting
// the engine's move, so equal means nothing was lost. -1 stands for a draw.
struct Judgement {
    const char* kind;  // nullptr: no deviation
    int         before, after;
};

inline Judgement
judge(PieceType piece, const Distances& distances, int n, Move move) {
    const State s = state(n);

    for (const Reply& r : replies(piece, s).list)
    {
        if (r.move != move)
            continue;

        const bool won   = r.next >= 0 && distances.won(r.next);
        const int  after = won ? distances.to_mate(r.next) + 1 : -1;

        if (s.side == WHITE)
        {
            const int before = distances.to_mate(n);
            if (!won)
                return {"lost the win", before, after};
            return {after > before ? "slower" : nullptr, before, after};
        }
        return {won ? "gave up the draw" : nullptr, -1, after};
    }
    return {"move not recognized", -1, -1};
}

inline std::string shown(int distance) {
    return distance < 0 ? std::string("draw") : std::to_string(distance);
}

inline std::string machine() {
    std::string out;
    utsname     u;
    if (uname(&u) == 0)
        out = std::string(u.sysname) + " " + u.release + " " + u.machine;

#ifdef __APPLE__
    char   brand[256] = {};
    size_t size       = sizeof brand - 1;
    if (sysctlbyname("machdep.cpu.brand_string", brand, &size, nullptr, 0) == 0)
        out += std::string(", ") + brand;
#else
    std::ifstream info("/proc/cpuinfo");
    for (std::string line; std::getline(info, line);)
        if (line.rfind("model name", 0) == 0)
        {
            out += "," + line.substr(line.find(':') + 1);
            break;
        }
#endif
    return out + ", " + std::to_string(std::thread::hardware_concurrency()) + " cores";
}

inline std::string stamp_of_now(const char* format) {
    const std::time_t t = std::time(nullptr);
    char              text[64];
    std::strftime(text, sizeof text, format, std::localtime(&t));
    return text;
}

// F. The batch is written as it is found, so a stopped run keeps what it had.
inline void run(Engine& engine, const Settings& settings) {
    const PieceType   piece    = settings.piece;
    const std::string boundary = boundary_name(piece);
    const auto        stop     = [](const std::string& why) { say("stopped: " + why); };

    if (Tablebases::MaxCardinality < 3)
        return stop("no table files are open. Set SyzygyPath to their folder, then load the goal");

    say(boundary + ": building distances back from the mates");
    Distances priors;
    priors.build(piece);

    say("checking them against Syzygy");
    const std::string disagreement = priors.check_against_syzygy(piece);
    if (!disagreement.empty())
        return stop(disagreement);

    // Within the 50-move rule from a count of zero, or this survey does not apply
    if (priors.longest > 100)
        return stop("a mate here needs more than 100 half-moves");

    const std::vector<Unit> all = units(piece, priors);
    std::vector<Unit>       todo;
    for (std::size_t i = 0; i < all.size(); i += std::size_t(std::max(1, settings.every)))
        todo.push_back(all[i]);

    int whiteReps = 0;
    for (int n : priors.representatives)
        whiteReps += state(n).side == WHITE;

    std::ostringstream counted;
    counted << priors.legalStates << " legal board states, " << priors.representatives.size()
            << " after folding (" << whiteReps << " White to move, "
            << priors.representatives.size() - whiteReps << " Black to move), " << priors.mates
            << " mates, " << priors.stalemates << " stalemates, longest mate " << priors.longest
            << " half-moves";
    say(counted.str());

    const std::string name = "survey_" + boundary + "_" + stamp_of_now("%Y%m%d_%H%M%S")
                           + (settings.every > 1 ? "_trial" : "") + ".txt";
    std::ofstream batch(name);
    if (!batch)
        return stop("cannot write " + name + " in this folder");

    const Quiet quiet(engine);

    batch << "# survey of " << boundary << ", " << stamp_of_now("%Y-%m-%d %H:%M") << "\n"
          << "# t, stood in for by positions the engine searches for each board state: " << settings.nodes << "\n"
          << "# surveyed: " << todo.size() << " of " << all.size()
          << (settings.every > 1 ? " (trial: every " + std::to_string(settings.every) + ")" : "")
          << "\n"
          << "# engine: " << engine_version_info() << ", network "
          << option(engine, "EvalFile") << "\n"
          << "# settings: Threads 1, Hash " << number_option(engine, "Hash")
          << ", SyzygyProbeLimit 0, MultiPV 1, Skill Level "
          << number_option(engine, "Skill Level") << ", UCI_LimitStrength "
          << number_option(engine, "UCI_LimitStrength") << "\n"
          << "# each board state: count zero, no move history, search memory cleared\n"
          << "# machine: " << machine() << "\n"
          << "# build: " << GOAL_BUILD_STAMP << "\n"
          << "# judge: distances back from the mates, equal to Syzygy on every representative\n"
          << "# counted: " << counted.str() << "\n"
          << "# distances are to mate, in half-moves, counting the engine's move\n"
          << "# number\tposition\tmove\tkind\tbefore\tafter" << std::endl;

    int          lost = 0, slower = 0, gaveUp = 0, done = 0;
    double       longestMs = 0;
    const double started   = milliseconds();
    const int    report    = std::max<int>(1, std::min<int>(1000, int(todo.size()) / 10));

    for (const Unit& unit : todo)
    {
        const std::string position = fen(piece, state(unit.number));

        const double from   = milliseconds();
        const Answer answer = ask(engine, position, settings.nodes);
        longestMs           = std::max(longestMs, milliseconds() - from);

        if (answer.usedTables)
            return stop("the engine's search used the tables, so the result would not be its own");
        if (answer.move == Move::none())
            return stop("no move came back for " + position);

        const Judgement j = judge(piece, priors, unit.number, answer.move);
        if (j.kind)
        {
            const std::string kind = j.kind;
            if (kind == "lost the win")
                ++lost;
            else if (kind == "slower")
                ++slower;
            else if (kind == "gave up the draw")
                ++gaveUp;
            else
                return stop("unexpected answer for " + position);

            batch << unit.number << "\t" << position << "\t"
                  << UCIEngine::move(answer.move, false) << "\t" << kind << "\t"
                  << shown(j.before) << "\t" << shown(j.after) << std::endl;
        }

        if (++done % report == 0 || done == int(todo.size()))
        {
            std::ostringstream line;
            line << done << " of " << todo.size() << ", deviations " << lost + slower + gaveUp
                 << ", " << int((milliseconds() - started) / 1000) << " s";
            say(line.str());
        }
    }

    const double total = milliseconds() - started;

    std::ostringstream totals;
    totals << "complete: " << done << " surveyed; White lost the win " << lost << ", White slower "
           << slower << ", Black gave up the draw " << gaveUp << "; time per board state "
           << total / std::max(1, done) << " ms on average, " << longestMs << " ms at most; "
           << int(total / 1000) << " s in all";

    batch << "# " << totals.str() << std::endl;
    say(totals.str());
    say("batch written to " + name);
}

}  // namespace survey

#endif  // #ifndef SURVEY_SURVEY_H_INCLUDED
