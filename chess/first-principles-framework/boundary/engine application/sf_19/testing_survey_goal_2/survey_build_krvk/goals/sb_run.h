// A piece, not a goal file by itself. Survey and construction of priors in one pass, as
// an operation of F (survey goal file, statement 23).
//
//   priors    those built so far, met by the engine in its search
//   engines   the engine under test, in both places
//   goal      back to front: ask, judge against the reference, add a prior where the
//             move is not optimal. A board state is asked again only when something
//             its last search reached has gained a prior, until none is left
//
// Each board state is asked in the representative's orientation: the count of the
// 50-move rule at zero, no move history, search memory cleared, one thread, the
// engine's own table use off.
//
// Nothing here depends on which pieces the material holds.

#ifndef SB_RUN_H_INCLUDED
#define SB_RUN_H_INCLUDED

#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "goal.h"
#include "syzygy/tbprobe.h"
#include "uci.h"

#include "sb_engine.h"
#include "sb_material.h"
#include "sb_priors.h"
#include "sb_reference.h"

namespace sb {

struct Settings {
    std::string   material;    // such as KRvK
    std::uint64_t nodes;       // board states the engine may search for each one asked (stands for t)
    int           upto;        // 0: everything. Otherwise only up to this many half-moves, as a trial
    int           depthLimit;  // written as d. A limit shorter than the longest mate is not specified yet
    int           memoryMb;    // for the record of what each search reached
    bool          confirm;     // after closure, ask everything again as a check (costs a full round)
};

struct Unit {
    int number;
    int order;  // distance to mate, nearest first
};

// Every White to move board state White wins, and every Black to move one where Black
// can both hold the draw and give it up. Back to front.
inline std::vector<Unit> units(const Material& m, const Reference& ref, int upto) {
    std::vector<Unit> out;

    for (int n : ref.representatives)
    {
        const State s = m.state(n);

        if (s.side == WHITE)
        {
            if (ref.wins(n))
                out.push_back({n, ref.distance(n)});
            continue;
        }

        if (ref.wins(n))
            continue;  // no draw to give up

        int nearest = -1;
        for (const Reply& r : replies(m, s).list)
        {
            if (r.leaves)
                continue;
            const int to = m.fold(r.state).number;
            if (ref.wins(to) && (nearest < 0 || ref.distance(to) < nearest))
                nearest = ref.distance(to);
        }
        if (nearest >= 0)
            out.push_back({n, nearest + 1});
    }

    if (upto > 0)
        out.erase(std::remove_if(out.begin(), out.end(),
                                 [&](const Unit& u) { return u.order > upto; }),
                  out.end());

    std::stable_sort(out.begin(), out.end(),
                     [](const Unit& a, const Unit& b) { return a.order < b.order; });
    return out;
}

// `before` and `after` are distances to mate, counting the move. -1 stands for a draw.
struct Judgement {
    const char* kind;  // nullptr: optimal
    int         before, after;
};

inline Judgement judge(const Material& m, const Reference& ref, int n, Move move) {
    const State s = m.state(n);

    for (const Reply& r : replies(m, s).list)
    {
        if (r.move != move)
            continue;

        const int  to    = r.leaves ? -1 : m.fold(r.state).number;
        const bool won   = to >= 0 && ref.wins(to);
        const int  after = won ? ref.distance(to) + 1 : -1;

        if (s.side == WHITE)
        {
            const int before = ref.distance(n);
            if (!won)
                return {"lost the win", before, after};
            return {after > before ? "slower" : nullptr, before, after};
        }
        return {won ? "gave up the draw" : nullptr, -1, after};
    }
    return {"not recognized", -1, -1};
}

// The moves that keep to the optimal line: for White the shortest, for Black the longest
inline std::vector<Reply>
optimal(const Material& m, const Reference& ref, const State& s) {
    const int          here = ref.distance(m.fold(s).number);
    std::vector<Reply> out;
    for (const Reply& r : replies(m, s).list)
    {
        if (r.leaves)
            continue;
        const int to = m.fold(r.state).number;
        if (ref.wins(to) && ref.distance(to) == here - 1)
            out.push_back(r);
    }
    std::sort(out.begin(), out.end(),
              [&](const Reply& a, const Reply& b) { return m.number(a.state) < m.number(b.state); });
    return out;
}

// The destination of the line from a board state. A prior on the way hands on its own
// destination; between priors the line is the optimal one with the lowest numbers.
inline int destination_from(const Material& m, const Reference& ref, const Priors& priors, State s) {
    while (ref.distance(m.fold(s).number) > 0)
    {
        if (s.side == WHITE)
        {
            const Folded f = m.fold(s);
            const Entry* e = priors.find(f.number);
            if (e && e->destination >= 0)
                return m.number(m.moved(m.state(e->destination), f.transform, true));
        }
        s = optimal(m, ref, s).front().state;
    }
    return m.number(s);
}

// Move, child and destination of every prior, once nothing more is added
inline std::string finish(const Material& m, const Reference& ref, Priors& priors) {
    std::vector<std::pair<int, int>> order;  // distance (-1: Black's draws), number
    for (const auto& [n, e] : priors.entries)
        order.push_back({m.state(n).side == WHITE ? ref.distance(n) : -1, n});
    std::sort(order.begin(), order.end());

    std::set<int> linked;  // fold classes some prior already links to

    for (const auto& [distance, n] : order)
    {
        const State s = m.state(n);
        Entry&      e = priors.entries[n];

        if (s.side == BLACK)
        {
            // A move that holds the draw, one that ends the matter first
            int bestRank = -1;
            for (const Reply& r : replies(m, s).list)
            {
                if (!r.leaves && ref.wins(m.fold(r.state).number))
                    continue;
                const bool ends   = r.leaves || replies(m, r.state).list.empty();
                const int  number = r.material.number(r.state);
                const int  rank   = ends ? 1 : 0;
                if (rank > bestRank || (rank == bestRank && number < e.child))
                {
                    bestRank     = rank;
                    e.child      = number;
                    e.childWhere = r.leaves ? r.material.name() : "";
                    e.move       = r.move;
                }
            }
            if (bestRank < 0)
                return "no drawing move at " + m.fen(s);
            e.destination      = e.child;
            e.destinationWhere = e.childWhere;
            continue;
        }

        // White's optimal moves, then Black's longest replies. A child not yet linked
        // to is taken first, then the lowest number.
        bool  fresh = false;
        State childState;
        for (const Reply& r : optimal(m, ref, s))
        {
            std::vector<State> ends;
            if (ref.distance(m.fold(r.state).number) == 0)
                ends.push_back(r.state);  // mate: the child is the destination
            else
                for (const Reply& q : optimal(m, ref, r.state))
                    ends.push_back(q.state);

            for (const State& c : ends)
            {
                const int  number = m.number(c);
                const bool isNew  = !linked.count(m.fold(c).number);
                if (e.child < 0 || (isNew && !fresh) || (isNew == fresh && number < e.child))
                {
                    fresh      = isNew;
                    e.child    = number;
                    e.move     = r.move;
                    childState = c;
                }
            }
        }
        if (e.child < 0)
            return "no optimal move at " + m.fen(s);

        linked.insert(m.fold(childState).number);
        e.destination = destination_from(m, ref, priors, childState);
    }
    return "";
}

inline std::string place(const std::string& where, int number) {
    return where.empty() ? std::to_string(number) : where + ":" + std::to_string(number);
}

inline std::string shown(int distance) {
    return distance < 0 ? std::string("draw") : std::to_string(distance);
}

// F
inline void
run(Engine& engine, const Settings& settings, Reference& ref, Priors& priors) {
    Material    m;
    const auto  stop = [&](const std::string& why) {
        engine.wait_for_search_finished();
        priors.clear();
        say("stopped: " + why);
    };

    priors.clear();

    std::string why = Material::parse(settings.material, m);
    if (!why.empty())
        return stop(why);
    priors.material = m;

    say(m.name() + ": building distances back from the mates, then checking them against Syzygy");
    why = ref.build(m);
    if (!why.empty())
        return stop(why);

    if (ref.longest > 100)
        return stop("a mate here needs more than 100 half-moves");
    const std::vector<Unit> all = units(m, ref, settings.upto);

    // Only White's priors are certified to a depth: Black's hold a draw at once
    int deepest = 0;
    for (const Unit& u : all)
        if (m.state(u.number).side == WHITE)
            deepest = std::max(deepest, u.order);
    if (deepest > settings.depthLimit)
        return stop("White's longest mate here is " + std::to_string(deepest)
                    + " half-moves and the depth limit " + std::to_string(settings.depthLimit)
                    + ". A shorter limit than that is not specified yet");

    std::ostringstream counted;
    counted << ref.legalStates << " legal board states, " << ref.representatives.size()
            << " after folding, " << ref.mates << " mates, " << ref.stalemates
            << " stalemates, longest mate " << ref.longest << " half-moves";
    say(counted.str());
    say("reference: " + ref.name());
    say(std::to_string(all.size()) + " board states to be asked"
        + (settings.upto ? " (trial: up to " + std::to_string(settings.upto) + " half-moves)" : ""));

    const std::string stamp = stamp_of_now("%Y%m%d_%H%M%S");
    const std::string tail  = m.name() + "_" + stamp + (settings.upto ? "_trial" : "") + ".txt";
    std::ofstream     record("build_record_" + tail);
    if (!record)
        return stop("cannot write in this folder");

    const Quiet quiet(engine);

    std::ostringstream setup;
    setup << "# material " << m.name() << ", " << stamp_of_now("%Y-%m-%d %H:%M") << "\n"
          << "# t, stood in for by positions the engine searches for each board state: "
          << settings.nodes << "\n"
          << "# depth limit, written as d: " << settings.depthLimit << " half-moves (test value)\n"
          << "# trial bound: " << (settings.upto ? std::to_string(settings.upto) + " half-moves" : "none")
          << "\n"
          << "# engine: " << engine_version_info() << ", network " << option(engine, "EvalFile") << "\n"
          << "# settings: Threads 1, Hash " << number_option(engine, "Hash")
          << ", SyzygyProbeLimit 0, MultiPV 1, Skill Level " << number_option(engine, "Skill Level")
          << ", UCI_LimitStrength " << number_option(engine, "UCI_LimitStrength") << "\n"
          << "# each board state: count zero, no move history, search memory cleared\n"
          << "# machine: " << machine() << "\n"
          << "# build: " << GOAL_BUILD_STAMP << "\n"
          << "# reference: " << ref.name() << "\n"
          << "# counted: " << counted.str() << "\n";

    record << setup.str() << "# distances are to mate, in half-moves, counting the engine's move\n"
           << "# round\tnumber\tposition\tmove\tkind\tbefore\tafter" << std::endl;

    std::vector<int> numbersOfUnits;
    for (const Unit& u : all)
        numbersOfUnits.push_back(u.number);
    priors.scope(numbersOfUnits, std::size_t(settings.memoryMb) * 1000000);

    const std::string scoping = std::string("record of what each search reached: ")
                              + (priors.exact() ? "exact" : "shared bits, which asks again more than needed");
    say(scoping);
    record << "# " << scoping << std::endl;

    const double      started = milliseconds();
    const std::size_t count   = all.size();

    std::vector<Reach> reach(count);                // of the last search of each unit
    std::vector<Move>  answered(count, Move::none());

    // One unit asked and judged, recording what its search reached
    const auto one = [&](std::size_t u, Reach& out, Answer& answer, Judgement& j) {
        const std::string position = m.fen(m.state(all[u].number));
        out.assign(priors.words(), 0);
        priors.trace = &out;
        answer       = ask(engine, position, settings.nodes);
        priors.trace = nullptr;

        if (answer.usedTables)
            return std::string("the engine's search used the tables, so the result would not be its own");
        if (answer.move == Move::none())
            return "no move came back for " + position;
        j = judge(m, ref, all[u].number, answer.move);
        if (j.kind && std::string(j.kind) == "not recognized")
            return "unexpected answer for " + position;
        return std::string();
    };

    // A round goes back to front. The first asks every unit. When a unit gains a prior,
    // those whose last search reached it are asked again: later in this round if the
    // round has not passed them, otherwise in the next. The priors come out the same as
    // if every unit without one were asked in every round.
    std::set<std::size_t> round, next;
    for (std::size_t u = 0; u < count; ++u)
        round.insert(round.end(), u);

    int           rounds = 0;
    std::uint64_t asks   = 0;

    while (!round.empty())
    {
        ++rounds;

        int                 added = 0, done = 0;
        std::uint64_t       reachedUnits  = 0;
        const std::uint64_t reachedBefore = priors.reached;
        const int           report        = std::max<int>(1, std::min<int>(2000, int(round.size()) / 5));

        while (!round.empty())
        {
            const std::size_t u = *round.begin();
            round.erase(round.begin());

            Answer    answer;
            Judgement j{};
            const std::string wrong = one(u, reach[u], answer, j);
            if (!wrong.empty())
                return stop(wrong);

            ++asks;
            answered[u] = answer.move;
            for (std::uint64_t word : reach[u])
                reachedUnits += popcount(Bitboard(word));

            if (j.kind)
            {
                const int n       = all[u].number;
                priors.entries[n] = Entry{};
                priors.held[u]    = 1;
                ++added;
                record << rounds << "\t" << n << "\t" << m.fen(m.state(n)) << "\t"
                       << UCIEngine::move(answer.move, false) << "\t" << j.kind << "\t"
                       << shown(j.before) << "\t" << shown(j.after) << std::endl;
                Reach().swap(reach[u]);  // resolved: never asked again

                for (std::size_t v = 0; v < count; ++v)
                    if (!priors.held[v] && priors.touched(reach[v], int(u)))
                        (v > u ? round : next).insert(v);
            }

            if (++done % report == 0)
                say("round " + std::to_string(rounds) + ": asked " + std::to_string(done) + ", "
                    + std::to_string(round.size()) + " waiting, added " + std::to_string(added) + ", "
                    + std::to_string(int((milliseconds() - started) / 1000)) + " s");
        }

        std::ostringstream line;
        line << "round " << rounds << " done: asked " << done << ", priors added " << added
             << ", priors in all " << priors.entries.size() << ", to be asked again " << next.size()
             << ", board states without a prior reached per search "
             << reachedUnits / std::max(1, done)
             << ", times a search line reached a prior " << priors.reached - reachedBefore;
        record << "# " << line.str() << std::endl;
        say(line.str());

        round.swap(next);
        next.clear();
    }

    // On request, the proof that nothing skipped would have changed: every board state
    // without a prior is asked once more with the final priors
    if (settings.confirm)
    {
        std::size_t asked = 0, moves = 0, reaches = 0, deviating = 0;
        say("confirming: asking every board state without a prior again");
        for (std::size_t u = 0; u < count; ++u)
        {
            if (priors.held[u])
                continue;
            Reach     now;
            Answer    answer;
            Judgement j{};
            const std::string wrong = one(u, now, answer, j);
            if (!wrong.empty())
                return stop(wrong);
            ++asked;
            moves += answer.move != answered[u];
            reaches += now != reach[u];
            deviating += j.kind != nullptr;
        }
        std::ostringstream line;
        line << "confirmed: asked " << asked << " again; moves that differ " << moves
             << ", searches that reached something else " << reaches << ", deviations "
             << deviating;
        record << "# " << line.str() << std::endl;
        say(line.str());
        if (deviating)
            return stop("not closed: the priors were not written");
    }

    why = finish(m, ref, priors);
    if (!why.empty())
        return stop(why);

    std::ofstream out("priors_" + tail);
    if (!out)
        return stop("cannot write in this folder");

    std::vector<int> numbers;
    int              white = 0;
    for (const auto& [n, e] : priors.entries)
    {
        numbers.push_back(n);
        white += m.state(n).side == WHITE;
    }
    std::sort(numbers.begin(), numbers.end());

    out << setup.str()
        << "# number: side to move (0 White, 1 Black), then 6 bits for the square of each piece in "
           "the order of the name; a1 = 0\n"
        << "# destination and child are in the orientation of the entry; MATERIAL:number where they "
           "are of other material\n"
        << "# number\tside\td\tdestination\tchild" << std::endl;
    for (int n : numbers)
    {
        const Entry& e = priors.entries[n];
        out << n << "\t" << (m.state(n).side == WHITE ? "w" : "b") << "\t" << settings.depthLimit
            << "\t" << place(e.destinationWhere, e.destination) << "\t"
            << place(e.childWhere, e.child) << "\n";
    }

    std::ostringstream totals;
    totals << "complete after " << rounds << " rounds (nothing left to ask): " << white
           << " White priors, " << priors.entries.size() - white << " Black priors, from "
           << all.size() << " board states; " << asks << " asks, against "
           << all.size() << " for asking each once; " << int((milliseconds() - started) / 1000)
           << " s in all";
    out << "# " << totals.str() << std::endl;
    record << "# " << totals.str() << std::endl;

    priors.complete = true;
    say(totals.str());
    say("written: priors_" + tail + " and build_record_" + tail);
}

}  // namespace sb

#endif  // #ifndef SB_RUN_H_INCLUDED
