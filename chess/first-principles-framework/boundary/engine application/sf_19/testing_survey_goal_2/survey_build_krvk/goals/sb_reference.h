// A piece, not a goal file by itself. What judges a move.
//
// Reference is the replaceable part: the run asks it only whether White forces mate
// from a representative, and how far off that is, in half-moves. A distance is a
// measurement used to judge moves. It is not d.
//
// SyzygyReference builds distances back from the mates and checks every representative
// against the Syzygy tables: win or draw exactly, and distance to within the one
// half-move the engine documents for its distance tables (syzygy/tbprobe.cpp). The
// counts of each are reported. It handles material where every capture leads to a draw.
// Where a capture leads to a win, that board state has to be resolved first, which is
// not built, and it stops.

#ifndef SB_REFERENCE_H_INCLUDED
#define SB_REFERENCE_H_INCLUDED

#include <cstdlib>
#include <string>
#include <vector>

#include "syzygy/tbprobe.h"

#include "sb_material.h"

namespace sb {

class Reference {
   public:
    virtual ~Reference() = default;

    // Empty on success
    virtual std::string build(const Material& material) = 0;
    virtual std::string name() const                    = 0;

    // n is the number of a representative
    virtual bool wins(int n) const     = 0;
    virtual int  distance(int n) const = 0;  // only where wins(n)

    // Representatives of the legal board states, by number
    std::vector<int> representatives;
    int              legalStates = 0, mates = 0, stalemates = 0, longest = 0;
};

class SyzygyReference: public Reference {
   public:
    std::string name() const override {
        return "distances back from the mates; Syzygy agrees on win or draw on every representative; "
               "its distance is equal on "
             + std::to_string(equal) + " won board states and one half-move short on "
             + std::to_string(oneShort);
    }
    bool wins(int n) const override { return table[n] >= 0; }
    int  distance(int n) const override { return table[n]; }

    std::string build(const Material& m) override {
        if (Tablebases::MaxCardinality < m.size())
            return "no table files for " + std::to_string(m.size())
                 + " pieces are open. Set SyzygyPath to their folder, then load the goal";

        table.assign(m.space(), short(-1));

        std::vector<int> orbit(m.space(), 0);
        for (int n = 0; n < m.space(); ++n)
        {
            const State s = m.state(n);
            if (!m.legal(s))
                continue;
            ++legalStates;
            ++orbit[m.fold(s).number];
        }

        // For each representative, the representatives it leads to; -1 leaves the material
        std::vector<int>               index(m.space(), -1);
        std::vector<std::vector<int>>  next;
        for (int n = 0; n < m.space(); ++n)
        {
            if (!orbit[n])
                continue;
            index[n] = int(representatives.size());
            representatives.push_back(n);

            const Replies found = replies(m, m.state(n));
            next.emplace_back();
            for (const Reply& r : found.list)
            {
                if (r.leaves)
                {
                    const std::string why = drawn_exit(r);
                    if (!why.empty())
                        return why;
                    next.back().push_back(-1);
                }
                else
                    next.back().push_back(m.fold(r.state).number);
            }

            if (found.list.empty())
            {
                if (!found.check)
                    stalemates += orbit[n];
                else if (m.state(n).side == BLACK)
                    table[n] = 0, mates += orbit[n];
                else
                    return "Black can mate in " + m.name() + ", which is not handled yet";
            }
        }

        for (int step = 1;; ++step)
        {
            std::vector<int> fresh;
            for (int n : representatives)
            {
                const std::vector<int>& to = next[index[n]];
                if (table[n] >= 0 || to.empty())
                    continue;

                if (m.state(n).side == WHITE)
                {
                    for (int r : to)
                        if (r >= 0 && table[r] == step - 1)
                        {
                            fresh.push_back(n);
                            break;
                        }
                }
                else
                {
                    bool allLose = true;
                    int  most    = 0;
                    for (int r : to)
                    {
                        if (r < 0 || table[r] < 0)
                        {
                            allLose = false;
                            break;
                        }
                        most = std::max(most, int(table[r]));
                    }
                    if (allLose && most == step - 1)
                        fresh.push_back(n);
                }
            }

            if (fresh.empty())
                break;
            for (int n : fresh)
                table[n] = short(step);
            longest = step;
        }

        return check(m);
    }

   private:
    // Bare kings are a draw by the rules; anything else is asked of the tables
    static std::string drawn_exit(const Reply& r) {
        if (r.material.size() == 2)
            return "";

        Position  pos;
        StateInfo si;
        pos.set(r.material.fen(r.state), false, &si);

        Tablebases::ProbeState result;
        const int              wdl = int(Tablebases::probe_wdl(pos, &result));
        if (result == Tablebases::FAIL)
            return "the " + r.material.name() + " table files were not found";
        if (wdl != 0)
            return "a capture leads to a decided " + r.material.name()
                 + ", which has to be resolved first. That is not built yet";
        return "";
    }

    // Win, draw or loss, and for a won board state the distance (here the only way to
    // zero the count is mate)
    std::string check(const Material& m) {
        equal = oneShort = 0;
        for (int n : representatives)
        {
            const State s = m.state(n);
            Position    pos;
            StateInfo   si;
            pos.set(m.fen(s), false, &si);

            Tablebases::ProbeState result;
            const int              wdl = int(Tablebases::probe_wdl(pos, &result));
            if (result == Tablebases::FAIL)
                return "the " + m.name() + " table files were not found";

            const int expected = !wins(n) ? 0 : s.side == WHITE ? 2 : -2;
            if (wdl != expected)
                return "Syzygy disagrees on win or draw at " + m.fen(s);

            if (!wins(n) || distance(n) == 0)
                continue;

            const int dtz = Tablebases::probe_dtz(pos, &result);
            if (result == Tablebases::FAIL)
                return "the " + m.name() + " distance table (.rtbz) was not found";
            if (distance(n) == std::abs(dtz))
                ++equal;
            else if (distance(n) == std::abs(dtz) + 1)
                ++oneShort;
            else
                return "Syzygy disagrees on the distance at " + m.fen(s) + ": "
                     + std::to_string(std::abs(dtz)) + " against " + std::to_string(distance(n));
        }
        return "";
    }

    std::vector<short> table;
    int                equal = 0, oneShort = 0;
};

}  // namespace sb

#endif  // #ifndef SB_REFERENCE_H_INCLUDED
