// A piece, not a goal file by itself. Distance to mate for every representative, built
// back from the mates, and the cross-check with Syzygy.
//
// A distance is in half-moves, with White taking the shortest way and Black the longest.
// It is a measurement used to judge moves. It is not d.
//
// The only capture in these boundaries is Black taking the White piece, which leaves
// bare kings and so a draw.

#ifndef SURVEY_DISTANCE_H_INCLUDED
#define SURVEY_DISTANCE_H_INCLUDED

#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

#include "movegen.h"
#include "position.h"
#include "syzygy/tbprobe.h"

#include "numbering.h"

namespace survey {

constexpr int NotWon = -1;

struct Reply {
    Move move;
    int  next;  // representative reached, or -1 where the White piece is taken
};

struct Replies {
    std::vector<Reply> list;
    bool               check = false;
};

inline Replies replies(PieceType piece, const State& s) {
    Position  pos;
    StateInfo si;
    pos.set(fen(piece, s), false, &si);

    Replies r;
    r.check = bool(pos.checkers());

    for (const auto& m : MoveList<LEGAL>(pos))
    {
        if (s.side == BLACK && m.to_sq() == s.wp)
        {
            r.list.push_back({m, -1});
            continue;
        }

        State next = s;
        next.side  = ~s.side;
        if (m.from_sq() == s.wk)
            next.wk = m.to_sq();
        else if (m.from_sq() == s.wp)
            next.wp = m.to_sq();
        else
            next.bk = m.to_sq();

        r.list.push_back({m, fold(next).number});
    }
    return r;
}

class Distances {
   public:
    // Representatives of the legal board states, by number
    std::vector<int> representatives;
    // Legal board states before folding, and among them the mates and stalemates
    int legalStates = 0, mates = 0, stalemates = 0;
    int longest = 0;

    int  to_mate(int n) const { return table[n]; }
    bool won(int n) const { return table[n] != NotWon; }

    void build(PieceType piece) {
        table.assign(NumberSpace, short(NotWon));

        std::vector<int> orbit(NumberSpace, 0);
        for (int n = 0; n < NumberSpace; ++n)
        {
            const State s = state(n);
            if (!legal(piece, s))
                continue;
            ++legalStates;
            ++orbit[fold(s).number];
        }

        std::vector<Replies> found(NumberSpace);
        for (int n = 0; n < NumberSpace; ++n)
        {
            if (!orbit[n])
                continue;
            representatives.push_back(n);
            found[n] = replies(piece, state(n));
            if (found[n].list.empty())
            {
                if (found[n].check)
                    table[n] = 0, mates += orbit[n];
                else
                    stalemates += orbit[n];
            }
        }

        for (int step = 1;; ++step)
        {
            std::vector<int> fresh;
            for (int n : representatives)
            {
                if (won(n) || found[n].list.empty())
                    continue;

                if (state(n).side == WHITE)
                {
                    for (const Reply& r : found[n].list)
                        if (r.next >= 0 && table[r.next] == step - 1)
                        {
                            fresh.push_back(n);
                            break;
                        }
                }
                else
                {
                    bool allLose = true;
                    int  most    = 0;
                    for (const Reply& r : found[n].list)
                    {
                        if (r.next < 0 || !won(r.next))
                        {
                            allLose = false;
                            break;
                        }
                        most = std::max(most, int(table[r.next]));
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
    }

    // Empty when Syzygy agrees on every representative: win, draw or loss, and for a
    // won board state the distance (here the only way to zero the count is mate)
    std::string check_against_syzygy(PieceType piece) const {
        for (int n : representatives)
        {
            const State s = state(n);
            Position    pos;
            StateInfo   si;
            pos.set(fen(piece, s), false, &si);

            Tablebases::ProbeState result;
            const int              wdl = int(Tablebases::probe_wdl(pos, &result));
            if (result == Tablebases::FAIL)
                return "the " + boundary_name(piece)
                     + " table files were not found. Set SyzygyPath to their folder first";

            const int expected = !won(n) ? 0 : s.side == WHITE ? 2 : -2;
            if (wdl != expected)
                return "Syzygy disagrees on win or draw at " + fen(piece, s);

            if (!won(n) || to_mate(n) == 0)
                continue;

            const int dtz = Tablebases::probe_dtz(pos, &result);
            if (result == Tablebases::FAIL)
                return "the " + boundary_name(piece) + " distance table (.rtbz) was not found";
            if (std::abs(dtz) != to_mate(n))
                return "Syzygy disagrees on the distance at " + fen(piece, s) + ": "
                     + std::to_string(std::abs(dtz)) + " against " + std::to_string(to_mate(n));
        }
        return "";
    }

   private:
    std::vector<short> table;
};

}  // namespace survey

#endif  // #ifndef SURVEY_DISTANCE_H_INCLUDED
