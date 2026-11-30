// A piece, not a goal file by itself. The priors, how the engine meets them, and the
// record of what each search reached.
//
// While the survey runs, only which board states hold a prior matters. The move,
// destination and child of each are set after closure, and nothing the engine did
// depends on them.
//
// A prior can change a search only by being reached in it. So each search records the
// board states it reached that could still gain a prior. When one of them does, that
// search is no longer known to give the same answer, and no other search is touched.

#ifndef SB_PRIORS_H_INCLUDED
#define SB_PRIORS_H_INCLUDED

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "search.h"

#include "sb_material.h"

namespace sb {

struct Entry {
    // Both in the orientation of the entry (the representative). `where` names the
    // material only where it is not the entry's own.
    std::string childWhere, destinationWhere;
    int         child = -1, destination = -1;
    Move        move  = Move::none();  // read from the child
};

// What one search reached, as bits. With room for one bit to each unit it is exact.
// With less, units share bits, which only causes more to be asked again.
using Reach = std::vector<std::uint64_t>;

struct Priors {
    Material                       material;
    std::unordered_map<int, Entry> entries;  // by representative number
    bool                           complete = false;
    std::atomic<std::uint64_t>     reached{0};

    // A unit is a board state that can gain a prior
    std::vector<int>  unitOf;  // by number, in any orientation: its unit, or -1
    std::vector<char> held;    // by unit: has a prior
    std::size_t       bits  = 0;
    Reach*            trace = nullptr;  // where the search in progress records, one thread only

    const Entry* find(int n) const {
        const auto it = entries.find(n);
        return it == entries.end() ? nullptr : &it->second;
    }

    void clear() {
        entries.clear();
        unitOf.clear();
        held.clear();
        trace    = nullptr;
        complete = false;
    }

    // `units` are representative numbers; `budget` is the memory for all the records
    void scope(const std::vector<int>& units, std::size_t budget) {
        std::vector<int> index(material.space(), -1);
        for (std::size_t u = 0; u < units.size(); ++u)
            index[units[u]] = int(u);

        unitOf.assign(material.space(), -1);
        for (int n = 0; n < material.space(); ++n)
        {
            const State s = material.state(n);
            if (material.legal(s))
                unitOf[n] = index[material.fold(s).number];
        }

        held.assign(units.size(), 0);
        const std::size_t count = std::max<std::size_t>(1, units.size());
        bits = std::max<std::size_t>(64, std::min(count, budget / count * 8));
    }

    bool        exact() const { return bits >= held.size(); }
    std::size_t words() const { return (bits + 63) / 64; }
    std::size_t slot(int unit) const {
        return exact() ? std::size_t(unit) : (std::uint64_t(unit) * 0x9E3779B97F4A7C15ULL >> 20) % bits;
    }
    bool touched(const Reach& r, int unit) const {
        const std::size_t b = slot(unit);
        return !r.empty() && (r[b >> 6] >> (b & 63) & 1);
    }

    // A line of the search arrives at a board state. At White's prior it is a known
    // win, preferred when reached sooner, with no distance to mate: none is held. At
    // Black's it is a draw.
    bool arrive(const Position& pos, int ply, Value& result) {
        if (unitOf.empty())
            return false;
        const int n = material.number_of(pos);
        if (n < 0)
            return false;
        const int u = unitOf[n];
        if (u < 0)
            return false;
        if (!held[u])
        {
            if (trace)
            {
                const std::size_t b = slot(u);
                (*trace)[b >> 6] |= std::uint64_t(1) << (b & 63);
            }
            return false;
        }
        reached.fetch_add(1, std::memory_order_relaxed);
        result = pos.side_to_move() == WHITE ? VALUE_TB - ply : VALUE_DRAW;
        return true;
    }

    // A search starts on a board state with a prior: only the prior's move is left
    void root(const Position& pos, Search::RootMoves& moves) const {
        if (!complete)
            return;
        const int n = material.number_of(pos);
        if (n < 0)
            return;
        const Folded f = material.fold(material.state(n));
        const Entry* e = find(f.number);
        if (!e)
            return;
        const Move played = unfold(e->move, f.transform);
        const auto other  = [&](const Search::RootMove& r) { return r.pv[0] != played; };
        if (std::any_of(moves.begin(), moves.end(),
                        [&](const Search::RootMove& r) { return !other(r); }))
            moves.erase(std::remove_if(moves.begin(), moves.end(), other), moves.end());
    }
};

}  // namespace sb

#endif  // #ifndef SB_PRIORS_H_INCLUDED
