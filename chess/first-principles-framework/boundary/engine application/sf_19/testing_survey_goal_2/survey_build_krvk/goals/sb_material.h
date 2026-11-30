// A piece, not a goal file by itself. Board states of a material as numbers, and folding.
//
// The material is a name such as KRvK or KBNvK. Nothing outside this file depends on
// which pieces it holds. Pawns are not handled, nor castling rights.
//
// Number:  side to move (0 White, 1 Black), then 6 bits for the square of each piece in
// the order the name gives them (White's first). Squares are the engine's, a1 = 0.
// Where two pieces are the same, their squares are in rising order.
// A number means something only together with the material's name.
//
// With no pawns there are eight symmetries. The representative of a fold class is the
// board state with the smallest number.

#ifndef SB_MATERIAL_H_INCLUDED
#define SB_MATERIAL_H_INCLUDED

#include <algorithm>
#include <array>
#include <string>
#include <vector>

#include "attacks.h"
#include "bitboard.h"
#include "movegen.h"
#include "position.h"
#include "types.h"

namespace sb {

using namespace Stockfish;

constexpr int MostPieces = 4;  // numbers must stay small enough to index by
constexpr int Symmetries = 8;

struct State {
    Color                          side = WHITE;
    std::array<Square, MostPieces> sq{};
};

// Bit 0 mirrors the files, bit 1 the ranks, bit 2 then swaps files with ranks
inline Square transform(Square s, int k) {
    int f = int(s) & 7, r = int(s) >> 3;
    if (k & 1)
        f = 7 - f;
    if (k & 2)
        r = 7 - r;
    if (k & 4)
        std::swap(f, r);
    return Square(r * 8 + f);
}

inline Square untransform(Square s, int k) {
    int f = int(s) & 7, r = int(s) >> 3;
    if (k & 4)
        std::swap(f, r);
    if (k & 1)
        f = 7 - f;
    if (k & 2)
        r = 7 - r;
    return Square(r * 8 + f);
}

// A move found on the representative, as played on the board it was folded from
inline Move unfold(Move m, int k) {
    return Move(untransform(m.from_sq(), k), untransform(m.to_sq(), k));
}

struct Folded {
    int number;     // of the representative
    int transform;  // takes the board as played to the representative
};

struct Material {
    std::vector<Piece> pieces;

    int size() const { return int(pieces.size()); }
    int space() const { return 2 << (6 * size()); }

    std::string name() const {
        std::string out;
        for (int i = 0; i < size(); ++i)
        {
            if (i && color_of(pieces[i]) != color_of(pieces[i - 1]))
                out += 'v';
            out += " PNBRQK"[type_of(pieces[i])];
        }
        return out;
    }

    // Empty on success
    static std::string parse(const std::string& name, Material& out) {
        out.pieces.clear();
        const auto v = name.find('v');
        if (v == std::string::npos)
            return name + " is not a material name such as KRvK";

        for (Color c : {WHITE, BLACK})
        {
            const std::string side = c == WHITE ? name.substr(0, v) : name.substr(v + 1);
            if (side.empty() || side[0] != 'K')
                return name + ": each side is written with K first";
            for (std::size_t i = 0; i < side.size(); ++i)
            {
                const auto at = std::string("NBRQK").find(side[i]);
                if (side[i] == 'P')
                    return name + ": pawns are not handled yet";
                if (at == std::string::npos || (i && side[i] == 'K'))
                    return name + " is not a material name such as KRvK";
                out.pieces.push_back(make_piece(c, PieceType(KNIGHT + at)));
            }
        }
        if (out.size() > MostPieces)
            return name + ": more than 4 pieces is not handled yet";
        return "";
    }

    void order(State& s) const {
        for (int i = 1; i < size(); ++i)
            for (int j = i; j && pieces[j] == pieces[j - 1] && s.sq[j] < s.sq[j - 1]; --j)
                std::swap(s.sq[j], s.sq[j - 1]);
    }

    int number(State s) const {
        order(s);
        int n = int(s.side);
        for (int i = 0; i < size(); ++i)
            n = (n << 6) | int(s.sq[i]);
        return n;
    }

    State state(int n) const {
        State s;
        for (int i = size() - 1; i >= 0; --i, n >>= 6)
            s.sq[i] = Square(n & 63);
        s.side = Color(n);
        return s;
    }

    State moved(const State& s, int k, bool back = false) const {
        State out = s;
        for (int i = 0; i < size(); ++i)
            out.sq[i] = back ? untransform(s.sq[i], k) : transform(s.sq[i], k);
        order(out);
        return out;
    }

    Folded fold(const State& s) const {
        Folded best{number(s), 0};
        for (int k = 1; k < Symmetries; ++k)
        {
            const int n = number(moved(s, k));
            if (n < best.number)
                best = {n, k};
        }
        return best;
    }

    // Only for a number in its own order
    bool legal(const State& s) const {
        Bitboard occupied = 0;
        for (int i = 0; i < size(); ++i)
        {
            if (occupied & square_bb(s.sq[i]))
                return false;
            if (i && pieces[i] == pieces[i - 1] && s.sq[i] < s.sq[i - 1])
                return false;
            occupied |= square_bb(s.sq[i]);
        }

        // The side that has just moved must not be left in check
        Square king = SQ_A1;
        for (int i = 0; i < size(); ++i)
            if (type_of(pieces[i]) == KING && color_of(pieces[i]) != s.side)
                king = s.sq[i];

        for (int i = 0; i < size(); ++i)
            if (color_of(pieces[i]) == s.side
                && (Attacks::attacks_bb(type_of(pieces[i]), s.sq[i], occupied) & square_bb(king)))
                return false;
        return true;
    }

    // The count of the 50-move rule is zero and there are no castling rights
    std::string fen(const State& s) const {
        std::string board;
        for (int r = 7; r >= 0; --r)
        {
            int empty = 0;
            for (int f = 0; f < 8; ++f)
            {
                char c = 0;
                for (int i = 0; i < size(); ++i)
                    if (s.sq[i] == Square(r * 8 + f))
                        c = (color_of(pieces[i]) == WHITE ? " PNBRQK" : " pnbrqk")[type_of(pieces[i])];
                if (!c)
                {
                    ++empty;
                    continue;
                }
                if (empty)
                    board += char('0' + empty);
                empty = 0;
                board += c;
            }
            if (empty)
                board += char('0' + empty);
            if (r)
                board += '/';
        }
        return board + (s.side == WHITE ? " w" : " b") + " - - 0 1";
    }

    // The number of a position of the engine, or -1 where it is not of this material
    int number_of(const Position& pos) const {
        if (pos.count<ALL_PIECES>() != size() || pos.can_castle(ANY_CASTLING))
            return -1;

        State s;
        s.side = pos.side_to_move();
        for (int i = 0; i < size();)
        {
            Bitboard b = pos.pieces(color_of(pieces[i]), type_of(pieces[i]));
            const Piece p = pieces[i];
            while (i < size() && pieces[i] == p)
            {
                if (!b)
                    return -1;
                s.sq[i++] = pop_lsb(b);
            }
            if (b)
                return -1;
        }
        return number(s);
    }
};

// One legal move and the board state it gives, in the same orientation. A capture leaves
// the material, and `material` is then what remains.
struct Reply {
    Move     move;
    bool     leaves = false;
    Material material;
    State    state;
};

struct Replies {
    std::vector<Reply> list;
    bool               check = false;
};

inline Replies replies(const Material& m, const State& s) {
    Position  pos;
    StateInfo si;
    pos.set(m.fen(s), false, &si);

    Replies r;
    r.check = bool(pos.checkers());

    for (const auto& move : MoveList<LEGAL>(pos))
    {
        Reply reply;
        reply.move = move;

        int taken = -1;
        for (int i = 0; i < m.size(); ++i)
            if (s.sq[i] == move.to_sq())
                taken = i;

        reply.leaves = taken >= 0;
        for (int i = 0, j = 0; i < m.size(); ++i)
        {
            if (i == taken)
                continue;
            reply.material.pieces.push_back(m.pieces[i]);
            reply.state.sq[j++] = s.sq[i] == move.from_sq() ? move.to_sq() : s.sq[i];
        }
        reply.state.side = ~s.side;
        reply.material.order(reply.state);
        r.list.push_back(std::move(reply));
    }
    return r;
}

}  // namespace sb

#endif  // #ifndef SB_MATERIAL_H_INCLUDED
