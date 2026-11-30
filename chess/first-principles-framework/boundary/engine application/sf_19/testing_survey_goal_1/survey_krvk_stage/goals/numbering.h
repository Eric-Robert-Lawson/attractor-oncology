// A piece, not a goal file by itself. Board states as numbers, and folding by symmetry.
//
// It covers one family of boundaries: White king and one White piece against the bare
// Black king, without pawns or castling rights (KRvK, KQvK). A number means something
// only together with the boundary's name.
//
// Number, 19 bits:  side to move (0 White, 1 Black) | White king | White piece | Black king
// Squares are the engine's own, a1 = 0 to h8 = 63.
//
// With no pawns there are eight symmetries. The representative of a fold class is the
// board state with the smallest number. No symmetry is stored: the one that finds the
// representative also takes its squares and moves back to the board as played.

#ifndef SURVEY_NUMBERING_H_INCLUDED
#define SURVEY_NUMBERING_H_INCLUDED

#include <string>

#include "attacks.h"
#include "bitboard.h"
#include "types.h"

namespace survey {

using namespace Stockfish;

constexpr int NumberSpace = 1 << 19;
constexpr int Symmetries  = 8;

struct State {
    Color  side;
    Square wk, wp, bk;  // White king, White piece, Black king
};

inline int number(const State& s) {
    return (int(s.side) << 18) | (int(s.wk) << 12) | (int(s.wp) << 6) | int(s.bk);
}

inline State state(int n) {
    return {Color(n >> 18), Square((n >> 12) & 63), Square((n >> 6) & 63), Square(n & 63)};
}

// Bit 0 mirrors the files, bit 1 the ranks, bit 2 then swaps files with ranks
inline Square transform(Square s, int k) {
    int f = int(s) & 7, r = int(s) >> 3;
    if (k & 1)
        f = 7 - f;
    if (k & 2)
        r = 7 - r;
    if (k & 4)
    {
        const int t = f;
        f           = r;
        r           = t;
    }
    return Square(r * 8 + f);
}

inline Square untransform(Square s, int k) {
    int f = int(s) & 7, r = int(s) >> 3;
    if (k & 4)
    {
        const int t = f;
        f           = r;
        r           = t;
    }
    if (k & 1)
        f = 7 - f;
    if (k & 2)
        r = 7 - r;
    return Square(r * 8 + f);
}

inline State transform(const State& s, int k) {
    return {s.side, transform(s.wk, k), transform(s.wp, k), transform(s.bk, k)};
}

struct Folded {
    int number;     // of the representative
    int transform;  // takes the board as played to the representative
};

inline Folded fold(const State& s) {
    Folded best{number(s), 0};
    for (int k = 1; k < Symmetries; ++k)
    {
        const int n = number(transform(s, k));
        if (n < best.number)
            best = {n, k};
    }
    return best;
}

// A move found on the representative, as played on the board it was folded from
inline Move unfold(Move m, int k) {
    return Move(untransform(m.from_sq(), k), untransform(m.to_sq(), k));
}

inline bool legal(PieceType piece, const State& s) {
    if (s.wk == s.wp || s.wk == s.bk || s.wp == s.bk)
        return false;
    if (Attacks::attacks_bb(KING, s.wk, 0) & square_bb(s.bk))
        return false;

    // The side that has just moved must not be left in check
    const Bitboard occupied = square_bb(s.wk) | square_bb(s.wp) | square_bb(s.bk);
    return s.side == BLACK || !(Attacks::attacks_bb(piece, s.wp, occupied) & square_bb(s.bk));
}

inline char piece_letter(PieceType piece) { return piece == ROOK ? 'R' : 'Q'; }

inline std::string boundary_name(PieceType piece) {
    return std::string("K") + piece_letter(piece) + "vK";
}

// The count of the 50-move rule is zero and there are no castling rights
inline std::string fen(PieceType piece, const State& s) {
    std::string board;
    for (int r = 7; r >= 0; --r)
    {
        int empty = 0;
        for (int f = 0; f < 8; ++f)
        {
            const Square sq = Square(r * 8 + f);
            const char   c  = sq == s.wk ? 'K'
                            : sq == s.wp ? piece_letter(piece)
                            : sq == s.bk ? 'k'
                                         : 0;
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

}  // namespace survey

#endif  // #ifndef SURVEY_NUMBERING_H_INCLUDED
