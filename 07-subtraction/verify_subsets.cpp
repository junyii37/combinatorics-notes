// Exhaust all first-period safe subsets for every two-part word with at
// most 20 optional moves. Compile with assertions enabled and C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error "The subset check requires assertions"
#endif

using Mask = unsigned int;
using std::vector;

constexpr int limit = 20;

struct Totals {
    long long words = 0, subsets = 0, minimal = 0;
};

int choose(int n, int k) {
    int x = 1;
    for (int i = 1; i <= k; ++i) x = x * (n - i + 1) / i;
    return x;
}

Mask low(int count) { return (1u << count) - 1; }

// Constraints are masks of moves reaching a required value. An included
// mask already forces every larger mask containing it to be hit.
void simplify(vector<Mask>& masks) {
    std::sort(masks.begin(), masks.end());
    masks.erase(std::unique(masks.begin(), masks.end()), masks.end());
    vector<Mask> retained;
    for (Mask m : masks) {
        auto included = [m](Mask v) { return (v & m) == v; };
        if (std::none_of(retained.begin(), retained.end(), included))
            retained.push_back(m);
    }
    masks.swap(retained);
}

bool hits(const vector<Mask>& masks, Mask s) {
    for (Mask m : masks) if (!(s & m)) return false;
    return true;
}

void check(int n, int a, int r, Totals& totals) {
    int h = 2*n*a, q = h-a+r, p = h+q;
    if (q <= a || 2*n+a+r-2 > limit) return;
    vector<int> g(3*p+1);
    for (int x = 1; x <= 3*p; ++x) {
        Mask seen = 0;
        for (int d : {a, q, h+r}) if (x >= d) seen |= 1u << g[x-d];
        g[x] = __builtin_ctz(~seen);
        int y = x % p;
        assert(g[x] == g[y]);
        assert(g[x] == (y < h ? (y/a)%2 : 2+((y-h)/a)%2));
    }

    vector<int> moves;
    for (int d = 1; d < p; ++d) {
        bool early_z = true, early_g = true, cycle_z = true, cycle_g = true;
        for (int x = d; x < p+a; ++x) {
            early_z &= g[x] || g[x-d];
            early_g &= g[x] != g[x-d];
        }
        for (int x = d; x < p+d; ++x) {
            cycle_z &= g[x] || g[x-d];
            cycle_g &= g[x] != g[x-d];
        }
        bool expected = (d <= h-a && d%(2*a) == a)
                     || (d >= h+r && (p-d)%(2*a) == a)
                     || (h-a < d && d < h+r);
        assert(early_z == early_g && early_g == cycle_z);
        assert(cycle_z == cycle_g && cycle_g == expected);
        if (early_z && d != a) moves.push_back(d);
    }
    int k = int(moves.size());
    assert(k == 2*n+a+r-2);
    std::array<vector<Mask>,2> goals;
    for (int x = 0; x < p; ++x) {
        for (int v = 0; v < g[x]; ++v) {
            if (x >= a && g[x-a] == v) continue;
            Mask options = 0;
            for (int bit = 0; bit < k; ++bit) {
                int d = moves[bit];
                if (d <= x && g[x-d] == v) options |= 1u << bit;
            }
            assert(options);
            goals[v > 0].push_back(options);
        }
    }
    for (auto& masks : goals) simplify(masks);

    // Sorted by distance. The right indices occur in decreasing order.
    const int width = a+r-1;
    std::array<int,6> count{};
    vector<bool> ok(1u << k, false);
    for (Mask s = 0; s < (1u << k); ++s) {
        bool outcome = hits(goals[0], s);
        bool nim = outcome && hits(goals[1], s);
        assert(nim == outcome);
        Mask left = s & low(n-1);
        Mask center = (s >> (n-1)) & low(width);
        Mask right = s >> (n-1+width);
        int i = left ? 1 + int(8*sizeof(Mask)) - __builtin_clz(left) : 1;
        int j = right ? n - __builtin_ctz(right) : 0;
        bool rule = right && (i == n || (center & low(r)))
                          && (j == n || (center >> (a-1)));
        if (rule && i+j <= n)
            rule = center && int(8*sizeof(Mask))-1-__builtin_clz(center)
                                               -__builtin_ctz(center) >= a;
        for (int t = 0; rule && t < r; ++t)
            rule = center & (low(a) << t);
        assert(rule == outcome);
        ok[s] = outcome;
        if (!outcome) continue;
        bool minimal = true;
        for (Mask t = s; t; t &= t-1) {
            if (ok[s ^ (t & -t)]) { minimal = false; break; }
        }
        if (minimal) {
            int size = 1 + __builtin_popcount(s);
            assert(3 <= size && size <= 5);
            ++count[size];
            ++totals.minimal;
        }
    }
    int T = choose(n-1,2);
    int F = (a == r ? choose(a-1,2) : choose(r+1,2));
    if (!r) {
        assert(count[3] == 1 && count[4]+count[5] == 0);
    } else if (n == 1) {
        assert(count[3] == a-r+1 && count[4] == choose(r,2) && !count[5]);
    } else {
        assert(count[3] == 1);
        assert(count[4] == r*(a+n-1)-choose(r+1,2)+(a == r ? T : 0));
        assert(count[5] == (n-1)*((a-1)*choose(r,2)-choose(r+1,3))+T*F);
    }
    ++totals.words;
    totals.subsets += 1u << k;
}

int main() {
    Totals totals;
    for (int n = 1; 2*n-1 <= limit; ++n)
        for (int a = 1; a <= limit; ++a)
            for (int r = 0; r <= a; ++r) check(n,a,r,totals);
    std::cout << "PASS " << totals.words << " words, " << totals.subsets
              << " candidate subsets with a included, " << totals.minimal
              << " minimal tables.\n";
}
