// Exact necessary conditions for cube tilings by consecutive k-slabs.
// C++17, standard library only. Run without arguments for all 1 <= n <= 10.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
constexpr int max_n = 10, max_side = 55;
using Shape = std::array<int, 3>;
using Counts = std::array<std::uint64_t, max_n>;

struct Check {
    int n, s;
    std::vector<int> order;
    std::vector<Shape> shapes[max_n+1];
    Shape box[max_n+1]{};
    std::bitset<max_side * max_side * max_side + 1> reachable[max_n+1];
    std::vector<std::array<int, 2>> filters[max_n];
    Counts stats{};
    bool survived = false;

    Check(int n_, int side) : n(n_), s(side) {
        box[0] = {s, s, s};
        for (int k : {1, 5, 7, 9, 3, 10, 2, 8, 4, 6})
            if (k <= n) order.push_back(k);
        // Use each period pair as soon as every remaining label is
        // divisible by at least one of the periods.
        constexpr int pairs[][2] = {{2,3}, {2,5}, {2,7}, {2,2}, {2,4}, {2,9},
                                    {3,4}, {3,5}, {3,7}, {3,3}, {3,8}, {3,9}};
        for (auto [p, q] : pairs) {
            int r = n - 1;
            while (order[r] % p == 0 || order[r] % q == 0) --r;
            filters[r].push_back({p, q});
        }
        // Bit v at position r means some choice of volumes of all
        // slabs in the suffix starting at r sums to v.
        reachable[n].set(0);
        for (int r = n - 1; r >= 0; --r) {
            int k = order[r];
            for (int a = k; a <= s; a += k)
                for (int b = a; b <= s; b += k) {
                    shapes[k].push_back({k, a, b});
                    reachable[r] |= reachable[r+1] << (k * a * b);
                }
        }
    }

    // Coefficients are -1, 0, +1, with each supplied edge used at most once.
    static bool signed_sum(int goal, const int a[], int m) {
        if (!goal) return true;
        if (!m) return false;
        --m;
        return signed_sum(goal-a[m], a, m) || signed_sum(goal+a[m], a, m)
            || signed_sum(goal, a, m);
    }

    bool cycles(int p, int q, int r) const {
        for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) if (x != y) {
            // Include the cube as a term of opposite sign (index zero).
            int a[max_n+1], m = 0;
            for (int i = -1; i <= r; ++i) {
                auto d = box[i < 0 ? 0 : order[i]];
                if (d[x] % p && d[y] % q) a[m++] = d[3-x-y];
            }
            for (int i = 0; i < m; ++i) {
                std::swap(a[i], a[m-1]);
                if (!signed_sum(a[m-1], a, m-1)) return false;
                std::swap(a[i], a[m-1]);
            }
        }
        return true;
    }

    void search(int r, int rem) {
        if (r == n) {
            survived = true;
            return;
        }
        int k = order[r];
        for (auto d : shapes[k]) {
            int v = d[0] * d[1] * d[2];
            if (v > rem || !reachable[r+1][rem-v]) continue;
            do {
                box[k] = d;
                bool clash = false;
                for (int i=0; i<r; ++i) {
                    auto a = box[order[i]];
                    if (a[0] + d[0] > s && a[1] + d[1] > s && a[2] + d[2] > s)
                        clash = true;
                }
                if (clash) continue;
                bool pass = true;
                for (auto [p, q] : filters[r]) {
                    if (!cycles(p, q, r)) {
                        pass = false;
                        break;
                    }
                }
                if (!pass) continue;
                ++stats[r];
                search(r+1, rem-v);
                // Globally permute the axes to sort the first slab only.
            } while (k != 1 && std::next_permutation(d.begin(), d.end()));
        }
    }
};
}

int main() {
    std::cout << "n side | prefix counts in label order 1 5 7 9 3 10 2 8 4 6"
                 " (skip labels > n)\n";
    for (int n = 1; n <= max_n; ++n) {
        Counts total{};
        for (int s = 2*n-1; s <= n*(n+1)/2; ++s) {
            Check c(n, s);
            if (!c.reachable[0][s*s*s]) continue;
            c.search(0, s*s*s);
            std::cout << n << ' ' << s << " |";
            for (int i = 0; i < n; ++i) {
                std::cout << ' ' << c.stats[i];
                total[i] += c.stats[i];
            }
            std::cout << '\n';
            if (c.survived && !(n == 1 && s == 1) && !(n == 3 && s == 6)) return 1;
        }
        std::cout << n << " total |";
        for (int i = 0; i < n; ++i) std::cout << ' ' << total[i];
        std::cout << std::endl;
        if ((n == 1 || n == 3) && !total[n-1]) return 2;
    }
}
