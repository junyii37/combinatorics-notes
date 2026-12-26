// C++17 with unsigned 128-bit integers (GCC or Clang).
// Input is the complete list of admissible ten-element rows, one per line.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <future>
#include "costs.hpp"
#include "moments.hpp"

namespace {
using Row = std::array<int, 10>;
using Bits = std::uint64_t;
using Mask = __uint128_t;
constexpr int K = 16384;  // Cache only the first K rows, never truncate the search.
constexpr int words = K / 64;
Bits containing[100][words], disjoint[K][words];

bool allowed(const Row& row, int test) {
    if (test < 2) {
        for (int x : row) for (int y : row) {
            if (test == 0 && x == 2*y) return false;
            if (test == 1 && x == y+2) return false;
        }
    } else if (test < 7) {
        int counts[9]{};
        for (int x : row) if (++counts[x % (test+3)] == 3) return false;
    } else if (test == 7) {
        int deviation = -33835;
        for (int x : row) deviation += x*x;
        return -500 <= deviation && deviation <= 500;
    }
    return true;
}

// Under tests 8 and 9 the restriction is on a whole partition.
// Use both decimal digits of x-1, so the complete range is 00 to 99.
constexpr int scale = 2500;
int penalty(const Row& row, int test) {
    if (test < 8) return 0;
    unsigned seen = 0;
    for (int x : row) {
        int digit = (test == 8) ? (x-1)/10 : (x-1)%10;
        seen |= 1u << digit;
    }
    return scale * (10 - __builtin_popcount(seen));
}

struct Item {
    int cost;
    Mask bits;
    bool operator<(const Item& b) const {
        return cost == b.cost ? bits < b.bits : cost < b.cost;
    }
};

struct Search {
    std::vector<Item> items;
    std::vector<int> cutoff;
    std::array<Bits,10> visits{};

    explicit Search(const std::vector<Row>& rows, int test) {
        int sum = 0;
        for (int w : weights[test]) sum += w;
        if (sum != 0) throw std::logic_error("Costs must sum to zero");
        for (const auto& row : rows) if (allowed(row, test)) {
            Item item{penalty(row, test), 0};
            for (int x : row) {
                item.cost += weights[test][x-1];
                item.bits |= Mask(1) << (x-1);
            }
            items.push_back(item);
        }
        std::sort(items.begin(), items.end());
        int n = static_cast<int>(items.size()), m = std::min(n, K);
        // cutoff[t] is the first index with cost strictly greater than t.
        int next = 0;
        for (int t = 0; next < n; ++t) {
            while (next < n && items[next].cost <= t) ++next;
            cutoff.push_back(next);
        }
        const int count = (m+63)/64;
        for (auto& v : containing) std::fill_n(v, count, Bits(0));
        for (int i=0; i<m; ++i) for (int x=0; x<100; ++x)
            if ((items[i].bits >> x) & 1)
                containing[x][i/64] |= Bits(1) << (i%64);
        for (int i=0; i<m; ++i) {
            std::fill_n(disjoint[i], count, ~Bits(0));
            for (int x=0; x<100; ++x) if ((items[i].bits >> x) & 1)
                for (int j=0; j<count; ++j)
                    disjoint[i][j] &= ~containing[x][j];
        }
    }

    int picked[10]{};
    void visit(int depth, int from, int remaining, Mask used) {
        ++visits[depth];
        if (depth == 9) {
            // A budget need not be used up. Accept every affordable last row.
            for (int i=from; i<int(items.size()) && items[i].cost<=remaining; ++i)
                if (!(items[i].bits & used))
                    throw std::logic_error("A partition survived");
            return;
        }
        // Costs are nondecreasing. The least remaining cost cannot
        // exceed their average. This ensures remaining stays nonnegative.
        int cap = remaining / (10-depth);
        int to = cap >= int(cutoff.size()) ? int(items.size()) : cutoff[cap];
        if (from >= to) return;
        int limit = std::min(to, K);
        // All previous indices are smaller than the new index, so the
        // pairwise disjointness table is populated for every row read here.
        for (int j=from/64; 64*j<limit; ++j) {
            Bits candidates = j==from/64 ? ~Bits(0) << (from%64) : ~Bits(0);
            for (int i=depth-1; i>=0; --i)
                candidates &= disjoint[picked[i]][j];
            while (candidates) {
                int r = 64*j + __builtin_ctzll(candidates);
                candidates &= candidates-1;
                if (r >= limit) break;
                picked[depth] = r;
                visit(depth+1, r+1, remaining-items[r].cost, used|items[r].bits);
            }
        }
        // Exact fallback for all indices outside the cache.
        for (int r=std::max(from,K); r<to; ++r) if (!(items[r].bits & used)) {
            picked[depth] = r;
            visit(depth+1, r+1, remaining-items[r].cost, used|items[r].bits);
        }
    }
};
}

int main() {
    std::ios::sync_with_stdio(false);
    std::vector<Row> rows;
    Row row;
    while (std::cin >> row[0]) {
        for (int i=1; i<10; ++i) if (!(std::cin >> row[i])) return 1;
        if (row[0]<1 || row[9]>100 || !std::is_sorted(row.begin(),row.end())
            || std::adjacent_find(row.begin(),row.end()) != row.end()) return 1;
        rows.push_back(row);
    }
    if (rows.size()!=208606) throw std::logic_error("Expected 208606 rows");
    const char* labels[] = {"no-double","no-gap-2","mod-5","mod-6","mod-7","mod-8","mod-9",
                            "square-sums-500","tens-budget-11","units-budget-21"};
    const int budgets[] = {0,0,0,0,0,0,0,0,11,21};
    std::cout << "restriction eligible depth0 depth1 depth2 depth3 depth4 depth5 depth6 depth7 depth8 depth9 partitions\n";
    moments::Lines subset;
    for (const auto& line : rows) if (allowed(line,7)) {
        Mask bits=0;
        for (int x : line) bits |= Mask(1) << (x-1);
        subset.push_back(bits);
    }
    std::array<std::future<moments::Counts>, moments::workers> jobs;
    for (int i=0; i<moments::workers; ++i)
        jobs[i]=std::async(std::launch::async, [&subset,i] { return moments::run(subset,i); });
    for (int test=0; test<10; ++test) {
        if (test==7) {
            moments::Counts visits{};
            for (auto& job : jobs) {
                auto counts=job.get();
                for (int i=0; i<10; ++i) visits[i]+=counts[i];
            }
            std::cout << labels[test] << ' ' << subset.size();
            for (Bits n : visits) std::cout << ' ' << n;
            std::cout << " 0" << std::endl;
            continue;
        }
        Search search(rows, test);
        search.visit(0,0,scale*budgets[test],0);
        std::cout << labels[test] << ' ' << search.items.size();
        for (Bits n : search.visits) std::cout << ' ' << n;
        std::cout << " 0" << std::endl;
    }
}
