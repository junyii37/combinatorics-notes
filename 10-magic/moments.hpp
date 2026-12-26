// Sparse exact cover for the 9,219 lines whose square sums are within 500
// of the mean. Split the choices for the first uncovered label across workers.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace moments {
using Set = __uint128_t;
using Counts = std::array<std::uint64_t,10>;
using Lines = std::vector<Set>;
constexpr int workers = 4;

Set lowest(Set x) { return x & -x; }

Set pivot(int depth, const Set* lines, int n, Set unused) {
    if (depth < 4) {
        int freq[100]{};
        for (int i=0; i<n; ++i) {
            for (std::uint64_t a=lines[i]; a; a&=a-1) ++freq[__builtin_ctzll(a)];
            for (std::uint64_t a=lines[i]>>64; a; a&=a-1) ++freq[64+__builtin_ctzll(a)];
        }
        int minimum=n+1;
        Set choice=0;
        for (int i=0; i<100; ++i) if ((unused>>i & 1) && freq[i]<minimum) {
            minimum=freq[i];
            choice=Set(1)<<i;
        }
        return minimum ? choice : 0;
    }
    // At small nodes it is cheaper to count occurrences only up to three.
    Set once=0, twice=0, thrice=0;
    for (int i=0; i<n; ++i) {
        thrice |= twice & lines[i];
        twice |= once & lines[i];
        once |= lines[i];
    }
    if (once!=unused) return 0;
    if (twice!=unused) return lowest(unused ^ twice);
    if (thrice!=unused) return lowest(unused ^ thrice);
    return lowest(unused);
}

struct Search {
    Counts visits{};
    std::array<Lines,10> buffers;
    int worker;

    void visit(int depth, const Set* lines, int n, Set unused) {
        if (!unused) throw std::logic_error("Square sums admit a partition");
        if (depth || worker==0) ++visits[depth];
        if (n<10-depth) return;
        Set label=pivot(depth,lines,n,unused);
        if (!label) return;
        Set *next=buffers[depth].data();
        int branch=0;
        for (int i=0; i<n; ++i) if (lines[i] & label) {
            if (!depth && branch++ % workers!=worker) continue;
            int count=0;
            for (int j=0; j<n; ++j) {
                next[count]=lines[j];
                count+=!(lines[i] & lines[j]);
            }
            visit(depth+1,next,count,unused ^ lines[i]);
        }
    }
};

Counts run(const Lines& lines, int worker) {
    Search search;
    search.worker=worker;
    for (auto& a:search.buffers) a.resize(lines.size());
    search.visit(0,lines.data(),static_cast<int>(lines.size()),(Set(1)<<100)-1);
    return search.visits;
}
}
