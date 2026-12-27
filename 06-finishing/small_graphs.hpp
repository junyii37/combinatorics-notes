#pragma once

// Canonical encodings and exhaustive generation through order ten.
// Shared by the two single-file checks in this directory.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using Word = std::uint64_t;
using Int = std::int64_t;
using Wide = __int128;
constexpr int N = 10;
using Graph = std::array<int, N>;
using Code = std::array<Word, N>;
int pop(int a) { return __builtin_popcount(unsigned(a)); }
int first(int a) { return __builtin_ctz(unsigned(a)); }
int bit(int a) { return 1 << a; }

Graph decode(int n, Word key) {
    Graph g{};
    for (int i=n-1; i>0; --i)
        for (int j=i-1; j>=0; --j, key>>=1)
            if (key & 1) { g[i]|=bit(j); g[j]|=bit(i); }
    return g;
}

// A canonical encoding. Initial classes use degree and a histogram of
// neighbour degrees. At each step, try every member of the first class,
// then split all remaining classes by adjacency to that chosen vertex.
// True or false twins in the first class need only one representative.
struct Canon {
    const Graph &g;
    int n;
    Word best = ~Word(0);
    int order[N]{};
    void visit(int k, const Graph &classes, int nc, Word key) {
        if (k == n) { best=std::min(best,key); return; }
        if (k>=N) throw std::logic_error("invalid order");
        if (key > (best >> ((n*(n-1)-k*(k-1))/2))) return;
        int done=0;
        for (int opts=classes[0]; opts; opts&=opts-1) {
            int v=first(opts);
            bool twin=false;
            for (int p=done; p; p&=p-1) {
                int u=first(p);
                if (!((g[u]^g[v]) & ~(bit(u)|bit(v)))) { twin=true; break; }
            }
            if (twin) continue;
            done |= bit(v);
            order[k]=v;
            Word next=key;
            for (int j=0; j<k; ++j) next=2*next+((g[v]>>order[j])&1);
            Graph finer;
            int count=0;
            for (int j=0; j<nc; ++j) {
                int b=classes[j] & ~bit(v);
                if (b & ~g[v]) finer[count++]=b & ~g[v];
                if (b & g[v]) finer[count++]=b & g[v];
            }
            visit(k+1,finer,count,next);
        }
    }
    Word run() {
        Code labels{};
        Graph initial{};
        int count=0;
        for (int i=0; i<n; ++i) {
            Word v=Word(pop(g[i]))<<40;
            for (int b=g[i]; b; b&=b-1) v+=Word(1)<<(4*pop(g[first(b)]));
            int pos=0;
            while (pos<count && labels[pos]<v) ++pos;
            if (pos==count || labels[pos]!=v) {
                for (int j=count; j>pos; --j) {
                    labels[j]=labels[j-1]; initial[j]=initial[j-1];
                }
                labels[pos]=v; initial[pos]=0; ++count;
            }
            initial[pos]|=bit(i);
        }
        visit(0,initial,count,0);
        return best;
    }
};

// All graphs (including disconnected graphs) arise by adding a vertex
// of minimum degree to a graph of one smaller order.
std::vector<Word> grow(int n, const std::vector<Word> &parents) {
    std::vector<Word> keys;
    #pragma omp parallel
    {
        std::vector<Word> local;
        #pragma omp for schedule(dynamic,64)
        for (int idx=0; idx<int(parents.size()); ++idx) {
            Graph base=decode(n-1,parents[idx]);
            int low=n, must=0;
            for (int i=0; i<n-1; ++i) low=std::min(low,pop(base[i]));
            for (int i=0; i<n-1; ++i) if (pop(base[i])==low) must|=bit(i);
            for (int b=0; b<bit(n-1); ++b) {
                int d=pop(b);
                if (d>low+1 || (d==low+1 && (must & ~b))) continue;
                Graph g=base;
                g[n-1]=b;
                for (int a=b; a; a&=a-1) g[first(a)]|=bit(n-1);
                local.push_back(Canon{g,n}.run());
            }
        }
        #pragma omp critical
        keys.insert(keys.end(),local.begin(),local.end());
    }
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    return keys;
}

bool connected(int n, const Graph &g) {
    int b=1, seen=0;
    while (b) {
        int i=first(b); seen|=bit(i);
        b=(b|g[i]) & ~seen;
    }
    return seen==bit(n)-1;
}
