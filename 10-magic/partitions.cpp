// Exhaustive, score-ordered exact covers of admissible lines for orders 3-9.
// Compile with a C++17 compiler providing unsigned 128-bit integers.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using Bits = __uint128_t;
using Word = std::uint64_t;
using Partition = std::array<Bits,9>;

struct Row {
    Bits mask;
    int score;
};

bool by_score(Row a, Row b) {
    return a.score == b.score ? a.mask < b.mask : a.score < b.score;
}

// Heuristic integer column prices. Only their total matters for correctness.
const int prices8[] = {
2734,1120,1235,1137,1091,930,948,884,559,604,286,179,49,50,5,29,-293,-446,-585,-102,-592,-771,-604,-563,-814,-764,-972,-604,-714,-871,-1024,-881,-1447,-1208,-1044,-995,-1329,-1076,-1043,-821,-1027,-826,-764,-569,-419,-600,-327,-204,-279,-24,25,413,230,531,630,664,762,972,879,1374,1324,1552,1580,1826
};
const int prices9[] = {
2900,1588,1583,1543,1189,1441,1041,1244,996,1072,522,814,454,588,269,269,3,208,-258,30,-366,-109,-619,-378,-718,-365,-748,-608,-1024,-711,-1049,-730,-1087,-822,-1223,-791,-1288,-955,-1361,-905,-1730,-1206,-1525,-1162,-1441,-1002,-1380,-897,-1282,-856,-1147,-802,-1099,-546,-1076,-423,-621,-329,-691,-158,-481,97,-133,197,33,424,153,596,545,776,771,1120,919,1414,1149,1527,1469,1734,1625,1916,1883
};

struct Cover {
    int n, blocks;
    Bits all;
    std::vector<Row> rows;
    std::vector<Word> disjoint;
    std::vector<int> cutoff;
    std::vector<Partition> partitions;
    Partition current{};

    explicit Cover(int order): n(order), all((Bits(1)<<(n*n))-1) {}

    int price(int x) const {
        if (n==8) return prices8[x-1];
        if (n==9) return prices9[x-1];
        // For small orders use a centered second moment.
        return 6*x*x-(n*n+1)*(2*n*n+1);
    }

    bool load() {
        int sum=0;
        for (int x=1; x<=n*n; ++x) sum+=price(x);
        if (sum!=0) return false;
        int x;
        while (std::scanf("%d",&x)==1) {
            Row r{};
            for (int j=0; j<n; ++j) {
                if (j && std::scanf("%d",&x)!=1) return false;
                if (x<1 || x>n*n || (r.mask>>(x-1)&1)) return false;
                r.mask |= Bits(1)<<(x-1);
                r.score += price(x);
            }
            rows.push_back(r);
        }
        std::sort(rows.begin(),rows.end(),by_score);
        const int size=static_cast<int>(rows.size());
        blocks=(size+63)/64;
        std::vector<Word> hit(n*n*blocks);
        for (int i=0; i<size; ++i)
            for (int b=0; b<n*n; ++b)
                if ((rows[i].mask>>b)&1)
                    hit[b*blocks+i/64] |= Word(1)<<(i%64);
        // The bit at j is read only for j>i.
        disjoint.assign(std::size_t(size)*blocks,~Word(0));
        for (int i=0; i<size; ++i) {
            Word *out=&disjoint[std::size_t(i)*blocks];
            for (int b=0; b<n*n; ++b)
                if ((rows[i].mask>>b)&1)
                    for (int q=i/64; q<blocks; ++q) out[q]&=~hit[b*blocks+q];
        }
        // cutoff[t] is the number of lines scoring <= t.
        int limit=rows.empty()?0:std::max(0,-n*rows.front().score);
        int j=0;
        for (int t=0; t<=limit; ++t) {
            while (j<size && rows[j].score<=t) ++j;
            cutoff.push_back(j);
        }
        return true;
    }

    std::array<const Word*,9> chosen{};
    void visit(int depth,int start,int budget,Bits unused) {
        const int left=n-depth;
        if (left==1) {
            current[depth]=unused;
            if (std::binary_search(rows.begin()+start,rows.end(),
                                   Row{unused,budget},by_score))
                partitions.push_back(current);
            return;
        }
        const int end=cutoff[budget/left];
        for (int q=start/64; q*64<end; ++q) {
            Word possible = ~Word(0);
            if (q==start/64) possible <<= start%64;
            for (int i=0; i<depth; ++i) possible &= chosen[i][q];
            while (possible) {
                int id=q*64+__builtin_ctzll(possible);
                if (id>=end) return;
                possible &= possible-1;
                const Row &r=rows[id];
                current[depth]=r.mask;
                chosen[depth]=&disjoint[std::size_t(id)*blocks];
                visit(depth+1,id+1,budget-r.score,unused^r.mask);
            }
        }
    }

    bool orthogonal(const Partition &a, const Partition &b) const {
        for (int i=0; i<n; ++i)
            for (int j=0; j<n; ++j) {
                Bits t=a[i]&b[j];
                if (!t || (t&(t-1))) return false;
            }
        return true;
    }
};

int main(int argc, char **argv) {
    int n=argc>1?std::atoi(argv[1]):0;
    if (argc!=2 || n<3 || n>9) return 2;
    Cover c(n);
    if (!c.load()) return 2;
    c.visit(0,0,0,c.all);
    long long pairs=0;
    for (std::size_t i=0; i<c.partitions.size(); ++i)
        for (std::size_t j=0; j<i; ++j)
            pairs+=c.orthogonal(c.partitions[i],c.partitions[j]);
    std::printf("n=%d lines=%zu partitions=%zu orthogonal_pairs=%lld\n",
                n,c.rows.size(),c.partitions.size(),pairs);
}
