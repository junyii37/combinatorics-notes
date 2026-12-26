// Generate admissible lines in increasing lexicographic order.
// Build with Clang or GCC (unsigned 128-bit integer support required).
#include <cstdio>
#include <cstdlib>
using Bits = __uint128_t;
int n, cells, row[10];
long long count = 0;

int first(Bits b) {
    if (static_cast<unsigned long long>(b)) return __builtin_ctzll(b);
    return 64 + __builtin_ctzll(b >> 64);
}

// With m marks the m-1 consecutive gaps are distinct and >= 2.
// Bound the sum of distances to the leftmost (or rightmost) mark.
int offset(int m) {
    int sum = 0;
    for (int j=1; j<m; ++j) sum += j*(m-j+1);
    return sum;
}

void extend(int depth,int residual,Bits diff,Bits reverse,Bits marks) {
    int left = n-depth;
    int lo = residual - (left-1)*cells + offset(left-1);
    if (residual < offset(left)) return;
    int hi = (residual-offset(left))/left;
    int lower = depth ? row[depth-1]+2 : 1;
    if (lo<lower) lo=lower;
    if (hi>cells) hi=cells;
    if (lo>hi) return;
    Bits candidates = ((Bits(1)<<(hi+1))-1) & (~Bits(0)<<lo);
    for (Bits b=candidates; b; b &= b-1) {
        int x = first(b);
        Bits added = reverse >> (cells-x);  // positions x-y for earlier y
        if (added & diff) continue;
        Bits complements = added & marks;
        // Distinct a+b=x would set both bits a and b. A lone x/2 is allowed.
        if (complements & (complements-1)) continue;
        row[depth]=x;
        if (left==1) {
            ++count;
            for (int i=0; i<n; ++i) std::printf("%d%c",row[i],i+1==n?'\n':' ');
        } else {
            extend(depth+1,residual-x,diff|added,reverse|(Bits(1)<<(cells-x)),
                   marks|(Bits(1)<<x));
        }
    }
}

int main(int argc,char **argv) {
    n = argc>1 ? std::atoi(argv[1]) : 10;
    if (argc>2 || n<3 || n>10) return 2;
    cells=n*n;
    extend(0,n*(cells+1)/2,0,0,0);
    std::fprintf(stderr,"n=%d lines=%lld\n",n,count);
}
