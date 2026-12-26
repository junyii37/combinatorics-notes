// Exhaustive component check for the finishing-matrix problem.
// g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
// OMP_NUM_THREADS=3 ./verify_components 9
// OpenMP is optional. Requires 128-bit integers (GCC or Clang).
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

// Principal block A=M[R,R]. Store det A, adj A, and det(A) r_R=adj(A)1.
struct Block {
    Int det, adj[N][N], r[N];
    void extend(const Block &p, int mask, int v, const Graph &g) {
        assert(!(mask & bit(v)));
        Int t[N]{};
        for (int i=mask; i; i&=i-1)
            for (int j=mask & g[v]; j; j&=j-1)
                t[first(i)]+=p.adj[first(i)][first(j)];
        det=(1+pop(g[v]))*p.det;
        r[v]=p.det;
        for (int j=mask & g[v]; j; j&=j-1) {
            det-=t[first(j)];
            r[v]+=p.r[first(j)];
        }
        assert(det>0 && det<=387420489);
        adj[v][v]=p.det;
        for (int a=mask; a; a&=a-1) {
            int i=first(a);
            adj[i][v]=adj[v][i]=t[i];
            r[i]=(det*p.r[i]+t[i]*r[v])/p.det;
            for (int b=a; b; b&=b-1) {
                int j=first(b);
                adj[i][j]=adj[j][i]=(det*p.adj[i][j]+t[i]*t[j])/p.det;
            }
            assert(r[i]>0 && r[i]<=det);
        }
        assert(r[v]>0 && r[v]<=det);
    }
};

constexpr Int Q=Int(1)<<31;
Int floor_ratio(Wide num, Wide den) {
    assert(den>0 && num>=-den && num<=den);
    return num>=0 ? Int((Q*num)/den) : -Int((Q*(-num)+den-1)/den);
}
Int multiply_down(Int a,Int b) {
    assert(-Q<=a && a<=Q && 0<=b && b<=Q);
    return a>=0 ? (a*b)/Q : -((-a*b+Q-1)/Q);
}

struct Term { Int mass, base; };

struct Check {
    int n;
    const Graph &g;
    Check(int n0, const Graph &g0): n(n0), g(g0) {}
    int y, x, z;
    Int lead_mu, lead_det;
    Block blocks[N+1];
    Term terms[1<<(N-1)];
    int nt;
    // Enumerate all nonempty R contained in S minus y, with x or z in R.
    void add(int k, int mask, int available) {
        if (mask & (bit(x)|bit(z))) {
            Block &b=blocks[k];
            Int diff=(mask&bit(x)? b.r[x]:0)-(mask&bit(z)? b.r[z]:0);
            if ((n-k)%2==0) diff=-diff;
            if (diff) {
                Int mu=0, h=b.det;
                for (int p=mask;p;p&=p-1) {
                    int i=first(p);
                    mu+=b.r[i];
                    if (g[y]&bit(i)) h+=b.r[i];
                }
                Int mass=floor_ratio(Wide(h)*diff,Wide(b.det)*(n*b.det-mu));
                Wide num=Wide(mu)*lead_det, den=Wide(b.det)*lead_mu;
                Int power=mass<0 ? -floor_ratio(-num,den) : floor_ratio(num,den);
                terms[nt++]={mass,power};
            }
        }
        for (int p=available;p;p&=p-1) {
            int v=first(p);
            blocks[k+1].extend(blocks[k],mask,v,g);
            add(k+1,mask|bit(v),p&(p-1));
        }
    }
    int certify() {
        int full=(bit(n)-1)^bit(y), k=0, mask=0;
        blocks[0].det=1;
        for (int p=full;p;p&=p-1) {
            int v=first(p);
            blocks[k+1].extend(blocks[k],mask,v,g);
            mask|=bit(v); ++k;
        }
        Block &lead=blocks[k];
        Int main=floor_ratio(lead.r[x]-lead.r[z],lead.det);
        if (main<=0) return -1;
        lead_mu=0;
        lead_det=lead.det;
        for (int p=full;p;p&=p-1) lead_mu+=lead.r[first(p)];
        nt=0;
        add(0,0,full);
        for (int i=0;i<=80;++i) {
            Int total=0, tail=main;
            for (int j=0;j<nt;++j) {
                Term &t=terms[j];
                total+=t.mass;
                if (t.mass<0) tail+=t.mass;
                t.mass=multiply_down(t.mass,t.base);
            }
            if (total<0) return -1;
            if (tail>0) return i;
        }
        return -1;
    }
    int run() {
        for (y=0;y<n;++y)
            for (int a=(bit(n)-1)&~(g[y]|bit(y));a;a&=a-1)
                for (int b=g[y];b;b&=b-1) {
                    x=first(a); z=first(b);
                    int k=certify();
                    if (k>=0) return k;
                }
        return -1;
    }
};

int main(int argc,char **argv) {
    int top=argc==1?9:std::atoi(argv[1]);
    if (top<2 || top>N) return 2;
    std::vector<Word> keys{0};
    for (int n=2;n<=top;++n) {
        keys=grow(n,keys);
        int nc=0,low=0,univ=0,checked=0,maxK=0,failed=0;
        #pragma omp parallel for schedule(dynamic,128) reduction(+:nc,low,univ,checked,failed) reduction(max:maxK)
        for (int i=0;i<int(keys.size());++i) {
            Graph g=decode(n,keys[i]);
            if (!connected(n,g)) continue;
            ++nc;
            int mn=n,mx=0;
            for (int j=0;j<n;++j) { mn=std::min(mn,pop(g[j])); mx=std::max(mx,pop(g[j])); }
            if (mn<2) { ++low; continue; }
            if (mx==n-1) { ++univ; continue; }
            Check c{n,g};
            int k=c.run();
            if (k<0) {
                #pragma omp critical
                std::cerr<<"Uncertified graph "<<n<<" "<<keys[i]<<"\n";
                ++failed;
            } else {
                ++checked;
                maxK=std::max(maxK,k);
            }
        }
        std::cout<<"n="<<n<<" all="<<keys.size()<<" connected="<<nc<<" deg1="<<low
                 <<" universal="<<univ<<" certified="<<checked<<" maxK="<<maxK<<std::endl;
        if (failed || low+univ+checked!=nc) return 1;
    }
    std::cout<<"PASS\n";
}
