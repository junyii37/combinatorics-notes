// Exhaustive component check for the finishing-matrix problem.
// g++ -std=c++17 -O3 -fopenmp verify_components.cpp -o verify_components
// OMP_NUM_THREADS=3 ./verify_components 9
// OpenMP is optional. Requires 128-bit integers (GCC or Clang).
#include "small_graphs.hpp"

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
