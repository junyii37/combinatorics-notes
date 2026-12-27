// Exhaustive lower bound for balanced spiders, 3 <= r <= 29.
// All rounded quantities have scale S unless indicated. See balanced.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using U = std::uint64_t;
using Wide = __uint128_t;
using Vec = std::vector<U>;
constexpr U S = U(1) << 60;
constexpr int Z = 256, limit = 277808;
constexpr int R = 29;
static void check(bool b) {
    if (!b) throw std::runtime_error("integer bound or coverage check failed");
}
static U small(Wide x) { check(x < (Wide(1)<<64)); return U(x); }
static U mul(U a, U b) { return small(Wide(a)*b/S); }
static Wide up(Wide a, Wide b) { return (a+b-1)/b; }
static U power(U x, int n) {
    U y=S;
    while(n-->0) y=mul(y,x);
    return y;
}
static int root(int n) {
    int j=1;
    while (j*j<n) ++j;
    return j;
}
struct Mesh {
    // h = step/Z. Fourier error <= 1/Q by one binomial term.
    int step;
    U Q;
    Mesh(int r, int c) {
        int k=(r-1)*c/2;
        Q = U(1) << (k<=2 ? 12 : k<=8 ? 20 : 30);
        for (step=Z*256; step>=1; step/=2) {
            constexpr U one=U(1)<<28;
            Wide a=one;
            for (int j=1;j<=std::min(20,k);++j) {
                a=a*(k-j+1)*(6*Z)*(6*Z)/(Wide(j)*(r*step)*(r*step));
                if (a>=4*Q*one) return;
            }
        }
        throw std::runtime_error("no mesh");
    }
    U integral(Wide sum) const {
        check(sum<(Wide(1)<<81));
        return small(sum*step*Q/(Z*(Q+1)));
    }
};
struct Row {
    // t = x/Z. Truncated lower estimates P_j(t), F_j(t).
    int x, lo, hi;
    Vec p, f;
    Row(int x) : x(x) {
        int m=x/Z, a=11*root(m+1)+35;
        lo=std::max(0,m-a);
        hi=m+a;
        p.resize(hi-lo+1);
        f.resize(hi-lo+2);
        p[m-lo]=S;
        for (int i=m;i>lo;--i)
            p[i-1-lo]=U(Wide(p[i-lo])*(i*Z)/x);
        for (int i=m;i<hi;++i)
            p[i+1-lo]=U(Wide(p[i-lo])*x/((i+1)*Z));
        Wide norm=a*(a+1);
        for (U v:p) norm+=v;
        norm+=up(Wide(p.front()+a)*(lo*Z),x-lo*Z);
        norm+=up(Wide(p.back()+a)*x,(hi+1)*Z-x);
        for (int i=hi-lo;i>=0;--i) {
            p[i]=U(Wide(p[i])*S/norm);
            f[i]=p[i]+f[i+1];
        }
        check(f[0]<=S);
    }
    U point(int i) const { return i<lo || i>hi ? 0 : p[i-lo]; }
    U tail(int i) const { return i>hi ? 0 : f[std::max(0,i-lo)]; }
};
using Grid = std::vector<Row>;

// Return a lower bound on G'_i at this point for one designated arm,
// after deleting that arm from the multiplicities.
static U density(const Row &t,int c,int s,int b) {
    U u=t.tail(c), v=t.tail(c+1);
    Wide a=s ? Wide(s)*mul(t.point(c-1),mul(power(u,s-1),power(v,b))) : 0;
    Wide z=b ? Wide(b)*mul(t.point(c),mul(power(u,s),power(v,b-1))) : 0;
    return small(a+z);
}

// Vertex masses per arm by direct positive quadrature and Horner's rule.
// v[0] is that arm's contribution to the hub.
static Vec masses(const Mesh &h,const Grid &g,int c,int l,int s,int b,int D) {
    std::vector<Wide> sums(D+1);
    for (const Row &t:g) {
        U w=density(t,c,s,b);
        int last=std::min(D,l-t.lo);
        for (int d=std::max(1,l-t.hi);d<=last;++d)
            sums[d]+=mul(t.p[l-d-t.lo],w);
    }
    Vec v(D+1);
    for (int d=D;d>=1;--d) {
        v[0]+=h.integral(sums[d]);
        for (int j=D-d+1;j>0;--j) v[j]=(v[j]+v[j-1])/2;
        v[0]/=2;
    }
    return v;
}
static U direct(const Mesh &h,const Grid &g,int r,int c,int b,int D) {
    int s=r-b;
    Vec u=masses(h,g,c,c,s-1,b,D);
    Vec v=b ? masses(h,g,c,c+1,s,b-1,D) : Vec(D+1);
    U hub=small(Wide(s)*u[0]+Wide(b)*v[0]);
    Wide result=Wide(hub)*hub;
    for(int j=1;j<=D;++j)
        result+=Wide(s)*u[j]*u[j]+Wide(b)*v[j]*v[j];
    return small(result/S);
}

// Arbitrary coefficients for the dual inequality. They may be shared
// by many c and b. Positive depths past an arm end contribute a penalty.
struct Test {
    U penalty;
    Vec W;
    Test(Vec v,int r) : W(v.size()) {
        v[0]=small(Wide(r)*v[0]);
        Wide norm=0;
        for (int j=0;j<int(v.size());++j) {
            check(v[j]<=S);
            norm+=Wide(j ? r : 1)*v[j]*v[j];
            check(norm<=Wide(S)*S);
        }
        penalty=small(up(norm,S));
        // W[d] <= E[v[Bin(d,1/2)]], using adjacent averages.
        for(int d=1;d<int(v.size());++d) {
            for(int j=0;j<int(v.size())-d;++j) v[j]=(v[j]+v[j+1])/2;
            W[d]=v[0];
        }
    }
};

using Sums = std::array<Wide,R>;
// For every possible number b of long arms add the lower contribution
// to E[v] from a single mesh point. The outer pair consists of the
// last surviving arm and the arm that just finished.
static void add(const Row &t,const Test &test,int r,int c,Sums &sums) {
    U a=t.point(c-1), b=t.point(c);
    if ((!a && !b) || power(t.tail(c),r-2)==0) return;
    const Vec &w=test.W;
    auto dot = [&](int length) {
        Wide sum=0;
        int last=std::min(int(w.size())-1,length-t.lo);
        for (int d=std::max(1,length-t.hi);d<=last;++d)
            sum+=Wide(w[d])*t.p[length-d-t.lo];
        return U(sum/S);
    };
    U u=dot(c),v=dot(c+1);
    U ss=mul(u,a),sl=mul(u,b)+mul(v,a),ll=mul(v,b);
    U rev[R];
    rev[r-2]=S;
    for(int j=r-3;j>=0;--j) rev[j]=mul(rev[j+1],t.tail(c));
    U f=S;
    for(int j=0;j<=r-2;++j) {
        U m=mul(rev[j],f);
        // j long arms outside the selected ordered pair.
        sums[j]+=Wide((r-j)*(r-j-1))*mul(ss,m);
        sums[j+1]+=Wide((r-j-1)*(j+1))*mul(sl,m);
        if (j+2<r) sums[j+2]+=Wide((j+2)*(j+1))*mul(ll,m);
        f=mul(f,t.tail(c+1));
    }
}

struct Stats {
    int count=0, refined=0, failed=0, where=0;
    U gap=S, closest=0;
    void record(int r,int N,U bound,U path) {
        ++count;
        if (bound>path && N==277792 && r==16) {
            closest=bound-path;
            return;
        }
        if (bound<=path) {
            if (++failed<=5)
                std::cerr<<"unresolved N="<<N<<" deficit="<<path-bound<<"\n";
        } else if (bound-path<gap) {
            gap=bound-path;
            where=N;
        }
    }
};
static Stats scan(int r,const Vec &path) {
    Stats ans;
    for (int start=1,end;start<=limit/r;start=end+1) {
        end=std::min(limit/r,start+start/50);
        int center=(start+end)/2, radius=8*root(end)+16;
        int D=std::min(end+1,radius);
        Mesh h(r,start);
        Grid grid;
        int first=std::max(1,(start-radius)*Z/h.step);
        int last=(end+radius)*Z/h.step;
        for(int k=first;k<=last;++k) grid.emplace_back(k*h.step);
        Test test(masses(h,grid,center,center,r-1,0,D),r);
        for(int c=start;c<=end;++c) {
            Sums sums{};
            for(const Row &t:grid)
                if (std::abs(t.x-c*Z)<=radius*Z) add(t,test,r,c,sums);
            for(int b=0;b<r && r*c+b<=limit;++b) {
                int N=r*c+b;
                U twice=2*h.integral(sums[b]);
                U low=twice>test.penalty ? twice-test.penalty : 0;
                if (r==16 && N==limit) continue;  // Certified counterexample.
                if (low<=path[N]+S/1000000000) {
                    ++ans.refined;
                    low=direct(h,grid,r,c,b,D);
                }
                ans.record(r,N,low,path[N]);
            }
        }
    }
    check(ans.count==limit-r+1-(r==16));
    return ans;
}
int main() {
    Vec path(limit+1,S);
    for(int i=1;i<=limit;++i) path[i]=small(up(Wide(path[i-1])*(2*i-1),2*i));
    std::array<Stats,R+1> stats;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for(int r=3;r<=R;++r) {
        stats[r]=scan(r,path);
    }
    int count=0;
    for(int r=3;r<=R;++r) {
        const auto &a=stats[r];
        std::cout<<"r="<<r<<" count="<<a.count<<" refined="<<a.refined
                 <<" min_scaled_bound="<<a.gap<<" at_N="<<a.where
                 <<" failed="<<a.failed<<std::endl;
        check(!a.failed && a.gap>S/1000000000);
        if (r==16) {
            check(a.closest>S/2000000000);
            std::cout<<"  separate N=277792 scaled_bound="<<a.closest<<"\n";
        }
        count+=a.count;
    }
    check(count==7500410);
    std::cout<<"PASS. "<<count<<" balanced spiders above path, scale "<<S<<".\n";
}
