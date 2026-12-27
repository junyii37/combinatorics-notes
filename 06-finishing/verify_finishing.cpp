// Exhaustive labelled finishing-matrix check, including permutation symmetries.
// c++ -O3 -std=c++17 -fopenmp verify_finishing.cpp -o verify_finishing
// OMP_NUM_THREADS=3 ./verify_finishing 10
// See finite.md for the one-sided use of residues and the stopping conditions.
#include "small_graphs.hpp"
#include <string>
#include <utility>

using F = std::uint32_t;
using W = std::uint64_t;
struct Matrix { F a[N][N]; };

template<F p>
struct Field {
    inline static std::vector<F> inverse;

    static inline F reduce(W x) {
        if constexpr (p!=(F(1)<<31)-1) return x%p;
        // Here x < p^2, so the folded result is less than 2p.
        F a = (x & p) + (x>>31);
        return a >= p ? a-p : a;
    }
    static inline F mul(F a, F b) { return reduce(W(a)*b); }
    static inline F add(F a, F b) { F t=a+b; return t>=p ? t-p : t; }
    static inline F sub(F a, F b) { return a>=b ? a-b : p-b+a; }

    static void prepare(int n) {
        // The bound is a convenience only. Every lookup is range checked.
        unsigned bound=1;
        for (int i=2; i<n; ++i) bound*=n;
        inverse.resize(1+bound);
        inverse[1]=1;
        for (F a=2; a<=bound; ++a)
            inverse[a]=p-mul(p/a,inverse[p%a]);
        for (F a=1; a<=bound; ++a)
            if (mul(a,inverse[a])!=1) throw std::logic_error("inverse table");
    }

    struct Evaluator {
        int n, z;
        Graph g, degree, order;
        W total[N][N]{};

        explicit Evaluator(int size,const Graph &graph) : n(size), z(n-1), g(graph) {
            for (int i=0; i<n; ++i) degree[i]=pop(g[i]);
        }

        // Parent inverse B on the selected k vertices. To adjoin x use the
        // Schur complement s = d_x - b^T B b for its incidence vector b.
        // Return s^(-1), set u = (B b, 1), and set det_child.
        template<int k>
        F border(const Matrix &B,F det,int x,F *u,F &det_child) const {
            W v[k+1]{};
            for (int j=0; j<k; ++j) if (g[x]&bit(order[j]))
                for (int i=0; i<k; ++i) v[i]+=B.a[j][i];
            W dot=0;
            for (int i=0; i<k; ++i) {
                u[i]=reduce(v[i]);
                if (g[x]&bit(order[i])) dot+=u[i];
            }
            u[k]=1;
            F s=sub(degree[x],reduce(dot));
            det_child=mul(det,s);
            if (!det_child || det_child>=inverse.size())
                throw std::logic_error("principal determinant outside table");
            return mul(det,inverse[det_child]);
        }

        template<int k>
        void visit(const Matrix &B,F det,int first_available) {
            if (k==z) {
                // W = V without z. Its partner V is excluded.
                for (int i=0; i<k; ++i)
                    for (int j=0; j<=i; ++j)
                        total[order[i]][order[j]]+=p-B.a[i][j];
                return;
            }
            // Pair this subset R with R plus z. The padded parent
            // cancels, leaving a signed rank-one difference.
            F u[k+1], child_det;
            F r=border<k>(B,det,z,u,child_det);
            if ((z-k)&1) r=p-r;
            for (int i=0; i<k; ++i) {
                F t=mul(u[i],r);
                for (int j=0; j<=i; ++j)
                    total[order[i]][order[j]]+=mul(t,u[j]);
                total[z][order[i]]+=t;
            }
            total[z][z]+=r;

            if constexpr (k<N-1) {
                for (int x=first_available; x<z; ++x) {
                    Matrix C;
                    r=border<k>(B,det,x,u,child_det);
                    for (int i=0; i<k; ++i) {
                        F t=mul(u[i],r);
                        for (int j=0; j<=i; ++j)
                            C.a[j][i]=C.a[i][j]=add(B.a[i][j],mul(t,u[j]));
                        C.a[k][i]=C.a[i][k]=t;
                    }
                    C.a[k][k]=r;
                    order[k]=x;
                    visit<k+1>(C,child_det,x+1);
                }
            }
        }

        Matrix run() {
            Matrix empty{}, result{};
            visit<0>(empty,1,0);
            for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j)
                total[j][i]=total[i][j]=reduce(total[i][j]);
            // P = I + total * L.
            for (int i=0; i<n; ++i) {
                W check=0;
                for (int j=0; j<n; ++j) {
                    W t=0;
                    for (int b=g[j]; b; b&=b-1) t+=total[i][first(b)];
                    result.a[i][j]=sub(reduce(total[i][j]*degree[j]+(i==j)),reduce(t));
                    check+=result.a[i][j];
                }
                if (result.a[i][i]!=0 || reduce(check)!=1)
                    throw std::logic_error("invalid probability identities");
            }
            return result;
        }
    };


    static F moment(int n,const Matrix &m) {
        F result=0;
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
            result=add(result,mul(m.a[i][j],m.a[i][j]));
        return result;
    }
}; // Field

using Primary=Field<2147483647>;
using Secondary=Field<1000000007>;

// A cheap invariant for pruning the search for extra permutations.
// A collision only creates more work.
W mix(W a) {
    a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
    a=(a^(a>>27))*0x94d049bb133111ebULL;
    return a^(a>>31);
}
struct Colored {
    Matrix m;
    Code label{};
    Colored(int n,const Graph &g) : m(Primary::Evaluator(n,g).run()) {
        for (int i=0; i<n; ++i) {
            for (int j=0; j<n; ++j)
                label[i]+=mix((W(m.a[i][j])<<32)+m.a[j][i]);
        }
    }
    bool uniform(int n) const {
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
            if (i!=j && Primary::mul(n-1,m.a[i][j])!=1) return false;
        return true;
    }
};

struct Match {
    int n;
    const Colored &a, &b;
    // The first k vertices in left are assigned to those in right.
    Graph left{}, right{};
    bool accepts(int k,int x,int y) const {
        if (a.label[x]!=b.label[y]) return false;
        for (int i=0; i<k; ++i)
            if (a.m.a[x][left[i]]!=b.m.a[y][right[i]] ||
                a.m.a[left[i]][x]!=b.m.a[right[i]][y]) return false;
        return true;
    }
    bool extend(int k,int domain,int range) {
        if (!domain) return true;
        int x=first(domain);
        left[k]=x;
        for (int s=range; s; s&=s-1) {
            int y=first(s);
            if (!accepts(k,x,y)) continue;
            right[k]=y;
            if (extend(k+1,domain^bit(x),range^bit(y))) return true;
        }
        return false;
    }
    bool extra_symmetry(const Graph &g) {
        // A permutation changing the graph must map an edge to a
        // nonedge. Test extendibility starting with such a pair.
        int all=bit(n)-1;
        for (int x=0; x<n; ++x) for (int y=0; y<n; ++y) {
            if (!accepts(0,x,y)) continue;
            left[0]=x; right[0]=y;
            for (int i=g[x] & (bit(x)-1); i; i&=i-1) {
                int u=first(i);
                for (int j=all & ~(g[y]|bit(y)); j; j&=j-1) {
                    int v=first(j);
                    if (!accepts(1,u,v)) continue;
                    left[1]=u; right[1]=v;
                    if (extend(2,all^bit(x)^bit(u),all^bit(y)^bit(v))) return true;
                }
            }
        }
        return false;
    }
};

// Count graph automorphisms independently of the probability computation.
// The source vertices are assigned in order. Filter candidates by degree
// and neighbour degrees, then require all earlier adjacencies to agree.
struct Orbit {
    Graph allowed{}, image{};
    int n;
    const Graph &g;
    Orbit(int size,const Graph &edges) : n(size), g(edges) {
        Code tag{};
        for (int i=0; i<n; ++i) {
            tag[i]=Word(pop(g[i]))<<40;
            for (int b=g[i]; b; b&=b-1)
                tag[i]+=Word(1)<<(4*pop(g[first(b)]));
        }
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
            if (tag[i]==tag[j]) allowed[i]|=bit(j);
    }
    int count(int x,int unused) {
        if (x==n) return 1;
        int total=0;
        int choices=allowed[x] & unused;
        for (int k=0; k<x && choices; ++k)
            choices&=(g[x]&bit(k)) ? g[image[k]] : ~g[image[k]];
        for (int b=choices; b; b&=b-1) {
            image[x]=first(b);
            total+=count(x+1,unused^bit(image[x]));
        }
        return total;
    }
    W labelled() {
        int factorial=1;
        for (int i=2; i<=n; ++i) factorial*=i;
        int aut=count(0,bit(n)-1);
        if (!aut || factorial%aut) throw std::logic_error("orbit size");
        return factorial/aut;
    }
};

// Connected labelled graphs, by exposing the component of vertex zero.
W expected(int n) {
    W c[N+1]{};
    for (int m=1; m<=n; ++m) {
        c[m]=W(1)<<(m*(m-1)/2);
        W choose=1;
        for (int k=1; k<m; ++k) {
            c[m]-=choose*c[k]*(W(1)<<((m-k)*(m-k-1)/2));
            choose=choose*(m-k)/k;
        }
    }
    return c[n];
}

using Record=std::pair<F,Word>;
bool check(int n,const std::vector<Word> &keys) {
    std::vector<Record> records;
    W cliques=0, cycles=0, failed=0, labelled=0;
    #pragma omp parallel reduction(+:cliques,cycles,failed,labelled)
    {
        std::vector<Record> local;
        #pragma omp for schedule(dynamic,256)
        for (int idx=0; idx<int(keys.size()); ++idx) {
            Graph g=decode(n,keys[idx]);
            if (!connected(n,g)) continue;
            labelled+=Orbit(n,g).labelled();
            Colored data(n,g);
            bool complete=true, cycle=true;
            for (int i=0; i<n; ++i) {
                complete &= pop(g[i])==n-1;
                cycle &= pop(g[i])==2;
            }
            if (data.uniform(n)!=(complete || cycle) ||
                (!complete && !cycle && Match{n,data,data}.extra_symmetry(g))) {
                #pragma omp critical
                std::cerr<<"Unexpected uniformity or extra symmetry: "<<n<<" "<<keys[idx]<<"\n";
                ++failed;
            }
            if (complete) ++cliques;
            else if (cycle) { ++cycles; continue; }
            local.emplace_back(Primary::moment(n,data.m),keys[idx]);
        }
        #pragma omp critical
        records.insert(records.end(),local.begin(),local.end());
    }
    std::sort(records.begin(),records.end());
    W pairs=0;
    #pragma omp parallel for schedule(dynamic,4096) reduction(+:pairs,failed)
    for (int j=1; j<int(records.size()); ++j)
        for (int i=j; i>0 && records[i-1].first==records[j].first; --i) {
            ++pairs;
            Word x=records[i-1].second, y=records[j].second;
            Matrix a=Secondary::Evaluator(n,decode(n,x)).run();
            Matrix b=Secondary::Evaluator(n,decode(n,y)).run();
            if (Secondary::moment(n,a)==Secondary::moment(n,b)) {
                #pragma omp critical
                std::cerr<<"Unseparated moments: "<<n<<" "<<x<<" "<<y<<"\n";
                ++failed;
            }
        }
    if (cliques!=1 || cycles!=W(n>=4) || labelled!=expected(n)) ++failed;
    std::cout<<"n="<<n<<" all="<<keys.size()<<" connected="<<records.size()+cycles
        <<" labelled="<<labelled<<" nonuniform="<<records.size()-cliques
        <<" primary_ties="<<pairs<<" unresolved="<<failed<<std::endl;
    return failed==0;
}

int main(int argc,char **argv) {
    int limit=argc>=2 ? std::atoi(argv[1]) : 8;
    if (limit<2 || limit>N || argc>3) {
        std::cerr<<"Usage: verify_finishing [2..10 [--dump]]\n";
        return 2;
    }
    Primary::prepare(limit);
    Secondary::prepare(limit);
    std::vector<Word> keys{0};
    for (int n=2; n<=limit; ++n) {
        keys=grow(n,keys);
        if (argc==3) {
            if (std::string(argv[2])!="--dump") return 2;
            for (auto key:keys) {
                Graph g=decode(n,key);
                if (!connected(n,g)) continue;
                auto m=Primary::Evaluator(n,g).run();
                auto q=Secondary::Evaluator(n,g).run();
                std::cout<<n<<" "<<key;
                for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
                    std::cout<<" "<<m.a[i][j]<<" "<<q.a[i][j];
                std::cout<<"\n";
            }
        } else if (!check(n,keys)) return 1;
    }
    if (argc!=3) std::cout<<"PASS\n";
}
