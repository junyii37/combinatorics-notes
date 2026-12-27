// Enumerate connected simple graphs with three noncut vertices.
// c++ -O3 -std=c++17 verify_three.cpp -o verify_three
// python3 -ESB verify_three.py ./verify_three 1000
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
constexpr U p = 2147483647;
std::vector<U> inv;

U mul(U a,U b) { return (a*b)%p; }
U sub(U a,U b) { return (a+p-b)%p; }

// Unnormalised sum of squared probabilities. With t=0 this is a tree
// with arm lengths a[i]. With t=1 the centre is replaced by a triangle.
// In both cases l[i] is three times the effective arm length.
U score(const std::array<int,3> &a,int t) {
    U l[3];
    for (int i=0; i<3; ++i) l[i]=3*a[i]+t;
    U q=inv[l[0]*l[1]+l[1]*l[2]+l[0]*l[2]];
    U row[3][3]{}, hub[3]{}, result=0;
    for (int i=0; i<3; ++i) {
        U j=(i+1)%3, k=(i+2)%3;
        U r=inv[l[j]+l[k]], weight=mul(q,l[j]*l[k]);
        for (int h=0; h<3; ++h) if (i!=h) {
            row[i][h]=mul(l[h],r);
            hub[h]+=mul(row[i][h],weight);
        }
    }
    for (U &x:hub) {
        x%=p;
        if (!t) result+=mul(x,x);
    }
    // Sum the squared norm of row[i]-j*(row[i]-hub)/(l[i]/3)
    // over the actual arm vertices j=0,...,b, without the hub.
    for (int i=0; i<3; ++i) {
        U b=a[i]-1+t;
        U r=mul(3,inv[l[i]]);
        U u=mul(b*(b+1),r);
        U v=mul(b*(b+1)*(2*b+1)/6,mul(r,r));
        for (int j=0; j<3; ++j) {
            U d=sub(row[i][j],hub[j]);
            result+=mul(b+1,mul(row[i][j],row[i][j]))
                    +p-mul(u,mul(d,row[i][j]))+mul(v,mul(d,d));
        }
    }
    return result%p;
}

int main(int argc,char **argv) {
    int limit=argc==2 ? std::atoi(argv[1]) : 1000;
    if (limit<3 || limit>1000 || argc>2) return 2;
    inv.resize(3*limit*limit+1);
    inv[1]=1;
    for (U i=2; i<inv.size(); ++i) {
        inv[i]=p-mul(p/i,inv[p%i]);
        if (mul(i,inv[i])!=1) throw std::logic_error("inverse");
    }
    using Entry=std::array<U,4>;
    for (int n=3; n<=limit; ++n) {
        std::vector<Entry> data;
        for (int t=0; t<2; ++t) {
            int s=n-1-2*t;
            for (int x=1-t; 3*x<=s; ++x) for (int y=x; 2*y+x<=s; ++y) {
                std::array<int,3> a{x,y,s-x-y};
                data.push_back({score(a,t),U(x),U(y),U(t)});
            }
        }
        std::sort(data.begin(),data.end());
        std::cout<<"order "<<n<<" "<<data.size()<<"\n";
        for (std::size_t j=0; j<data.size(); ++j) {
            const auto &v=data[j];
            for (std::size_t k=j; k>0 && data[k-1][0]==v[0]; --k) {
                const auto &u=data[k-1];
                std::cout<<"pair "<<u[0]<<" "<<u[1]<<" "<<u[2]<<" "<<u[3]
                         <<" "<<v[1]<<" "<<v[2]<<" "<<v[3]<<"\n";
            }
            if (n<=10)
                std::cout<<"small "<<v[0]<<" "<<v[1]<<" "<<v[2]<<" "<<v[3]<<"\n";
        }
    }
}
