// C++17. Exhaust the slab problem by necessary two-dimensional sections.
// All arrays and bit shifts below cover 1 <= n <= 9, hence side <= 45.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using std::array;
using std::min;
using std::vector;
using Mask = std::uint64_t;
constexpr int N = 9, S = N * (N+1) / 2;
struct Rect {
    int w, h;
    int area() const { return w*h; }
};
struct Box {
    int d[3];  // sorted
    int volume() const { return d[0]*d[1]*d[2]; }
    Rect face(int normal) const {
        return {d[normal == 0 ? 1 : 0], d[normal == 2 ? 1 : 2]};
    }
};

struct Search {
    int n, side;
    Box box[N+1];  // indexed by slab labels 1,...,n
    vector<Box> choices[N+1];
    vector<char> reachable[N+1];
    long long by_volume = 0, by_gap = 0, by_line = 0, by_square = 0;
    Rect face[N];
    int top[S] = {};

    // Subset sums formed by taking zero or one side of each remaining face.
    Mask lengths(int count, int omit = -1) const {
        Mask m = 1;
        for (int i=0; i<count; ++i)
            if (i != omit) m |= (m << face[i].w) | (m << face[i].h);
        return m;
    }

    // Exact tiling of the square. The input faces have total area side^2.
    bool tile(int count) {
        if (count == 0) return true;
        int x = std::min_element(top,top+side)-top;
        int y = top[x], gap = 1;
        while (x+gap<side && top[x+gap]==y) ++gap;
        Mask m = lengths(count);
        if (!((m >> gap)&1)) return false;
        for (int j=0; j<side; ++j)
            if (!((m >> (side-top[j]))&1)) return false;
        for (int i=0; i<count; ++i) {
            std::swap(face[i],face[count-1]);
            Rect q = face[count-1];
            for (int turn=0; turn<2; ++turn) {
                if (turn && q.w==q.h) break;
                if (turn) std::swap(q.w,q.h);
                if (q.w>gap || y+q.h>side) continue;
                std::fill_n(top+x,q.w,y+q.h);
                bool found = tile(count-1);
                std::fill_n(top+x,q.w,y);
                if (found) {
                    std::swap(face[i],face[count-1]);
                    return true;
                }
            }
            std::swap(face[i],face[count-1]);
        }
        return false;
    }

    // A line through any face must have its residual length supplied by others.
    bool check_faces(int count, bool exact) {
        for (int i=0; i<count; ++i) {
            Mask m = lengths(count,i);
            if (!((m >> (side-face[i].w))&1) ||
                !((m >> (side-face[i].h))&1)) return false;
        }
        return !exact || tile(count);
    }

    // For a chosen target face, enumerate each other slab as absent or
    // supplying a single face. Every rectangle is stored shorter side first.
    bool extend(int k,int skip,int area,int count,int limit,bool exact) {
        if (area==0) return check_faces(count,exact);
        k=min(k,limit);
        if (k==skip) --k;
        if (k<=0) return false;
        if (extend(k-1,skip,area,count,limit,exact)) return true;
        const Box &b=box[k];
        for (int t=0; t<3; ++t) {
            if (t && b.d[t]==b.d[t-1]) continue;
            Rect r=b.face(t);
            if (r.w>limit || r.area()>area) continue;
            face[count]=r;
            if (extend(k-1,skip,area-r.area(),count+1,
                       min(limit,side-r.w),exact)) return true;
        }
        return false;
    }

    // A column through a face of area A and normal extent d has a gap
    // side-d. Only slabs of index <= that gap can fill the residual volume.
    bool gaps() const {
        for (int i=n; i>=1; --i) {
            for (int t=2; t>=0; --t) {
                int gap=side-box[i].d[t];
                if (gap>=n) break;
                int available=0;
                for (int j=1; j<=gap; ++j)
                    if (j!=i) available+=box[j].volume();
                if (available<gap*box[i].face(t).area()) return false;
            }
        }
        return true;
    }

    void inspect() {
        ++by_volume;
        if (!gaps()) return;
        ++by_gap;
        // Try the widest short sides first, as they constrain the other faces.
        int order[N];
        for (int i=0; i<n; ++i) {
            int j=i;
            while (j>0 && box[order[j-1]].d[1]<box[i+1].d[1]) {
                order[j]=order[j-1];
                --j;
            }
            order[j]=i+1;
        }
        for (bool exact : {false,true}) {
            for (int t=0; t<3; ++t) {
                for (int j=0; j<n; ++j) {
                    int i=order[j];
                    if (t && box[i].d[t]==box[i].d[t-1]) continue;
                    Rect r=box[i].face(t);
                    face[0]=r;
                    if (!extend(n,i,side*side-r.area(),1,side-r.w,exact)) return;
                }
            }
            if (!exact) ++by_line;
        }
        ++by_square;
        std::printf("  candidate n=%d side=%d",n,side);
        for (int i=1; i<=n; ++i)
            std::printf(" %dx%dx%d",i,box[i].d[1],box[i].d[2]);
        std::puts("");
    }

    void enumerate(int k,int volume) {
        if (k==0) { inspect(); return; }
        for (const Box &b: choices[k]) {
            int rest=volume-b.volume();
            if (rest<0) break;
            if (reachable[k-1][rest]) {
                box[k]=b;
                enumerate(k-1,rest);
            }
        }
    }

    void run(int labels,int length) {
        n=labels;
        side=length;
        int target=side*side*side;
        reachable[0].assign(target+1,0);
        reachable[0][0]=1;
        for (int k=1; k<=n; ++k) {
            reachable[k].assign(target+1,0);
            for (int i=k; i<=side; i+=k) {
                for (int j=i; j<=side; j+=k) {
                    choices[k].push_back({{k,i,j}});
                    int v=k*i*j;
                    for (int a=v; a<=target; ++a)
                        reachable[k][a] |= reachable[k-1][a-v];
                }
            }
            std::sort(choices[k].begin(),choices[k].end(),
                      [](const Box &a,const Box &b){return a.volume()<b.volume();});
        }
        if (reachable[n][target]) enumerate(n,target);
        std::printf("%d %d %lld %lld %lld %lld\n",n,side,by_volume,by_gap,by_line,by_square);
        std::fflush(stdout);
    }
};

int main(int argc,char **argv) {
    int selected=argc>1 ? std::atoi(argv[1]) : 0;
    int low=argc>2 ? std::atoi(argv[2]) : 1;
    int high=argc>3 ? std::atoi(argv[3]) : S;
    if (argc>4 || selected<0 || selected>N || low<1 || high>S || low>high) return 2;
    std::puts("n side volume gaps lines squares");
    bool pass=true;
    for (int n=1; n<=N; ++n) {
        if (selected && n!=selected) continue;
        for (int side=std::max(2*n-1,low); side<=min(n*(n+1)/2,high); ++side) {
            Search checker{};
            checker.run(n,side);
            int expected=(n==1 && side==1) || (n==3 && side==6);
            if (checker.by_square!=expected) pass=false;
        }
    }
    return pass ? 0 : 1;
}
