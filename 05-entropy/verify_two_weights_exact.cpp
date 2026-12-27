// Exact verification of the two-weight scalar inequalities.
// C++17 with GMP. All numbers used in bounds are integers or rationals.
// The only approximations are certified bounds for L and square roots.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <deque>
#include <iostream>
#include <iterator>
#include <gmpxx.h>

#ifdef NDEBUG
#error Keep assertions enabled.
#endif

using Z = mpz_class;
using Q = mpq_class;
using Count = std::uint64_t;

Q ratio(long a, long b) {
    assert(b > 0);
    Q x(a, b);
    x.canonicalize();
    return x;
}
Q sq(const Q& x) { return x*x; }
Q pos(const Q& x) { return x > 0 ? x : Q(0); }

// Integer enclosures in units of 2^(-80).
constexpr int bits = 80;
const Z scale = Z(1) << bits;

Z divide(Z a, const Z& b, bool upper) {
    assert(b > 0);
    if (upper) mpz_cdiv_q(a.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    else mpz_fdiv_q(a.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return a;
}
Z scaled(const Q& x, bool upper) {
    return divide(x.get_num()*scale, x.get_den(), upper);
}
Z root(const Z& x) {
    assert(x >= 0);
    Z y;
    mpz_sqrt(y.get_mpz_t(), x.get_mpz_t());
    assert(y*y <= x && x < (y+1)*(y+1));
    return y;
}
Q lower_sqrt(const Q& x) {
    assert(x >= 0);
    Z y = root(divide(x.get_num() << (2*bits), x.get_den(), false));
    return Q(y)/scale;
}

const Z& coefficient(int j, bool upper) {
    static Z values[2][26];
    Z& a = values[upper][j];
    if (a == 0) a = divide(scale, Z((j+1)*(j+2)), upper);
    return a;
}

// Return a bound on scale * L(x/scale), x nonnegative.
Z integer_L(const Z& x, bool upper) {
    assert(x >= 0);
    if (x == 0) return scale/2;
    if (8*x <= scale) {
        // Alternating series. A Horner subtraction reverses the direction.
        Z v = 0;
        for (int j = upper ? 24 : 25; j >= 0; --j) {
            const bool high = (j % 2 == 0) ? upper : !upper;
            Z prod = x*v;
            if (high) mpz_fdiv_q_2exp(prod.get_mpz_t(), prod.get_mpz_t(), bits);
            else mpz_cdiv_q_2exp(prod.get_mpz_t(), prod.get_mpz_t(), bits);
            v = coefficient(j, high) - prod;
        }
        assert(v >= 0);
        return v;
    }
    // u/scale bounds sqrt(1+x/scale)-1 in the opposite direction.
    Z u = root(scale*(scale+x))-scale;
    if (!upper) ++u;
    assert(0 < u && u < x);
    const Z v = integer_L(u, upper);
    const Z w = 2*scale+u;
    return divide(scale*(scale*scale+2*(scale+u)*v), w*w, upper);
}
Q L(const Q& x, bool upper) {
    assert(x >= 0);
    return Q(integer_L(scaled(x, !upper), upper))/scale;
}

// Linear interpolation of the four weights at the midpoint of a slice.
// The rows give 1000 times each entry.
struct Row { int p, c, d, e, f; };
constexpr Row table[] = {
    {0,0,100,250,250}, {100,0,100,250,250}, {150,102,62,353,121},
    {180,149,67,302,140}, {200,202,64,255,154}, {220,188,69,246,175},
    {250,137,89,267,167}, {280,156,92,237,191}, {300,135,99,231,196},
    {320,132,103,218,195}, {340,230,92,178,178}, {360,312,85,150,163},
    {380,385,78,127,146}, {400,403,86,123,106}, {420,446,85,98,91},
    {440,498,78,69,80}, {460,493,84,76,38}, {480,517,77,93,18},
    {500,533,70,111,3}
};
// Endpoints in millionths of the unit interval.
constexpr int levels[] = {0,1,100,2000,10000,40000,100000,200000,350000,
                          500000,650000,800000,900000,960000,1000000};
constexpr int intervals = int(std::size(levels))-1;
Q level(int i) { return ratio(levels[i], 1000000); }
const Q half = ratio(1, 2);
const Q three_quarters = ratio(3, 4);
const Q resolution = ratio(1, 100000)*ratio(1, 100000);

struct Statistics {
    Count nodes = 0, pieces = 0, marginals = 0, marginal_visits = 0;
    Count products = 0, product_visits = 0;
} stats;

// Minimize A + B*x + C*x^2 + gamma*(u-x/2)_+^2 + d*(v-w*x)_+^2
// exactly by cutting at the two hinges and testing all possible extrema.
Q minimum(Q left, Q right, Q A, Q B, Q C, Q gamma, Q u,
          Q d = 0, Q v = 0, Q w = 0) {
    assert(0 <= left && left < right && C >= 0 && gamma >= 0 && d >= 0 && w >= 0);
    std::array<Q,4> cuts = {left, right, 2*u, w > 0 ? Q(v/w) : left};
    std::sort(cuts.begin(), cuts.end());
    Q value, current = left;
    bool seen = false;
    for (int j = 0; j < 3; ++j) {
        const Q& x = cuts[j];
        const Q& y = cuts[j+1];
        if (x < left || y > right || x == y) continue;
        assert(x == current);
        current = y;
        Q a = A, b = B, c = C;
        if (2*u > x) {
            a += gamma*sq(u);
            b -= gamma*u;
            c += gamma/4;
        }
        if (v > w*x) {
            a += d*sq(v);
            b -= 2*d*v*w;
            c += d*sq(w);
        }
        ++stats.pieces;
        Q m = std::min(Q(a+x*(b+x*c)), Q(a+y*(b+y*c)));
        if (c > 0 && 2*c*x < -b && -b < 2*c*y)
            m = a-sq(b)/(4*c);
        if (!seen || m < value) value = m;
        seen = true;
    }
    assert(seen && current == right);
    return value;
}

struct Box {
    Q a, b, h0, F;  // mean in [a,b], variance fraction in [h0,level(index)]
    int index;
    Box *left = nullptr, *right = nullptr;
    bool fine() const { return b-a <= resolution; }
};

struct Slice {
    Q p0, p1, q0, q1, low, high, gamma, d, e, f;
    std::array<Q, intervals+1> kh{};
    std::deque<Box> boxes;  // append preserves all existing references

    explicit Slice(int i) {
        p0 = ratio(i,1024);
        p1 = ratio(i+1,1024);
        q0 = 1-p1;
        q1 = 1-p0;
        low = p0*q1;
        high = p1*q0;
        const Q mid = 500*(p0+p1);
        int j = 1;
        while (table[j].p < mid) ++j;
        const Row a = table[j-1], b = table[j];
        const Q theta = (mid-a.p)/(b.p-a.p);
        assert(0 <= theta && theta <= 1);
        Q c = a.c + theta*(b.c-a.c);
        d = a.d + theta*(b.d-a.d);
        e = a.e + theta*(b.e-a.e);
        f = a.f + theta*(b.f-a.f);
        const Q factor = ratio(989,1000)/(c+4*d+e+f);
        c *= factor;
        d *= factor;
        e *= factor;
        f *= factor;
        assert(c >= 0 && d >= 0 && e >= 0 && f >= 0 && 100*(c+4*d+e+f) < 99);
        gamma = c/(ratio(9,4)+pos(1/low-6));
        for (int h = 1; h <= intervals; ++h) {
            const Q H = level(h);
            kh[h] = H == 1 ? Q(1) : Q(1-L(H/(1-H),false));
        }
    }

    Q slack(const Q& a, const Q& b, int h) const {
        assert(0 <= a && a < b && b <= 1);
        const Q H = level(h);
        const Q rmin = std::min(Q(a*(1-a)), Q(b*(1-b)));
        const Q rmax = b < half ? Q(b*(1-b)) : a > half ? Q(a*(1-a)) : Q(half/2);
        const Q u = rmin/high, U = rmax/low;
        const Q R = sq(pos(std::max(Q(a-p1), Q(p0-b))))/high;
        Q K = 0;
        if (sq(q0)*(1-b) < 4*p1) {
            K = 2*rmax*kh[h];
            if (a > 0) K -= q0/p1*sq(1-b)*L(H*(1-a)/a,false);
            if (b < 1) K -= p0/q1*sq(a)*L(H*b/(1-b),false);
            K = pos(K);
        }
        const Q t = R/H, G = e*t+f*u;
        const Q A = d*t*t+2*d*t*u, B = G-H*d*t*t-2*d*t*u, kappa = d*u*u-K;
        Q best;
        if (kappa >= 0) {
            best = minimum(0,1,A+kappa,B-2*kappa,kappa,gamma,u);
        } else {
            best = minimum(0,half,A+kappa,B+kappa*(-2+1/(2-H)),0,gamma,u);
            best = std::min(best, minimum(half,three_quarters,A+5*kappa/4,B-3*kappa/2,0,gamma,u));
            best = std::min(best, minimum(three_quarters,1,A+kappa/2,B-kappa/2,0,gamma,u));
        }
        assert(G >= 0);
        return std::min(best, minimum(1,2*u+2+1/H,0,G,0,gamma,u,d,t+U,R+U));
    }

    Box* make(Q a, Q b, int h) {
        ++stats.nodes;
        boxes.push_back({a,b,level(h-1),slack(a,b,h),h});
        return &boxes.back();
    }
    void split(Box* x) {
        if (x->left) return;
        const Q m = (x->a+x->b)/2;
        assert(x->a < m && m < x->b);
        x->left = make(x->a,m,x->index);
        x->right = make(m,x->b,x->index);
    }
    void single(Box* x) {
        ++stats.marginal_visits;
        if (x->F >= 0) {
            ++stats.marginals;
            return;
        }
        assert(!x->fine());
        split(x);
        single(x->left);
        single(x->right);
    }

    bool accepted(const Box& a, const Box& b) const {
        if (a.F < 0 || b.F < 0) return false;
        // First try the quadratic bound alone.
        Q bound = pos(1-a.a/q1)*pos(1-(1-b.b)/p1)/2;
        const Q target = a.F*b.F;
        if (sq(bound) <= target) return true;
        const Q rho2 = a.h0*b.h0;
        if (rho2 == 0) return false;
        // Each ratio uses a lower numerator and an upper denominator.
        auto correction = [&](const Q& x, const Q& y) -> Q {
            assert(x >= 0 && y > 0);
            const Q z = lower_sqrt(rho2*x/y);
            return x*pos(half-L(z,true));
        };
        auto negative = [&](const Q& x, const Q& y) -> Q {
            assert(x >= 0 && y > 0);
            return x*lower_sqrt(rho2*x/y)/6;
        };
        bound -= correction((1-a.b)*b.a,a.b*(1-b.a));
        if (bound <= 0 || sq(bound) <= target) return true;
        bound -= correction(a.a*(1-b.b),(1-a.a)*b.b);
        bound -= q0/p1*negative((1-a.b)*(1-b.b),a.b*b.b);
        bound -= p0/q1*negative(a.a*b.a,(1-a.a)*(1-b.a));
        return bound <= 0 || sq(bound) <= target;
    }
    void cross(Box* a, Box* b) {
        ++stats.product_visits;
        if (accepted(*a,*b)) {
            ++stats.products;
            return;
        }
        assert(!a->fine() || !b->fine());
        if (!a->fine() && (b->fine() || a->F < 0 || (b->F >= 0 && a->b-a->a >= b->b-b->a))) {
            split(a);
            cross(a->left,b);
            cross(a->right,b);
        } else {
            split(b);
            cross(a,b->left);
            cross(a,b->right);
        }
    }
    void check() {
        std::array<Box*,intervals> left{}, right{};
        for (int j = 0; j < intervals; ++j) {
            left[j] = make(0,q1,j+1);
            right[j] = make(q0,1,j+1);
            single(left[j]);
            single(right[j]);
        }
        for (Box* a : left)
            for (Box* b : right) cross(a,b);
    }
};

int main() {
    assert(table[0].p == 0 && table[std::size(table)-1].p == 500);
    for (std::size_t i = 1; i < std::size(table); ++i) assert(table[i-1].p < table[i].p);
    assert(levels[0] == 0 && levels[intervals] == 1000000);
    for (int h = 1; h <= intervals; ++h) assert(levels[h-1] < levels[h]);
    for (int i = 1; i < 512; ++i) Slice(i).check();

    assert(2*stats.marginals == stats.marginal_visits+511*2*intervals);
    assert(2*stats.products == stats.product_visits+511*intervals*intervals);
    std::cout << "Exact verification passed on all 511 parameter intervals.\n"
              << "Marginal boxes evaluated: " << stats.nodes << "\n"
              << "Quadratic pieces minimized: " << stats.pieces << "\n"
              << "Accepted marginal leaves: " << stats.marginals << "\n"
              << "Products visited: " << stats.product_visits << "\n"
              << "Accepted product leaves: " << stats.products << "\n";
}
