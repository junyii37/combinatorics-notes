// g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math verify_chains.cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error "Run with assertions enabled"
#endif
#ifdef __FAST_MATH__
#error "Fast math is incompatible with the interval calculations"
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && sizeof(double) == 8);
using U = uint64_t;
// Adjacent binary64 values. The direction for negative values is reversed.
template <typename T, typename From> T bits(From value) {
    static_assert(sizeof(T) == sizeof(From));
    T result;
    memcpy(&result, &value, sizeof(T));
    return result;
}
double up(double a) {
    if (a == 0)
        return numeric_limits<double>::denorm_min();
    return bits<double>(bits<U>(a) + (a < 0 ? U(-1) : U(1)));
}
double down(double a) {
    return -up(-a);
}
struct I {
    double l, h;
    I() : l(0), h(0) {}
    I(double x) : l(x), h(x) {}
    I(double a, double b) : l(a), h(b) {}
};
I operator+(I a, I b) {
    return {down(a.l + b.l), up(a.h + b.h)};
}
I operator-(I a, I b) {
    return {down(a.l - b.h), up(a.h - b.l)};
}
I operator*(I a, I b) {
    if (a.l >= 0 && b.l >= 0)
        return {down(a.l * b.l), up(a.h * b.h)};
    if (b.l >= 0)
        return {down(a.l * b.h), up(a.h * (a.h < 0 ? b.l : b.h))};
    if (a.l >= 0)
        return b * a;
    double r = a.l * b.l, s = a.l * b.h, t = a.h * b.l, u = a.h * b.h;
    return {down(min(min(r, s), min(t, u))), up(max(max(r, s), max(t, u)))};
}
I operator/(I a, I b) {
    assert(b.l > 0);
    return {down(a.l / (a.l < 0 ? b.l : b.h)), up(a.h / (a.h < 0 ? b.h : b.l))};
}
I sq(I a) {
    double x = a.l * a.l, y = a.h * a.h;
    return {a.l <= 0 && a.h >= 0 ? 0 : down(min(x, y)), up(max(x, y))};
}
I smalllog(I x) {
    // log(1+x)=2 atanh(x/(2+x)). Valid for -0.01 <= x <= 1.01.
    I y = x / (2 + x), w = sq(y);
    I s = I(1) / 11;
    for (int j = 9; j >= 1; j -= 2)
        s = I(1) / j + w * s;
    // Tail coefficient after y^10 bounded by 1/(13(1-y^2)).
    I t = w * w * w;
    return 2 * y * (s + sq(t) * I(0, 0.1));
}
I logone(I x) {
    assert(x.l > 0);
    if (x.h <= 1)
        return smalllog(x);
    int k;
    frexp(1 + x.h, &k);
    --k;
    I r = (1 + x) / ldexp(1., k) - 1;
    assert(r.l >= -0.01 && r.h <= 1.01);
    return smalllog(r) + k * I(0.693147180559, 0.693147180560);
}
// Each cell records word counts by their number of ones.
// The determinant magnitude is p^e q^(2n-e).
struct Matrix {
    array<array<int, 24>, 4> c{};
    int e = 0;
};
using Path = vector<int>;
vector<Matrix> tables(const Path &path) {
    int d = path[0], n = d + 1;
    Matrix m;
    m.c[1][d] = m.c[2][1] = 1;
    m.e = n;
    vector<Matrix> level{m};
    for (int l = 1; l < (int)path.size(); ++l) {
        d = path[l];
        vector<Matrix> v;
        for (auto &a : level) {
            Matrix x, y;
            x.e = a.e + d - 1;
            y.e = a.e + d + 1;
            for (int c = 0; c < 2; ++c)
                for (int j = 0; j <= n; ++j) {
                    int b = a.c[c][j], f = a.c[c + 2][j];
                    x.c[c][j + d - 1] = b + f;
                    x.c[c + 2][j] = f;
                    y.c[c][j + d] = b;
                    y.c[c + 2][j + 1] = b + f;
                }
            v.push_back(x);
            v.push_back(y);
        }
        n += d;
        level = move(v);
    }
    return level;
}
I bound(const vector<Matrix> &level, int k, int n, I p) {
    I q = 1 - p, P[48], Q[48], base[24], alp[24];
    P[0] = Q[0] = 1;
    for (int j = 1; j <= 2 * n; ++j) {
        P[j] = P[j - 1] * p;
        Q[j] = Q[j - 1] * q;
    }
    for (int j = 0; j <= n; ++j) {
        base[j] = P[j] * Q[n - j];
        alp[j] = sq(j - n * p) - j * Q[2] - (n - j) * P[2];
    }
    I sum;
    for (const auto &a : level) {
        I x[4], b[4], c[4];
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j <= n; ++j)
                if (a.c[i][j]) {
                    I t = a.c[i][j] * base[j];
                    x[i] = x[i] + t;
                    b[i] = b[i] + j * t;
                    c[i] = c[i] + alp[j] * t;
                }
        I r[2] = {x[0] + x[1], x[2] + x[3]};
        I v[2] = {x[0] + x[2], x[1] + x[3]};
        I T = r[0] + r[1], d = P[a.e] * Q[2 * n - a.e], delta = d / T;
        I u[2] = {(b[0] + b[1]) / r[0], (b[2] + b[3]) / r[1]};
        I w[2] = {(b[0] + b[2]) / v[0], (b[1] + b[3]) / v[1]};
        I z = (b[0] + b[1] + b[2] + b[3]) / T;
        sum = sum - 2 * delta * (u[0] - u[1]) * (w[0] - w[1]);
        for (int i = 0; i < 4; ++i)
            if (x[i].h > 0) {
                int h = i / 2, j = i % 2;
                I y = h == j ? delta / x[i] : d / (r[h] * v[j]);
                I lg(logone(y.l).l, logone(y.h).h);
                if (h == j)
                    sum = sum + c[i] * lg;
                else
                    sum = sum - c[i] * lg;
                if (k <= 4)
                    sum = sum - x[i] * sq(b[i] / x[i] - u[h] - w[j] + z);
            }
    }
    return sum / (p * q);
}
const int budgets[] = {6, 7, 8, 9, 8, 7, 6, 5, 4};
const int limits[] = {598, 180, 45, 12, 7, 5, 4, 3, 2};
int counts[9], leaves[9];
void check(const Path &path) {
    int k = (int)path.size() - 1, n = 1;
    for (int d : path)
        n += d;
    assert(n <= 23);
    auto level = tables(path);
    assert(level.size() == (size_t(1) << k));
    ++counts[k];
    vector<I> pending{{down(0.01), 0.5}};
    while (!pending.empty()) {
        I p = pending.back();
        pending.pop_back();
        if (16 * (p.h - p.l) <= p.l && (1000 * bound(level, k, n, p)).h < limits[k]) {
            ++leaves[k];
            continue;
        }
        if (p.h - p.l < 1e-9) {
            cerr << "Failed on ";
            for (auto d : path)
                cerr << d << ' ';
            cerr << p.l << ' ' << p.h << endl;
            abort();
        }
        double x = (p.l + p.h) / 2;
        pending.emplace_back(p.l, x);
        pending.emplace_back(x, p.h);
    }
}
void generate(Path &p, int length, int budget) {
    if (!length) {
        check(p);
        return;
    }
    for (int j = 0; j <= budget; ++j) {
        p.push_back(j + 2);
        generate(p, length - 1, budget - j);
        p.pop_back();
    }
}
int main() {
    assert(fegetround() == FE_TONEAREST);
    assert(up(1.0) == nextafter(1.0, 2.0) && down(-1.0) == nextafter(-1.0, -2.0));
    volatile double tiny = numeric_limits<double>::denorm_min();
    assert(tiny > 0 && tiny * 2 > tiny);
    constexpr int expected[] = {7, 36, 165, 715, 1287, 1716, 1716, 1287, 715};
    Path p;
    for (int k = 0; k < 9; ++k) {
        generate(p, k + 1, budgets[k]);
        assert(counts[k] == expected[k]);
        cout << "k=" << k << "  paths=" << counts[k] << "  intervals=" << leaves[k]
             << "  bound=" << limits[k] << "/1000" << endl;
    }
}
