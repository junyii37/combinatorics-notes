// Direct recomputation of the lower bound in (P22) of powers.pdf.
// C++17, no libraries outside the standard library. No input files.
// Every support value in (P23) and (P24) is computed by a full prefix scan.
// Search is used only to choose tangents, which need not be optimal.

#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {
using Integer = long long;
using Table = std::vector<Integer>;
constexpr Integer N = 100000;
constexpr Integer H = N / 2;
constexpr Integer square = N * N;
constexpr Integer cube = N * square;
static_assert(std::numeric_limits<Integer>::digits >= 63);

void require(bool ok, const char* detail) {
    if (!ok) {
        std::cerr << "Check failed: " << detail << '\n';
        std::exit(1);
    }
}

// a*N + b, with 0 <= b < N. For fixed-point output this represents
// (a*N + b)/N^4. A 64-bit integer alone does not hold values near N^4.
struct Wide {
    Integer a;
    Integer b;
};

bool operator<(Wide x, Wide y) {
    return x.a != y.a ? x.a < y.a : x.b < y.b;
}

Wide normalize(Integer a, Integer b) {
    a += b / N;
    b %= N;
    if (b < 0) {
        --a;
        b += N;
    }
    return {a, b};
}

// Compute x*y with 0 <= y <= N and |x| <= 10*N^3.
Wide product(Integer x, Integer y) {
    return normalize((x / N) * y, (x % N) * y);
}

// All uses for output have nonnegative values.
void print_numerator(Wide x) {
    require(x.a >= 0, "negative reported root bound");
    std::cout << x.a << std::setfill('0') << std::setw(5) << x.b;
}

// Tangent chooser only. The input table need not be convex. The local
// comparison guesses a minimizing q, but no guessed minimum is ever used
// as a bound. The direct scan below checks all q for the chosen tangent.
Integer guess_argmin(const Table& L, Integer i, Integer slope) {
    Integer lo = 0, hi = i;
    while (lo < hi) {
        const Integer mid = (lo + hi) / 2;
        if (L[mid + 1] - L[mid] <= slope) lo = mid + 1;
        else hi = mid;
    }
    if (L[i] - slope*i <= L[lo] - slope*lo) lo = i;
    if (L[lo] - slope*lo > L[0]) lo = 0;
    return lo;
}

Integer choose_tangent(const Table& L, Integer i, bool root) {
    Integer lo = 0, hi = root ? N : 2*i;
    while (lo < hi) {
        const Integer j = (lo + hi) / 2;
        const Integer q = guess_argmin(L, i, 3*j*j);
        const Integer target = root ? square - i*i - (N-i)*q
                                    : i*(2*N-i-q);
        if (j*N >= target) hi = j;
        else lo = j + 1;
    }
    return lo;
}

// (P24) at endpoint z/N. Express the result in units of N^(-3)
// and round down. product(...).a implements floor(product/N).
Integer root_endpoint(const Table& L, Integer z, Integer slope,
                      Integer cubic, Integer M) {
    return slope*N - cubic + M - 27*N
        + product(L[z] - slope*z - M, z).a;
}

Integer run_pass(Table& L, bool root, Integer& entries) {
    Table next(H+1, 0);
    Integer root_bound = 10*cube;
    Integer mod_sum = 0;
    for (Integer i = 1; i <= H; ++i) {
        const Integer j = choose_tangent(L, i, root);
        const Integer slope = 3*j*j;
        const Integer cubic = 2*j*j*j;

        // The exact minimum is computed here. The table and the
        // intercept M are in units of N^(-3), the slope in N^(-2).
        Integer w = L[0];
        for (Integer q = 1; q <= i; ++q) {
            w = std::min(w, L[q] - slope*q);
        }
        entries += i+1;
        const Integer M = w - 18*N;
        mod_sum = (mod_sum - M) % 1000003;

        if (!root) {
            // (P23). j <= 2*i, so (cubic/i)*N <= 16*i^2*N.
            const Integer penalty = (cubic/i)*N + ((cubic%i)*N + i-1)/i;
            next[i] = std::max<Integer>(0, slope*(2*N-i) + M - penalty);
            require(next[i] <= 8*N*i*i, "subtree estimate exceeds 8*x^2");
        } else if (i > N/4) {
            // Only intervals above 1/4 enter (P24). The other prefixes
            // of the fifth pass are included in the diagnostic sum.
            root_bound = std::min(root_bound, root_endpoint(L, i-1, slope, cubic, M));
            root_bound = std::min(root_bound, root_endpoint(L, i, slope, cubic, M));
        }
    }
    if (!root) L.swap(next);
    std::cout << " -sum(N^3 M_i) mod 1000003 = " << mod_sum << '\n';
    return root_bound;
}

// (P25). A and h are the two parameters in units of N^(-1).
Wide small_root_branches(const Table& L, Integer A, Integer h, Integer r) {
    const Integer slope = 3*A*A;
    Integer u = 10*cube;
    Wide v{10*cube, 0};
    for (Integer i = 0; i <= N/4; ++i) {
        const Integer line = L[i] - slope*i - h*square;
        if (i <= N/8) u = std::min(u, line - 18*N);
        if (i >= N/8) {
            Wide value = product(line, i);
            value.a -= 27*N;
            v = std::min(v, value);
        }
    }
    const Wide zero{0, 0};
    require(u >= 0, "negative small-child margin");
    require((r == 4 && v < zero) || (r == 5 && zero < v),
            "wrong sign of v for the stated comparison");
    std::cout << "(P25) r " << (r == 4 ? "<= 4" : ">= 5")
              << ", N^3 u = " << u << ", v " << (r == 4 ? "<" : ">") << " 0\n";
    return normalize(slope*N - 2*A*A*A + h*square + r*v.a, r*v.b);
}
}  // namespace

int main() {
    std::cout << "N = " << N << '\n';
    Table L(H+1, 0);
    Integer entries = 0;
    for (int pass = 1; pass <= 4; ++pass) {
        std::cout << "(P23) pass " << pass << ',';
        run_pass(L, false, entries);
    }
    std::cout << "(P24) pass 5,";
    const Wide large{run_pass(L, true, entries), 0};
    std::cout << "Prefix entries inspected = " << entries << '\n';
    require(entries == 6250375000LL, "unexpected prefix entry count");

    const Wide few = small_root_branches(L, 79000, -13500, 4);
    const Wide many = small_root_branches(L, 80000, -16774, 5);
    const Wide bound = std::min({large, few, many});
    std::cout << "Three root bounds in units of N^(-4)\n";
    for (Wide value : {large, few, many}) {
        print_numerator(value);
        std::cout << '\n';
    }
    std::cout << "Certified lower bound on J_{3,infinity} = ";
    print_numerator(bound);
    std::cout << "/100000000000000000000\n";
    require(bound.a == 740507510181257LL && bound.b == 0, "unexpected lower endpoint");
    return 0;
}
