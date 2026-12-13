// Direct scalar verifier. Build and run with verify.sh.
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using Int = __uint128_t;
using U64 = std::uint64_t;

constexpr int NX = 2 * 59049;
constexpr int NY = 4 * 390625;
constexpr int A = 10;
constexpr int B = 8;
constexpr int Last = (A + 1) * (B + 1);
constexpr int Cells = 60;
constexpr int Groups = 20;
constexpr int Prefix = 64;
constexpr int RayCount = 95;
constexpr int WeightLimit = 10000;
constexpr int LastStage = 3;
constexpr int PrimeCut = 4999999;
constexpr int SmoothCut = 1999;
constexpr int CofactorCount = 309593;
constexpr U64 Grid = U64(NX) * NY;
constexpr U64 Scale = U64(1) << 44;
constexpr U64 CubicScale = 1000000000000ULL;
constexpr U64 Magic = 70450009;
constexpr Int MaxInt = ~Int(0);

static_assert(Grid == 8ULL * 59049 * 390625);
static_assert(Grid * 7 % 360 == 0);
static_assert(Grid * 41 % 5400 == 0);
static_assert(Grid * 83 % 16200 == 0);
static_assert(Grid * 59 % 16200 == 0);
static_assert(NX % 162 == 0 && NY % 100 == 0);

constexpr std::array<U64, LastStage + 1> Budget{
    Grid * 7 / 360,
    Grid * 41 / 5400,
    Grid * 83 / 16200,
    Grid * 59 / 16200
};

void check(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}

Int add(Int a, Int b) {
    check(b <= MaxInt - a, "unsigned 128-bit addition overflow");
    return a + b;
}

Int mul(Int a, Int b) {
    check(a == 0 || b <= MaxInt / a, "unsigned 128-bit multiplication overflow");
    return a * b;
}

Int subtract(Int a, Int b) {
    check(a >= b, "negative unsigned difference");
    return a - b;
}

Int positive_part(Int a, Int b) {
    return a >= b ? a - b : 0;
}

Int ceil_div(Int a, Int b) {
    check(b != 0, "zero divisor");
    return a / b + (a % b != 0);
}

std::string decimal(Int x) {
    std::string result;
    do {
        result.push_back(static_cast<char>('0' + x % 10));
        x /= 10;
    } while (x != 0);
    std::reverse(result.begin(), result.end());
    return result;
}

Int natural(std::string_view field) {
    check(!field.empty(), "empty integer");
    Int result = 0;
    for (char c : field) {
        check(c >= '0' && c <= '9', "invalid unsigned integer");
        result = add(mul(result, 10), static_cast<unsigned>(c - '0'));
    }
    return result;
}

std::string token(std::istream& in) {
    std::string result;
    check(bool(in >> result), "missing input field");
    return result;
}

Int number(std::istream& in) {
    return natural(token(in));
}

int bounded(std::istream& in, int minimum, int maximum) {
    const Int x = number(in);
    check(x >= Int(minimum) && x <= Int(maximum), "integer field out of range");
    return static_cast<int>(x);
}

void end_fields(std::istream& in) {
    std::string extra;
    check(!(in >> extra) && in.eof() && !in.bad(), "unexpected trailing input");
}

struct Fraction {
    Int num = 0;
    Int den = 1;
};

// Continued-fraction comparison avoids an overflowing cross product.
bool less(Fraction a, Fraction b) {
    bool reverse = false;
    for (;;) {
        const Int aq = a.num / a.den;
        const Int bq = b.num / b.den;
        if (aq != bq) return reverse ? aq > bq : aq < bq;
        const Int ar = a.num % a.den;
        const Int br = b.num % b.den;
        if (ar == 0 || br == 0) return reverse ? ar > br : ar < br;
        a = {a.den, ar};
        b = {b.den, br};
        reverse = !reverse;
    }
}

Fraction parse_fraction(const std::string& field) {
    const auto slash = field.find('/');
    check(slash != std::string::npos, "missing ratio slash");
    const std::string_view s(field);
    const Fraction result{natural(s.substr(0, slash)), natural(s.substr(slash + 1))};
    check(result.num < result.den, "reported ratio must be strictly below one");
    return result;
}

template<class T, std::size_t N>
T largest(const std::array<T, N>& a) {
    return *std::max_element(a.begin(), a.end());
}

using Layers = std::array<Int, Last + 3>;
using Payoff = std::array<U64, Last + 1>;
using Weights = std::array<int, Groups>;

struct Bend {
    int layer;
    U64 value;
};

struct Ray {
    Int amplitude = 0;
    std::vector<Bend> bends;
};

Payoff ray_payoff(const Ray& ray) {
    Payoff result{};
    for (const Bend& bend : ray.bends) {
        for (int z = bend.layer; z <= Last; ++z) {
            result[z] += bend.value * (z - bend.layer + 1);
        }
    }
    return result;
}

Int power(unsigned base, int exponent) {
    Int result = 1;
    for (int i = 0; i < exponent; ++i) result = mul(result, base);
    return result;
}

Int cube(Int x) {
    return mul(mul(x, x), x);
}

// The finite rectangle charges cubic secants between clipped and full loads.
// The two terminal rectangles use geometric third moments.
std::array<Int, 4> cubic_depth_constants() {
    std::array<Int, 4> result{};
    for (int a = 3; a <= 30; ++a) {
        for (int b = 1; b <= 22; ++b) {
            const int ca = std::min(a, A);
            const int cb = std::min(b, B);
            const int high = (a + 1) * (b + 1);
            const int clipped = (ca + 1) * (cb + 1);
            if (high == clipped) continue;

            const Int den = mul(mul(power(3, a + 1), power(5, b + 1)), high - clipped);
            const Int shell = mul(8 * Int(Grid), cube(high) - cube(clipped));
            const std::array<int, 3> missing{
                a - ca, b - cb, (a - 2) * b - (ca - 2) * cb
            };
            for (int j = 0; j < 3; ++j) {
                result[j] = add(result[j], ceil_div(mul(shell, missing[j]), den));
            }
        }
    }
    for (const auto& p : {std::pair<int, int>{31, 1}, {3, 23}}) {
        const Int mass_den = mul(power(3, p.first), power(5, p.second));
        result[3] = add(result[3], ceil_div(
            mul(Grid, cube(Int(p.first + 2) * (p.second + 2))), mass_den));
    }
    return result;
}

struct Prime {
    int p;
    int n, d;  // Clipping threshold n/d.

    int hinge() const { return int((U64(n)*(p - 1) + d - 1)/d); }
};

Prime finite_prime(int p) {
    constexpr int small_primes[]{
        11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
        67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131
    };
    constexpr int thresholds[]{
        3, 3, 4, 6, 6, 8, 8, 12, 12, 12, 16, 16, 18, 18,
        24, 24, 24, 24, 24, 32, 32, 32, 32, 36, 36, 36, 48, 48
    };
    static_assert(std::size(small_primes) == std::size(thresholds));
    if (p <= 131) {
        const auto it = std::lower_bound(std::begin(small_primes), std::end(small_primes), p);
        check(it != std::end(small_primes) && *it == p, "bad small-prime schedule");
        return {p, thresholds[it - std::begin(small_primes)], p - 1};
    }
    if (p <= 300) return {p, 35, 100};
    if (p <= 1000) return {p, 38, 100};
    if (p <= 30000) return {p, 40, 100};
    if (p <= 100000) return {p, 36, 100};
    if (p <= 300007) return {p, 25, 100};
    return {p, 18, 100};
}

Int propagate_cubic(Int coefficient, Prime prime) {
    const Int q = prime.p - 1;
    // The geometric third-moment increment is (7q² + 12q + 6)/q³.
    const Int increment = mul(prime.d, 7*q*q + 12*q + 6);
    return add(coefficient, ceil_div(mul(coefficient, increment),
                                     mul(prime.d - prime.n, cube(q))));
}

struct PrimeBounds {
    std::vector<Prime> finite;
    Int future;

    PrimeBounds() {
        constexpr int SieveCut = 10000000;
        std::vector<bool> composite(SieveCut + 1);
        for (int p = 2; p <= SieveCut / p; ++p) {
            if (composite[p]) continue;
            for (int multiple = p*p; multiple <= SieveCut; multiple += p) {
                composite[multiple] = true;
            }
        }

        int count = 0;
        for (int p = 2; p <= SieveCut; ++p) {
            if (composite[p]) continue;
            ++count;
            if (p >= 11 && p <= PrimeCut) finite.push_back(finite_prime(p));
        }
        check(!finite.empty() && finite.back().p == PrimeCut, "bad finite-prime cutoff");

        // With b = pi(SieveCut) - 1 the integer test gives log(b) > 13.
        // Dusart then gives p_n - 1 >= 14n + 2 beyond the sieve, so the
        // propagation factors are at most 1 + 1/n. The telescoping
        // product and geometric third-moment bound give this seed.
        check(count==664579,"prime count through sieve cutoff");
        const Int b = count - 1;
        check(power(11, 13) < b * power(4, 13), "bad Dusart seed cutoff");
        constexpr Int source = 32 * Int(Scale) * CubicScale;
        future = ceil_div(source, 27*b*b*169*14);
        for (int p = SieveCut; p > PrimeCut; --p) {
            if (composite[p]) continue;
            future = add(propagate_cubic(future, {p, 1, 2}),
                         ceil_div(source, 27 * cube(p - 1)));
        }
        for (auto it = finite.rbegin(); it != finite.rend(); ++it) {
            future = propagate_cubic(future, *it);
        }
    }
};

template<class Value>
struct DiagonalBand {
    Value lo = 0, hi = 0;
};

using Band = DiagonalBand<Int>;

// Evaluate the finite-prime Bellman recurrence with outward rounding in
// units of 1/Scale. Beyond the last clipping hinge each suffix is affine.
class Diagonal {
    static constexpr int Dense = 2048;
    static constexpr int MeshEnd = 900001;
    static constexpr int Terms = 14;

    template<class Value>
    static Value difference(Value a, Value b) {
        return a >= b ? a - b : 0;
    }

    static Int quotient(Int numerator, U64 denominator, bool up) {
        if (numerator <= std::numeric_limits<U64>::max()) {
            const U64 value = static_cast<U64>(numerator);
            const U64 result = value / denominator;
            return result + (up && value != result * denominator);
        }
        const Int result = numerator / denominator;
        return result + (up && numerator != result * denominator);
    }

    // Enclose a rational weight once at scale 2^64. Each use then rounds
    // the product outwards with integer multiplication and shifts.
    struct Weight {
        U64 lo = 0, hi = 0;

        Weight() = default;
        Weight(U64 n, Int d) {
            check(n < d, "diagonal weight out of range");
            const Int scaled = Int(n) << 64;
            lo = static_cast<U64>(scaled / d);
            hi = lo + (scaled != Int(lo)*d);
        }

        template<class Value>
        Value apply(Value value, bool up) const {
            const U64 weight = up ? hi : lo;
            const Int product = Int(static_cast<U64>(value))*weight;
            Value result = static_cast<U64>(product >> 64) +
                           (up && static_cast<U64>(product) != 0);
            if constexpr (sizeof(Value) > sizeof(U64)) result += (value >> 64)*weight;
            return result;
        }
    };

    struct Affine {
        Band slope, offset;
        int hinge = 0;

        template<class Value>
        DiagonalBand<Value> at(int z) const {
            return {difference(Value(slope.lo)*Value(z), Value(offset.hi)),
                    difference(Value(slope.hi)*Value(z), Value(offset.lo))};
        }

        Affine prepend(Prime prime) const {
            const Int q = prime.p - 1;
            const Int c = prime.d - prime.n;
            return {
                {slope.lo + (slope.lo + Scale)*prime.d/(c*q),
                 slope.hi + ceil_div((slope.hi + Scale)*prime.d, c*q)},
                {offset.lo + Int(Scale)*prime.n/c,
                 offset.hi + ceil_div(Int(Scale)*prime.n, c)},
                std::max(hinge, int(U64(prime.n)*(prime.p - 1)/prime.d))
            };
        }
    };

    struct Location {
        int index;
        Weight fraction;
    };

    std::vector<int> nodes;
    Affine first_affine;
    std::vector<Band> first;
    struct Suffix {
        Affine affine;
        std::vector<Band> row;
    };
    std::vector<Suffix> pricing_suffixes;

    Location locate(int z) const {
        if (z <= Dense) return {z, {}};
        if (z > nodes.back()) return {-1, {}};
        const auto right = std::lower_bound(nodes.begin() + Dense, nodes.end(), z);
        const int hi = static_cast<int>(right - nodes.begin());
        if (*right == z) return {hi, {}};
        return {hi - 1, Weight(z - nodes[hi - 1], nodes[hi] - nodes[hi - 1])};
    }

    template<class Value>
    DiagonalBand<Value> sample(const Affine& affine, const std::vector<Band>& row,
                               int z, Location loc) const {
        if (z > affine.hinge) return affine.at<Value>(z);
        const auto read = [&](int index) {
            return DiagonalBand<Value>{Value(row[index].lo), Value(row[index].hi)};
        };
        const auto left = read(loc.index);
        if (loc.fraction.hi == 0) return left;
        const int right = loc.index + 1;
        const auto next = nodes[right] > affine.hinge ? affine.at<Value>(nodes[right]) : read(right);
        // Monotonicity gives the left lower bound. Convexity gives the
        // interpolated upper bound.
        if (next.hi >= left.hi) {
            return {left.lo, left.hi + loc.fraction.apply(next.hi - left.hi, true)};
        }
        return {left.lo, left.hi - loc.fraction.apply(left.hi - next.hi, false)};
    }

    struct Step {
        U64 q, n, d, c, threshold;
        Weight stay_weight, capped_extra;
        std::array<Weight, Terms + 1> weights{}, tails{}, excess{};
        int terms = 2;

        explicit Step(Prime p)
            : q(p.p - 1), n(p.n), d(p.d), c(d - n), threshold(q*n),
              stay_weight(1, p.p), capped_extra(n, c) {
            U64 power = p.p;
            for (;; ++terms) {
                check(terms <= Terms, "diagonal jump exponent out of range");
                tails[terms] = Weight(1, power);
                excess[terms] = Weight(1, Int(q)*power);
                if (power >= 10000000000000ULL) break;
                power *= p.p;
                weights[terms] = Weight(q, power);
            }
        }

        template<class Value>
        Value below(Value delta, U64 z, U64 load, bool up) const {
            // Compare the capped and uncapped branches before rounding.
            // Their crossing is delta = Scale*c/d.
            if (Int(delta)*d <= Int(Scale)*c) {
                return delta + Value(quotient(Int(delta)*z, q - z, up));
            }
            const U64 den = (q - z)*d;
            const Int penalty = Int(Scale)*(threshold - load);
            return difference(delta + capped_extra.apply(delta, up),
                              Value(quotient(penalty, den, !up)));
        }

        template<class Value>
        DiagonalBand<Value> at(U64 z, DiagonalBand<Value> stay, DiagonalBand<Value> jump) const {
            // Write the continuation as stay + multiplier*(jump - stay/p).
            // Monotonicity of the exact suffix makes the increment nonnegative.
            const Value lo = difference(jump.lo, stay_weight.apply(stay.lo, true));
            const Value hi = difference(jump.hi, stay_weight.apply(stay.hi, false));
            const U64 load = z*d;
            if (load < threshold) {
                return {stay.lo + below(lo, z, load, false),
                        stay.hi + below(hi, z, load, true)};
            }
            const Int cost = Int(Scale)*(load - threshold);
            return {stay.lo + lo + capped_extra.apply(lo, false) + Value(quotient(cost, c*q, false)),
                    stay.hi + hi + capped_extra.apply(hi, true) + Value(quotient(cost, c*q, true))};
        }
    };

    template<class Value>
    DiagonalBand<Value> jump(const Step& step, const Affine& affine,
                             const std::vector<Band>& row, int z,
                             const std::array<Location, Terms + 1>& locations) const {
        DiagonalBand<Value> result;
        int j = 2;
        for (; j < step.terms && j*z <= affine.hinge; ++j) {
            const auto value = sample<Value>(affine, row, j*z, locations[j]);
            result.lo += step.weights[j].apply(value.lo, false);
            result.hi += step.weights[j].apply(value.hi, true);
        }
        const auto end = sample<Value>(affine, row, j*z, locations[j]);
        result.lo += step.tails[j].apply(end.lo, false);
        // The geometric tail has conditional mean j + 1/q. Its upper
        // bound uses the affine envelope, dropping the offset below the hinge.
        const bool past_hinge = j*z > affine.hinge;
        if (past_hinge) result.lo += step.excess[j].apply(Value(affine.slope.lo)*Value(z), false);
        const Value head = past_hinge ? end.hi : Value(affine.slope.hi)*Value(j*z);
        result.hi += step.tails[j].apply(head, true) +
                     step.excess[j].apply(Value(affine.slope.hi)*Value(z), true);
        return result;
    }

    void verify_clipping_guard(const Step& step, const Affine& affine,
                               const std::vector<Band>& row, Prime prime) const {
        const int h = prime.hinge();
        std::array<Location, Terms + 1> locations{};
        for (int j = 2; j <= step.terms; ++j) locations[j] = locate(j*h);
        const Band stay = sample<Int>(affine, row, h, locate(h));
        const Band continuation = jump<Int>(step, affine, row, h, locations);
        const Int upper = positive_part(continuation.hi, step.stay_weight.apply(stay.lo, false));
        if (upper*step.d >= Int(Scale)*step.c) {
            throw std::runtime_error("clipping guard B_p(H_p) < 1/c_p failed at p=" +
                                     std::to_string(prime.p));
        }
    }

public:
    explicit Diagonal(const std::vector<Prime>& primes, bool verify_prices = false) {
        if (verify_prices) {
            const auto end = std::upper_bound(primes.begin(), primes.end(), SmoothCut,
                [](int p, Prime prime) { return p < prime.p; });
            pricing_suffixes.resize(end - primes.begin());
        }
        for (int z = 0; z <= Dense; ++z) nodes.push_back(z);
        while (nodes.back() < MeshEnd) {
            const int z = nodes.back();
            nodes.push_back(std::min(MeshEnd, z + std::max(1, z/512)));
        }
        std::vector<std::array<Location, Terms + 1>> locations(nodes.size());
        for (std::size_t k = 1; k < nodes.size(); ++k) {
            for (int j = 2; j <= Terms; ++j) locations[k][j] = locate(j*nodes[k]);
        }

        Affine affine;
        std::vector<Band> later(nodes.size()), current(nodes.size());
        for (auto it = primes.rbegin(); it != primes.rend(); ++it) {
            const Step step(*it);
            if (verify_prices) {
                verify_clipping_guard(step, affine, later, *it);
                if (it->p <= SmoothCut) {
                    pricing_suffixes[primes.rend() - it - 1] = {affine, later};
                }
            }
            const Affine next = affine.prepend(*it);
            check(next.hinge <= MeshEnd, "diagonal hinge outside mesh");
            // With z <= MeshEnd * Terms this leaves room for the rational
            // weights and the affine calculations within 128 bits.
            check(next.slope.hi < (Int(1) << 48), "diagonal slope overflow");
            const int end = static_cast<int>(std::upper_bound(
                nodes.begin(), nodes.end(), next.hinge) - nodes.begin());
            // This covers the largest sampled affine value and leaves
            // room for the continuation and the immediate charge.
            const bool narrow = next.slope.hi*MeshEnd*step.terms < (Int(1) << 62) &&
                                next.offset.hi <= std::numeric_limits<U64>::max();
            // Convexity and the final affine slope give D(z) <= slope*z.
            // Keeping that enclosure also bounds every future mesh read.
            for (int k = 1; k < end; ++k) {
                const int z = nodes[k];
                if (narrow) {
                    const auto value = step.at(z, sample<U64>(affine, later, z, {k, {}}),
                                               jump<U64>(step, affine, later, z, locations[k]));
                    current[k] = {value.lo, std::min(value.hi, U64(next.slope.hi)*z)};
                } else {
                    current[k] = step.at(z, sample<Int>(affine, later, z, {k, {}}),
                                         jump<Int>(step, affine, later, z, locations[k]));
                    current[k].hi = std::min(current[k].hi, next.slope.hi*z);
                }
            }
            std::swap(later, current);
            affine = next;
        }
        first_affine = affine;
        first = std::move(later);
    }

    Band at(int z) const { return sample<Int>(first_affine, first, z, locate(z)); }
    Int slope_upper() const { return first_affine.slope.hi; }
    Band suffix_at(std::size_t index, int z) const {
        const auto& [affine, row] = pricing_suffixes.at(index);
        return sample<Int>(affine, row, z, locate(z));
    }
    std::size_t pricing_prime_count() const { return pricing_suffixes.size(); }

    Band terminal_jump(std::size_t index, Prime prime, int z, int exponent) const {
        const auto& [affine, row] = pricing_suffixes[index];
        const Step step(prime);
        const auto load = [&](int j) {
            // Columns with exponent >= e have one extra entry per filled column.
            return j*z + std::max(0, j - exponent);
        };
        Band sum{};
        int j = 2;
        for (; j < step.terms; ++j) {
            if (j >= exponent && load(j) > affine.hinge) break;
            const Band value = sample<Int>(affine, row, load(j), locate(load(j)));
            sum.lo += step.weights[j].apply(value.lo, false);
            sum.hi += step.weights[j].apply(value.hi, true);
        }
        check(j >= exponent, "terminal jump tail starts before the filled columns");
        const int t = load(j);
        const Band end = sample<Int>(affine, row, t, locate(t));
        // The tail load grows by z+1 per exponent, and the conditional
        // excess exponent has mean 1/(p-1).
        const bool affine_tail = t > affine.hinge;
        sum.lo += step.tails[j].apply(end.lo, false);
        if (affine_tail) sum.lo += step.excess[j].apply(affine.slope.lo*(z + 1), false);
        sum.hi += step.tails[j].apply(affine_tail ? end.hi : affine.slope.hi*t, true) +
                  step.excess[j].apply(affine.slope.hi*(z + 1), true);
        const Band stay = sample<Int>(affine, row, z, locate(z));
        return {positive_part(sum.lo, step.stay_weight.apply(stay.hi, true)),
                positive_part(sum.hi, step.stay_weight.apply(stay.lo, false))};
    }
};

std::array<Int, 4> finite_depth_constants(const Diagonal& diagonal) {
    std::array<Int, 4> result{};
    for (int a = 3; a <= 30; ++a) {
        for (int b = 1; b <= 22; ++b) {
            const int ca = std::min(a, A), cb = std::min(b, B);
            const int high = (a + 1)*(b + 1), clipped = (ca + 1)*(cb + 1);
            if (high == clipped) continue;

            const Int den = mul(mul(power(3, a + 1), power(5, b + 1)), high - clipped);
            const Int shell = mul(8 * Int(Grid),
                                  positive_part(diagonal.at(high).hi, diagonal.at(clipped).lo));
            const std::array<int, 3> missing{
                a - ca, b - cb, (a - 2)*b - (ca - 2)*cb
            };
            for (int j = 0; j < 3; ++j) {
                result[j] = add(result[j], ceil_div(mul(shell, missing[j]), den));
            }
        }
    }
    // The terminal strips use first moments and the global linear majorant.
    for (const auto& [a, b] : {std::pair<int, int>{31, 1}, {3, 23}}) {
        const Int den = mul(power(3, a), power(5, b));
        const Int moment = Int(Grid)*(a + 2)*(b + 2);
        result[3] = add(result[3], ceil_div(mul(moment, diagonal.slope_upper()), den));
    }
    return result;
}

struct Table {
    Layers lower{}, upper{}, full{}, priced{}, mixed{};
    std::array<Int, 4> depth{}, cubic_depth{};
    std::vector<Ray> rays;
    Int future = 0;
    explicit Table(const char* path) {
        std::ifstream file(path, std::ios::binary);
        check(bool(file), "cannot open ray table");
        const std::string bytes((std::istreambuf_iterator<char>(file)),
                                std::istreambuf_iterator<char>());
        check(!file.bad(), "ray table read error");
        std::istringstream in(bytes);
        for (U64 expected : {U64(Magic), U64(PrimeCut), U64(SmoothCut), U64(CofactorCount), U64(Last)}) {
            check(number(in) == expected, "ray table header mismatch");
        }
        rays.resize(bounded(in, RayCount, RayCount));
        for (U64 expected : {U64(Prefix), Scale, Grid, CubicScale}) {
            check(number(in) == expected, "ray table header mismatch");
        }

        lower[1] = number(in);
        upper[1] = number(in);
        future = number(in);
        check(lower[1] <= upper[1] && upper[1] < Scale, "bad base interval");
        // The p=11 jump from load one reaches load four with positive
        // probability, and p=13 charges a positive amount at load four.
        check(upper[1] != 0, "zero upper bound for the positive diagonal base");
        check(future != 0 && future < (Int(1) << 70), "bad future coefficient");

        for (int s = 2; s <= Last; ++s) {
            check(number(in) == Int(s), "bad layer index");
            lower[s] = number(in);
            upper[s] = number(in);
            full[s] = number(in);
            priced[s] = number(in);
            mixed[s] = number(in);
            check(lower[s] <= upper[s] && upper[s] < (Int(1) << 55),
                  "bad diagonal interval");

            const int middle = s == 2 ? 1 : 2;
            check(full[s] == positive_part(upper[s] + upper[s - 2], middle * lower[s - 1]),
                  "incorrect upper curvature");
            check(mixed[s] <= priced[s] && priced[s] <= full[s],
                  "negative residual or insufficient priced curvature");

            // The upper endpoints witness feasibility of the convex profile
            // inside the diagonal intervals and above the priced curvatures.
            const Int interval_lower =
                positive_part(lower[s] + lower[s - 2], middle * upper[s - 1]);
            check(upper[s] + upper[s - 2] >=
                      middle * upper[s - 1] + std::max(priced[s], interval_lower),
                  "diagonal bands lack the required convex witness");
        }

        for (int j = 0; j < 4; ++j) {
            depth[j] = number(in);
            cubic_depth[j] = number(in);
            check(depth[j] != 0 && depth[j] < (Int(1) << 100), "bad depth coefficient");
        }
        check(cubic_depth == cubic_depth_constants(), "bad cubic depth coefficients");

        Layers debits{};
        for (int id = 0; id < int(rays.size()); ++id) {
            check(number(in) == Int(id), "bad ray index");
            Ray& ray = rays[id];
            ray.amplitude = number(in);
            check(ray.amplitude != 0 && ray.amplitude < (Int(1) << 56), "bad ray amplitude");
            const int support = bounded(in, 2, Last - 1);
            int previous = 1;
            for (int j = 0; j < support; ++j) {
                const int s = bounded(in, previous + 1, Last);
                const U64 value = bounded(in, 1, 4096);
                const Int debit = number(in);
                check(debit == mul(ray.amplitude, value), "incorrect ray debit");
                debits[s] = add(debits[s], debit);
                check(debits[s] <= mixed[s], "ray ledger overdraw");
                ray.bends.push_back({s, value});
                previous = s;
            }

        }
        check(debits == mixed, "ray ledger does not close");

        check(number(in) == Magic, "bad ray table trailer");
        end_fields(in);
    }

    void verify_constants(const PrimeBounds& primes, const Diagonal& diagonal) const {
        check(future >= primes.future, "future-prime coefficient below recomputed upper bound");

        std::array<Band, Last + 1> bounds{};
        for (int s = 1; s <= Last; ++s) {
            bounds[s] = diagonal.at(s);
            if (lower[s] > bounds[s].lo || upper[s] < bounds[s].hi) {
                throw std::runtime_error(s == 1 ? "base interval misses recomputed diagonal" :
                    "interval misses recomputed diagonal at layer " + std::to_string(s));
            }
            // The aggregate lower bound on curvature comes from the
            // independently replayed cofactor prices. Differencing these
            // diagonal intervals alone can give a weaker lower bound.
        }

        const auto required = finite_depth_constants(diagonal);
        for (std::size_t j = 0; j < depth.size(); ++j) {
            if (depth[j] < required[j]) {
                throw std::runtime_error("finite-depth coefficient " + std::to_string(j) +
                                         " below recomputed upper bound");
            }
        }
    }
};

using PriceBand = DiagonalBand<U64>;
constexpr int PriceExtraBits = 8;
constexpr U64 PriceScale = Scale << PriceExtraBits;

PriceBand sum_prices(PriceBand a, PriceBand b) {
    return {a.lo + b.lo, a.hi + b.hi};
}

// Keep eight extra bits in the prices and round the rational weights outwards
// at 2^56. The ledger debit still uses the ray table's 2^44 units.
struct PriceWeight {
    static constexpr int Bits = 56;
    static constexpr U64 One = U64(1) << Bits;
    U64 lo = 0, hi = 0;

    PriceWeight() = default;
    PriceWeight(Int n, Int d) {
        const Int numerator = n << Bits;
        lo = static_cast<U64>(numerator / d);
        hi = lo + (numerator != Int(lo)*d);
    }

    PriceBand apply(PriceBand value) const {
        return {static_cast<U64>((Int(value.lo)*lo) >> Bits),
                static_cast<U64>((Int(value.hi)*hi + One - 1) >> Bits)};
    }
};

U64 cofactor_limit(int p) {
    if (p <= 47) return 100000000000ULL;
    if (p <= 97) return 1000000000;
    if (p <= 151) return 100000000;
    if (p <= 251) return 20000000;
    if (p <= 503) return 4000000;
    if (p <= 1103) return 350000;
    return 160000;
}

class CofactorPrices {
    static constexpr int Terms = 16;
    // The product of the nine smallest allowed primes exceeds 10^11.
    // At most eight positive stages, each with kappa <= 5/3, keep
    // the scaled prices and all rounded geometric sums within U64.
    static constexpr int Depth = 8;

    struct Kernel {
        Prime prime;
        PriceWeight capped;
        std::array<PriceWeight, Terms> mass{}, tail{};
        std::vector<std::pair<PriceWeight, PriceWeight>> zero;
        std::vector<std::vector<PriceWeight>> positive;

        Kernel(Prime p, int last_hinge) : prime(p), capped(p.d, p.d - p.n),
                                        zero(last_hinge) {
            const U64 q = p.p - 1;
            Int power = 1;
            for (int j = 0; j < Terms; ++j) {
                tail[j] = PriceWeight(1, power);
                mass[j] = PriceWeight(q, power*p.p);
                // Once the denominator exceeds q*2^56, every subsequent
                // weight has the same enclosure [0, 1]/2^56.
                if (power <= Int(q)*PriceWeight::One) power *= p.p;
            }
            for (int z = 1; z < last_hinge; ++z) {
                const bool clipped = U64(z + 1)*p.d >= q*p.n;
                const U64 num = clipped ? p.d : q;
                const U64 den = U64(p.p)*(clipped ? p.d - p.n : q - (z + 1));
                zero[z] = {PriceWeight(den - num, den), PriceWeight(num, den)};
            }
            for (U64 pe = p.p; pe <= cofactor_limit(p.p); pe *= p.p) {
                auto& weights = positive.emplace_back(p.hinge(), capped);
                for (int z = 1; z < p.hinge(); ++z) weights[z] = kappa(U64(z)*pe + 1, q*pe);
            }
        }

        PriceWeight kappa(U64 num, U64 den) const {
            if (num*prime.d >= den*prime.n) return capped;
            return PriceWeight(den, den - num);
        }

        PriceWeight kappa_at(int exponent, int z) const {
            return z >= prime.hinge() ? capped : positive[exponent - 1][z];
        }

        PriceBand average(const PriceBand* suffix, int h, int t, int step) const {
            PriceBand result{};
            for (int j = 0; j < Terms - 1; ++j, t += step) {
                if (t >= h) return sum_prices(result, tail[j].apply(suffix[h]));
                result = sum_prices(result, mass[j].apply(suffix[t]));
            }
            // Filled increments are nondecreasing and constant at the hinge.
            return sum_prices(result, tail.back().apply({suffix[std::min(t, h)].lo, suffix[h].hi}));
        }
    };

    const Diagonal& diagonal;
    int stride = 0;
    std::vector<Kernel> kernels;
    std::array<std::vector<PriceBand>, Depth> rows;

    PriceBand* row(int depth, std::size_t i) {
        return rows[depth].data() + i*stride;
    }

    PriceBand terminal(std::size_t index, U64 pe, int e, int z) const {
        const Kernel& k = kernels[index];
        const Prime p = k.prime;
        const U64 q = p.p - 1, den = q*pe;
        const U64 before = U64(z)*pe + 1, after = before + q;
        const U64 step = q*p.d, threshold = den*p.n, load = before*p.d;
        const U64 distance = threshold > load ? threshold - load : 0;
        const U64 below = std::min(distance, step);
        // The clipped linear charge uses the part of the step above the
        // threshold. The change in kappa uses the part below the threshold.
        const PriceBand charge = k.capped.apply(
            PriceWeight(step - below, step).apply({PriceScale, PriceScale}));
        if (below == 0) return charge;

        const Band b = diagonal.terminal_jump(index, p, z, e);
        check(b.lo <= b.hi && b.hi <= Scale, "terminal price jump out of range");
        const PriceBand jump{U64(b.lo) << PriceExtraBits, U64(b.hi) << PriceExtraBits};
        const PriceBand delta = PriceWeight(below, step).apply(
            k.kappa(before, den).apply(k.kappa(after, den).apply(jump)));
        return sum_prices(charge, delta);
    }

    template<class Verify>
    void visit(std::size_t i, int depth, int h, U64 suffix_m, U64 limit, Verify& verify) {
        check(depth < Depth, "cofactor factor count exceeds bound");
        const Kernel& k = kernels[i];
        const U64 p = k.prime.p;
        int e = 1;
        for (U64 pe = p; pe <= limit/suffix_m; pe *= p, ++e) {
            PriceBand* out = row(depth, i);
            if (depth == 0) {
                out[h] = k.capped.apply({PriceScale, PriceScale});
                for (int z = 1; z < h; ++z) out[z] = terminal(i, pe, e, z);
            } else {
                const PriceBand* in = row(depth - 1, i + 1);
                out[h] = k.capped.apply(in[h]);
                for (int z = 1; z < h; ++z) {
                    // The factor p^-e cancels in the price scaled by m.
                    const int t = (e + 1)*z;
                    out[z] = k.kappa_at(e, z).apply(k.average(in, h, t, z + 1));
                }
            }
            for (std::size_t j = i; j > 0; --j) {
                const Kernel& skip = kernels[j - 1];
                const PriceBand* in = row(depth, j);
                out = row(depth, j - 1);
                out[h] = in[h];
                for (int z = 1; z < h; ++z) {
                    const auto& [stay, enter] = skip.zero[z];
                    out[z] = sum_prices(stay.apply(in[z]),
                                        enter.apply(skip.average(in, h, 2*z + 1, z + 1)));
                }
            }
            const U64 m = suffix_m*pe;
            verify(m, out, h);
            for (std::size_t j = 0; j < i && U64(kernels[j].prime.p) <= limit/m; ++j) {
                visit(j, depth + 1, h, m, limit, verify);
            }
        }
    }

public:
    CofactorPrices(const std::vector<Prime>& primes, const Diagonal& suffix_diagonal)
        : diagonal(suffix_diagonal) {
        const std::size_t count = diagonal.pricing_prime_count();
        for (std::size_t i = 0; i < count; ++i) stride = std::max(stride, primes[i].hinge() + 1);
        kernels.reserve(count);
        for (std::size_t i = 0; i < count; ++i) kernels.emplace_back(primes[i], stride);
        for (auto& level : rows) level.resize(count*stride);
    }

    template<class Verify>
    void run(Verify verify) {
        int h = 0;
        for (std::size_t i = 0; i < kernels.size(); ++i) {
            const Prime p = kernels[i].prime;
            h = std::max(h, p.hinge());
            visit(i, 0, h, 1, cofactor_limit(p.p), verify);
        }
    }
};

void verify_per_cofactor_ledger(const std::filesystem::path& path, const Table& table,
                                const PrimeBounds& primes, const Diagonal& diagonal) {
    std::ifstream in(path);
    check(bool(in), "cannot open cofactor ledger");
    check(token(in) == "COFACTOR_LEDGER_V5" && number(in) == CofactorCount,
          "bad cofactor ledger header");

    // Every cofactor has one or more triples, or a single (m, 0, 0)
    // row for an empty decomposition. Input order is immaterial.
    using Debit = std::pair<int, U64>;
    std::unordered_map<U64, std::vector<Debit>> ledger;
    ledger.reserve(CofactorCount);
    for (std::string field; in >> field;) {
        const Int m = natural(field);
        check(m >= 11 && m <= cofactor_limit(11), "ledger cofactor out of range");
        const int id = bounded(in, 0, int(table.rays.size()) - 1);
        const Int amount = number(in);
        check(amount <= table.rays[id].amplitude, "ledger amplitude out of range");
        auto [it, fresh] = ledger.try_emplace(static_cast<U64>(m));
        auto& debits = it->second;
        check(ledger.size() <= CofactorCount, "too many ledger cofactors");
        if (amount == 0) {
            check(fresh && id == 0, "bad empty cofactor row");
        } else {
            check(fresh || !debits.empty(), "debit on an empty cofactor row");
            check(std::none_of(debits.begin(), debits.end(),
                               [id](Debit debit) { return debit.first == id; }),
                  "duplicate cofactor ray");
            debits.emplace_back(id, static_cast<U64>(amount));
        }
    }
    check(in.eof() && !in.bad() && ledger.size() == CofactorCount,
          "incomplete or unreadable cofactor ledger");

    std::vector<Int> amplitudes(table.rays.size());
    Layers mixed{}, available_total{};
    int verified = 0;
    CofactorPrices(primes.finite, diagonal).run([&](U64 m, const PriceBand* prices, int hinge) {
        const auto it = ledger.find(m);
        if (it == ledger.end()) {
            throw std::runtime_error("missing ledger cofactor m=" + std::to_string(m));
        }
        Layers debits{};
        for (const auto& [id, amount] : it->second) {
            amplitudes[id] += amount;
            for (const Bend& bend : table.rays[id].bends) {
                debits[bend.layer] += Int(amount)*bend.value;
            }
        }
        U64 previous_upper = 0;  // U_m(0)
        for (int s = 2; s <= Last; ++s) {
            const PriceBand price = prices[std::min(s - 1, hinge)];
            const Int available = positive_part(price.lo, previous_upper)/(m << PriceExtraBits);
            if (debits[s] > available) {
                throw std::runtime_error("cofactor m=" + std::to_string(m) +
                    " overdraw at layer " + std::to_string(s) + " (debit " +
                    decimal(debits[s]) + ", available " + decimal(available) + ")");
            }
            previous_upper = price.hi;
            available_total[s] += available;
            mixed[s] += debits[s];
        }
        ledger.erase(it);
        ++verified;
    });
    check(verified == CofactorCount && ledger.empty(), "wrong cofactor ledger coverage");
    for (int id = 0; id < int(table.rays.size()); ++id) {
        check(amplitudes[id] == table.rays[id].amplitude, "cofactor ledger ray amplitude mismatch");
    }
    check(mixed == table.mixed, "cofactor ledger mixed-layer mismatch");
    // The true nonnegative cofactor curvatures sum to the diagonal
    // curvature. The verified prices bound those summands from below.
    for (int s = 2; s <= Last; ++s) {
        check(table.priced[s] <= available_total[s],
              "aggregate price exceeds verified cofactor curvature");
    }
}

int branch(int u) { return u >= 6 ? 1 : 0; }
int group(int cell) { return 4 * (cell / 12) + cell % 4; }

using Axis = std::array<int, Cells>;
using Geometry = std::array<std::pair<int, int>, Cells>;

template<int MaxDepth>
constexpr std::array<int, MaxDepth + 2> ruler(int scale, int prime) {
    std::array<int, MaxDepth + 2> result{};
    for (int k = 0; k <= MaxDepth; ++k) {
        result[k] = scale;
        scale /= prime;
    }
    return result;
}

constexpr auto X = ruler<A>(NX, 3);
constexpr auto Y = ruler<B>(NY, 5);

Geometry rectangles(const Axis& x, const Axis& y) {
    Geometry g{};
    for (int i = 0; i < Cells; ++i) {
        check(x[i] >= 0 && y[i] >= 0, "negative rectangle extent");
        if (x[i] != 0 && y[i] != 0) g[i] = {x[i], y[i]};
    }

    // Children of the same mod-9 row share weights. A whole-block
    // permutation also preserves the admissible shell target labels.
    for (int row = 0; row < 5; ++row) {
        std::array<std::array<std::pair<int, int>, 4>, 3> blocks{};
        for (int j = 0; j < 3; ++j) {
            std::copy_n(g.begin() + 12 * row + 4 * j, 4, blocks[j].begin());
        }
        std::sort(blocks.begin(), blocks.end());
        for (int j = 0; j < 3; ++j) {
            std::copy(blocks[j].begin(), blocks[j].end(), g.begin() + 12 * row + 4 * j);
        }
    }
    return g;
}

Int live(const Geometry& g, const Weights& w, int tau, int stage) {
    Int gross = 0;
    for (int i = 0; i < Cells; ++i) {
        gross += Int(g[i].first) * g[i].second * std::min(w[group(i)], tau);
    }
    const Int debit = Int(tau) * Budget[stage];
    check(gross > debit, "nonpositive L_tau at a vertex");
    return gross - debit;
}

struct Atom {
    int row;
    int parent;
    int column;
    int branch_column;
    int group;
    Int mass;
};

using ShellGrid = std::array<std::array<std::vector<Atom>, B + 1>, A + 1>;

Int first_layer(const Geometry& geometry, const Weights& w) {
    Int result = 0;
    for (int a = 0; a <= A; ++a) {
        for (int b = 0; b <= B; ++b) {
            if (a == 0 && b == 0) continue;
            std::array<Int, Cells> targets{};
            for (int i = 0; i < Cells; ++i) {
                const auto [x, y] = geometry[i];
                const int u = i / 4;
                const int row = a == 0 ? 0 : a == 1 ? branch(u) : a == 2 ? u / 3 : u;
                const int target = b == 0 ? row : 4 * row + i % 4;
                targets[target] += Int(std::min(x, X[a])) *
                                   std::min(y, Y[b]) * w[group(i)];
            }
            result += largest(targets);
        }
    }
    return result;
}

ShellGrid make_shell_grid(const Geometry& geometry, const Weights& w) {
    ShellGrid result;
    std::array<Int, Cells> partition{};
    for (int a = 3; a <= A; ++a) {
        for (int b = 1; b <= B; ++b) {
            auto& shell = result[a][b];
            for (int i = 0; i < Cells; ++i) {
                const auto [x, y] = geometry[i];
                const int dx = std::min(x, X[a]) - std::min(x, X[a + 1]);
                const int dy = std::min(y, Y[b]) - std::min(y, Y[b + 1]);
                const Int area = Int(dx) * dy;
                partition[i] += area;
                const Int mass = area * w[group(i)];
                if (mass != 0) {
                    const int u = i / 4;
                    const int c = i % 4;
                    shell.push_back({u, u / 3, c, 4 * branch(u) + c, group(i), mass});
                }
            }
        }
    }
    for (int i = 0; i < Cells; ++i) {
        check(partition[i] == Int(geometry[i].first) * geometry[i].second,
              "shell areas do not partition a cell");
    }
    return result;
}

struct WeightedPayoff {
    Atom atom;
    std::array<Int, Last + 1> cost;
};

using LocalShell = std::vector<WeightedPayoff>;

struct FixedLabels {
    int branch;
    int parent;
    int column;
    int strip1 = -1;
    int row3 = -1;
    int column2 = -1;
    int strip2 = -1;
};

int coarse_branch(int cell) { return cell < 8 ? 0 : 1; }

struct MixedChoice {
    Int baseline = 0;
    std::array<Int, Groups> coarse{}, fine{}, together{};

    // The fine pile either shares the coarse target or takes the best
    // fine target in another group.
    std::array<Int, Groups> with_coarse(int fine_branch) const {
        const int begin = fine_branch == 1 ? 8 : 0;
        const int end = fine_branch == 0 ? 8 : Groups;
        int winner = begin;
        Int runner_up = 0;
        for (int k = begin + 1; k < end; ++k) {
            if (fine[k] > fine[winner]) {
                runner_up = fine[winner];
                winner = k;
            } else {
                runner_up = std::max(runner_up, fine[k]);
            }
        }

        std::array<Int, Groups> result{};
        for (int k = 0; k < Groups; ++k) {
            const Int separate = k == winner ? runner_up : fine[winner];
            const Int share = k >= begin && k < end ? together[k] : 0;
            result[k] = baseline + coarse[k] + std::max(separate, share);
        }
        return result;
    }

    Int unlimited() const {
        int winner = 0;
        Int runner_up = 0;
        for (int k = 1; k < Groups; ++k) {
            if (coarse[k] > coarse[winner]) {
                runner_up = coarse[winner];
                winner = k;
            } else {
                runner_up = std::max(runner_up, coarse[k]);
            }
        }
        Int result = 0;
        for (int k = 0; k < Groups; ++k) {
            const Int other = k == winner ? runner_up : coarse[winner];
            result = std::max(result, std::max(coarse[k] + together[k], other + fine[k]));
        }
        return baseline + result;
    }
};

// Compression retains the CRT prefix targets of the fixed labels.
// Convexity puts each free family at one vertex of its allocation simplex.
MixedChoice local(const LocalShell& shell, int a, int b, const FixedLabels& fixed,
                  int row_target, int column_target, int strip_target) {
    MixedChoice result;
    const int row_pile = a - 2 - (fixed.row3 >= 0);
    const int col_pile = b - 1 - (fixed.column2 >= 0);
    const int strip_pile = b - (fixed.strip1 >= 0) - (fixed.strip2 >= 0);
    const int fine_pile = (a - 2) * b;
    for (const WeightedPayoff& entry : shell) {
        const Atom& t = entry.atom;
        const int z = 1 + (coarse_branch(t.group) == fixed.branch) +
                      (t.parent == fixed.parent) + (t.column == fixed.column) +
                      (t.branch_column == fixed.strip1) + (t.row == fixed.row3) +
                      (t.column == fixed.column2) + (t.branch_column == fixed.strip2) +
                      row_pile * (t.row == row_target) +
                      col_pile * (t.column == column_target) +
                      strip_pile * (t.branch_column == strip_target);
        const auto& cost = entry.cost;
        const Int base = cost[z];
        const Int coarse = cost[z + b];
        result.baseline += base;
        result.coarse[t.group] += coarse - base;
        result.fine[t.group] = std::max(result.fine[t.group], cost[z + fine_pile] - base);
        result.together[t.group] = std::max(
            result.together[t.group], cost[z + b + fine_pile] - coarse);
    }
    return result;
}

using RowScores = std::array<Int, 15>;
using GroupScores = std::array<Int, Groups>;
using RowGroupScores = std::array<GroupScores, 15>;
using RowStripScores = std::array<std::array<Int, 8>, 15>;

// One of the n labels has a known target. The shell's grid score is an
// integer, so rounding the resulting rational upper bound down is safe.
Int condition_one(Int forced, Int free, int n) {
    return (forced + Int(n - 1) * free) / n;
}

RowScores condition_row(const LocalShell& shell, int a, int b, const FixedLabels& fixed) {
    RowScores scores{};
    if (shell.empty()) return scores;
    for (int row = 0; row < 15; ++row) {
        scores[row] = local(shell, a, b, fixed, row, 0, 0).unlimited();
    }
    const Int free = largest(scores);
    for (Int& score : scores) score = condition_one(score, free, a - 2);
    return scores;
}

void condition_row_and_coarse(RowGroupScores& sum, const LocalShell& shell, int a,
                              const FixedLabels& fixed) {
    if (shell.empty()) return;
    RowGroupScores forced{};
    GroupScores free{};
    for (int row = 0; row < 15; ++row) {
        forced[row] = local(shell, a, 1, fixed, row, 0, 0).with_coarse(-1);
        for (int k = 0; k < Groups; ++k) free[k] = std::max(free[k], forced[row][k]);
    }
    for (int row = 0; row < 15; ++row) {
        for (int k = 0; k < Groups; ++k) {
            sum[row][k] += condition_one(forced[row][k], free[k], a - 2);
        }
    }
}

void condition_row_and_strip(RowStripScores& sum, const LocalShell& shell,
                             int a, int b, const FixedLabels& fixed) {
    if (shell.empty()) return;
    RowStripScores both{};
    RowScores row_only{};
    std::array<Int, 8> strip_only{};
    for (int row = 0; row < 15; ++row) {
        for (int strip = 0; strip < 8; ++strip) {
            Int best = 0;
            for (int col = 0; col < 4; ++col) {
                best = std::max(best, local(shell, a, b, fixed, row, col, strip).unlimited());
            }
            both[row][strip] = best;
            row_only[row] = std::max(row_only[row], best);
            strip_only[strip] = std::max(strip_only[strip], best);
        }
    }

    const Int free = largest(row_only);
    const int nr = a - 2;
    for (int row = 0; row < 15; ++row) {
        for (int strip = 0; strip < 8; ++strip) {
            const Int weighted = both[row][strip] + Int(b - 1) * row_only[row] +
                Int(nr - 1) * strip_only[strip] + Int((nr - 1) * (b - 1)) * free;
            sum[row][strip] += weighted / (nr * b);
        }
    }
}

Int shell_cap(const ShellGrid& geometry, const Payoff& g) {
    std::array<std::array<LocalShell, B + 1>, A + 1> work;
    for (int a = 3; a <= A; ++a) {
        for (int b = 1; b <= B; ++b) {
            const int top = (a + 1) * (b + 1);
            if (g[top] == 0) continue;
            auto& out = work[a][b];
            out.reserve(geometry[a][b].size());
            for (const Atom& t : geometry[a][b]) {
                out.push_back({t, {}});
                for (int z = 2; z <= top; ++z) out.back().cost[z] = t.mass * g[z];
            }
        }
    }

    // Total shell mass is at most Grid * WeightLimit, each payoff is
    // at most 4096 * 99 * 99, and conditioning uses at most 64 copies
    // of a shell bound. Hot-loop sums and products fit in Int.
    Int best = 0;
    for (int br = 0; br < 2; ++br) {
        for (int row9 = 0; row9 < 5; ++row9) {
            for (int col5 = 0; col5 < 4; ++col5) {
                const FixedLabels global{br, row9, col5};
                RowStripScores remote{};
                for (int a = 3; a <= A; ++a) {
                    for (int b = 2; b <= B; ++b) {
                        if (b >= 3 || a >= 6) {
                            condition_row_and_strip(remote, work[a][b], a, b, global);
                        }
                    }
                }

                for (int strip1 = 0; strip1 < 8; ++strip1) {
                    FixedLabels fixed = global;
                    fixed.strip1 = strip1;
                    RowGroupScores deeper_b1{};
                    for (int a = 5; a <= A; ++a) {
                        condition_row_and_coarse(deeper_b1, work[a][1], a, fixed);
                    }

                    // Retain the (2,1) target across b=1, and retain the
                    // branch of (3,1) across (3,1), (4,1), and (3,2).
                    std::array<RowScores, 2> b1{};
                    for (int row = 0; row < 15; ++row) {
                        const MixedChoice first = local(work[3][1], 3, 1, fixed, row, 0, 0);
                        std::array<GroupScores, 2> b1a4{};
                        if (!work[4][1].empty()) {
                            FixedLabels f4 = fixed;
                            f4.row3 = row;
                            for (int next = 0; next < 15; ++next) {
                                const MixedChoice second = local(work[4][1], 4, 1, f4, next, 0, 0);
                                for (int q = 0; q < 2; ++q) {
                                    const GroupScores conditioned = second.with_coarse(q);
                                    for (int k = 0; k < Groups; ++k) {
                                        b1a4[q][k] = std::max(b1a4[q][k], conditioned[k]);
                                    }
                                }
                            }
                        }
                        for (int q = 0; q < 2; ++q) {
                            const GroupScores b1a3 = first.with_coarse(q);
                            for (int k = 0; k < Groups; ++k) {
                                const Int either = std::max(b1a4[0][k], b1a4[1][k]);
                                const Int score = b1a3[k] + deeper_b1[row][k] +
                                                  condition_one(b1a4[q][k], either, 2);
                                b1[q][row] = std::max(b1[q][row], score);
                            }
                        }
                    }

                    if (work[3][2].empty() && work[4][2].empty() && work[5][2].empty()) {
                        for (int row = 0; row < 15; ++row) {
                            best = std::max(best, remote[row][strip1] +
                                std::max(b1[0][row], b1[1][row]));
                        }
                        continue;
                    }

                    for (int col2 = 0; col2 < 4; ++col2) {
                        for (int strip2 = 0; strip2 < 8; ++strip2) {
                            FixedLabels f2 = fixed;
                            f2.column2 = col2;
                            f2.strip2 = strip2;
                            const RowScores a4 = condition_row(work[4][2], 4, 2, f2);
                            const RowScores a5 = condition_row(work[5][2], 5, 2, f2);
                            for (int row = 0; row < 15; ++row) {
                                const MixedChoice score = local(work[3][2], 3, 2, f2, row, 0, 0);
                                const std::array<Int, 2> restricted{
                                    largest(score.with_coarse(0)), largest(score.with_coarse(1))
                                };
                                const Int common = remote[row][strip1] + a4[row] + a5[row];
                                const Int free = largest(restricted);
                                for (int q = 0; q < 2; ++q) {
                                    best = std::max(best, common + b1[q][row] +
                                        condition_one(restricted[q], free, 2));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return best;
}

// A column summary records the baseline and the best placements of the
// coarse and fine piles, individually and together. Disjoint summaries
// combine by putting both piles on one side or one on each side. Thus the
// v5 target search can share each column/parent evaluation across choices.
namespace batched_cap {

constexpr int Lanes = 4;
constexpr int Labels = 8;
constexpr int ShellRows = 15;
constexpr int FixedCount = 2 * 5 * 4;

struct Packet {
    std::array<U64, Lanes> lane{};

    static Packet broadcast(U64 value) {
        Packet result;
        result.lane.fill(value);
        return result;
    }
};

inline Packet operator+(const Packet& a, const Packet& b) {
    Packet result;
    for (int i = 0; i < Lanes; ++i) result.lane[i] = a.lane[i] + b.lane[i];
    return result;
}

inline Packet operator-(const Packet& a, const Packet& b) {
    Packet result;
    for (int i = 0; i < Lanes; ++i) result.lane[i] = a.lane[i] - b.lane[i];
    return result;
}

inline Packet operator*(const Packet& a, const Packet& b) {
    Packet result;
    for (int i = 0; i < Lanes; ++i) result.lane[i] = a.lane[i] * b.lane[i];
    return result;
}

inline Packet& operator+=(Packet& a, const Packet& b) {
    return a = a + b;
}

inline Packet lane_max(const Packet& a, const Packet& b) {
    Packet result;
    for (int i = 0; i < Lanes; ++i) result.lane[i] = std::max(a.lane[i], b.lane[i]);
    return result;
}

constexpr auto Reciprocals = [] {
    std::array<U64, (A - 2) * B + 1> result{};
    for (unsigned d = 2; d < result.size(); ++d) result[d] = U64((Int(1) << 64) / d);
    return result;
}();

inline Packet divide(const Packet& x, unsigned d) {
    if (d == 1) return x;
    Packet result;
    if ((d & (d - 1)) == 0) {
        const unsigned shift = std::countr_zero(d);
        for (int i = 0; i < Lanes; ++i) result.lane[i] = x.lane[i] >> shift;
        return result;
    }
    // A downward reciprocal gives the exact quotient or one less.
    for (int i = 0; i < Lanes; ++i) {
        const U64 q = U64((Int(x.lane[i]) * Reciprocals[d]) >> 64);
        result.lane[i] = q + (x.lane[i] - q * d >= d);
    }
    return result;
}

inline Packet average(const Packet& forced, const Packet& free, unsigned count) {
    const Packet delta = free - forced;
    const Packet q = divide(delta, count);
    Packet result;
    for (int i = 0; i < Lanes; ++i) {
        const U64 remainder = delta.lane[i] - q.lane[i] * count;
        result.lane[i] = free.lane[i] - q.lane[i] - (remainder != 0);
    }
    return result;
}

struct GlobalLabels {
    int br;
    int row;
    int col;
};

struct Shell {
    int a = 0;
    int b = 0;
    std::array<U64, Cells> mass{};
    U64 total = 0;

    int high() const { return (a + 1) * (b + 1); }
};

using ShellSet = std::array<Shell, (A - 2) * B>;

constexpr int shell_index(int a, int b) { return (a - 3) * B + b - 1; }

ShellSet make_shells(const Geometry& geometry, const Weights& w) {
    // All cell areas are within the disjoint nominal CRT cells. Even
    // Cells * Grid * WeightLimit fits in a word for the partition sums.
    static_assert(Int(Cells) * Grid * WeightLimit <= std::numeric_limits<U64>::max());
    ShellSet result{};
    std::array<U64, Cells> partition{};
    for (int a = 3; a <= A; ++a) {
        for (int b = 1; b <= B; ++b) {
            auto& out = result[shell_index(a, b)];
            out.a = a;
            out.b = b;
            for (int i = 0; i < Cells; ++i) {
                const auto [x, y] = geometry[i];
                const int dx = std::min(x, X[a]) - std::min(x, X[a + 1]);
                const int dy = std::min(y, Y[b]) - std::min(y, Y[b + 1]);
                const U64 area = U64(dx) * dy;
                partition[i] += area;
                out.mass[i] = area * w[group(i)];
                out.total += out.mass[i];
            }
        }
    }
    for (int i = 0; i < Cells; ++i) {
        check(partition[i] == U64(geometry[i].first) * geometry[i].second,
              "shell areas do not partition a cell");
    }
    return result;
}

struct Pack {
    std::array<int, Lanes> job{};
    std::array<Packet, Last + 1> payoff{};
    int threshold = Last + 1;

    bool uses(const Shell& shell) const {
        return shell.total && shell.high() >= threshold;
    }
};

struct Rate {
    Packet base, coarse, fine, boosted;
};

inline Rate rates(const Pack& pack, int z, int coarse, int fine) {
    const Packet base = pack.payoff[z];
    const Packet raised = pack.payoff[z + coarse];
    return {base, raised - base, pack.payoff[z + fine] - base,
            pack.payoff[z + coarse + fine] - raised};
}

template<int F>
struct Mix {
    Packet base, coarse;
    std::array<Packet, F> fine{}, both{};
};

template<int F>
inline Mix<F> merge(const Mix<F>& x, const Mix<F>& y) {
    Mix<F> out;
    out.base = x.base + y.base;
    out.coarse = lane_max(x.coarse, y.coarse);
    for (int br = 0; br < F; ++br) {
        out.fine[br] = lane_max(x.fine[br], y.fine[br]);
        out.both[br] = lane_max(lane_max(x.both[br], y.both[br]),
                            lane_max(x.coarse + y.fine[br], y.coarse + x.fine[br]));
    }
    return out;
}

template<int F>
inline Packet value(const Mix<F>& x, const Mix<F>& y, int br = 0) {
    return x.base + y.base +
           lane_max(lane_max(x.both[br], y.both[br]),
                lane_max(x.coarse + y.fine[br], y.coarse + x.fine[br]));
}

template<int F>
inline Mix<F> group_mix(const Rate& plain, const Rate& raised, U64 total,
                       U64 shifted, U64 largest_other, int br) {
    const Packet rest = Packet::broadcast(total - shifted);
    const Packet moved = Packet::broadcast(shifted);
    const Packet other = Packet::broadcast(largest_other);
    Mix<F> out;
    out.base = rest * plain.base + moved * raised.base;
    out.coarse = rest * plain.coarse + moved * raised.coarse;
    out.both.fill(out.coarse);
    const int allowed = F == 1 ? 0 : br;
    out.fine[allowed] = lane_max(other * plain.fine, moved * raised.fine);
    out.both[allowed] += lane_max(other * plain.boosted, moved * raised.boosted);
    return out;
}

template<int F>
using Column = std::array<Mix<F>, ShellRows>;

template<int F>
void build_column(Column<F>& out, const Shell& shell, const Pack& pack,
                 GlobalLabels fixed, int col, int shift0, int shift1) {
    std::array<Mix<F>, 5> plain{};
    const int n = shell.a - 2, m = shell.b;
    for (int p = 0; p < 5; ++p) {
        const int br = int(p >= 2);
        const int z = 1 + (br == fixed.br) + (p == fixed.row) +
                      (col == fixed.col) + (br ? shift1 : shift0);
        const int first = 12 * p + col;
        const U64 a = shell.mass[first], b = shell.mass[first + 4];
        const U64 c = shell.mass[first + 8], total = a + b + c;
        if (!total) {
            for (int j = 0; j < 3; ++j) out[3 * p + j] = Mix<F>{};
            continue;
        }

        const Rate base = rates(pack, z, m, n * m);
        const Rate raised = rates(pack, z + n, m, n * m);
        plain[p] = group_mix<F>(base, raised, total, 0, std::max({a, b, c}), br);
        out[3 * p] = group_mix<F>(base, raised, total, a, std::max(b, c), br);
        out[3 * p + 1] = group_mix<F>(base, raised, total, b, std::max(a, c), br);
        out[3 * p + 2] = group_mix<F>(base, raised, total, c, std::max(a, b), br);
    }

    std::array<Mix<F>, 6> suffix{};
    for (int p = 4; p >= 0; --p) suffix[p] = merge(plain[p], suffix[p + 1]);
    Mix<F> prefix;
    for (int p = 0; p < 5; ++p) {
        const Mix<F> outside = merge(prefix, suffix[p + 1]);
        for (int j = 0; j < 3; ++j)
            out[3 * p + j] = merge(outside, out[3 * p + j]);
        prefix = merge(prefix, plain[p]);
    }
}

// Separate the conditioned remote shells, the three shallow b=2 shells,
// and all b=1 shells. The final maximization shares the same strip, row,
// and fine branch across the three parts, exactly as in shell_cap().
using Deep = std::array<Packet, Labels * ShellRows>;
using B2 = std::array<Packet, Labels * 2 * ShellRows>;
using Coarse = std::array<Packet, Groups>;
using TwoBranches = std::array<Coarse, 2>;
using B1 = std::array<std::array<Packet, ShellRows>, 2>;

void add_remote_shell(Deep& total, const Shell& shell, const Pack& pack, GlobalLabels fixed) {
    if (!pack.uses(shell)) return;

    const int n = shell.a - 2, m = shell.b;
    std::array<std::array<Column<1>, 6>, 4> columns;
    for (int c = 0; c < 4; ++c) {
        for (int selected = 0; selected < 2; ++selected) {
            const int shift = selected * (m - 1);
            build_column(columns[c][3 * selected], shell, pack, fixed, c, shift, shift);
            build_column(columns[c][3 * selected + 1], shell, pack, fixed, c,
                        shift + m, shift);
            build_column(columns[c][3 * selected + 2], shell, pack, fixed, c,
                        shift, shift + m);
        }
    }

    Deep both{};
    std::array<Packet, ShellRows> by_row{};
    std::array<Packet, Labels> by_strip{};
    Packet free;
    for (int r = 0; r < ShellRows; ++r) {
        for (int h = 0; h < 4; ++h) {
            const int c0 = (h + 1) % 4, c1 = (h + 2) % 4, c2 = (h + 3) % 4;
            const auto& a = columns[c0][0][r];
            const auto& b = columns[c1][0][r];
            const auto& c = columns[c2][0][r];
            const auto ab = merge(a, b), ac = merge(a, c), bc = merge(b, c);
            const auto none = merge(ab, c);
            const auto first = merge(bc, columns[c0][3][r]);
            const auto second = merge(ac, columns[c1][3][r]);
            const auto third = merge(ab, columns[c2][3][r]);
            for (int br = 0; br < 2; ++br) {
                const auto& base = columns[h][br + 1][r];
                const auto& selected = columns[h][br + 4][r];
                const Packet best = lane_max(
                    lane_max(value(none, selected), value(first, base)),
                    lane_max(value(second, base), value(third, base)));
                const int label = 4 * br + h;
                both[label * ShellRows + r] = best;
                by_row[r] = lane_max(by_row[r], best);
                by_strip[label] = lane_max(by_strip[label], best);
            }
        }
        free = lane_max(free, by_row[r]);
    }

    const Packet row_weight = Packet::broadcast(m - 1);
    const Packet strip_weight = Packet::broadcast(n - 1);
    const Packet free_term = Packet::broadcast((n - 1) * (m - 1)) * free;
    for (int bc = 0; bc < Labels; ++bc) {
        const Packet common = strip_weight * by_strip[bc] + free_term;
        for (int r = 0; r < ShellRows; ++r) {
            const int i = bc * ShellRows + r;
            total[i] += divide(both[i] + row_weight * by_row[r] + common, n * m);
        }
    }
}

// V5's two fixed strip labels enter these shells with equal coefficients.
// The plan lists unordered pairs and interns identical shifts on each side.
struct B2Plan {
    static constexpr int Pairs = 42;

    std::array<int, 2> used{};
    std::array<std::array<std::array<int, 2>, Pairs>, 2> shifts{};
    // Each entry contains bc15, bc75, and the two column pair indices.
    std::array<std::array<int, 4>, 144> choices{};

    constexpr B2Plan() {
        int seen[2][256]{};
        int entry = 0;
        for (int c25 = 0; c25 < 4; ++c25) {
            for (int lo = 0; lo < Labels; ++lo) {
                for (int hi = lo; hi < Labels; ++hi) {
                    int key[4]{};
                    for (int c = 0; c < 4; ++c) {
                        const int d = int(c25 == c);
                        const int s0 = d + (lo == c) + (hi == c);
                        const int s1 = d + (lo == c + 4) + (hi == c + 4);
                        key[c] = s0 + 4 * s1;
                    }
                    choices[entry][0] = lo;
                    choices[entry][1] = hi;
                    for (int side = 0; side < 2; ++side) {
                        const int a = key[2 * side], b = key[2 * side + 1];
                        int& id = seen[side][16 * a + b];
                        if (!id) {
                            shifts[side][used[side]] = {a, b};
                            id = ++used[side];
                        }
                        choices[entry][side + 2] = id - 1;
                    }
                    ++entry;
                }
            }
        }
    }
};

constexpr B2Plan Plan{};
static_assert(Plan.used[0] == B2Plan::Pairs && Plan.used[1] == B2Plan::Pairs);

template<int F>
using Pairs = std::array<std::array<Column<F>, B2Plan::Pairs>, 2>;

template<int F>
void build_pairs(Pairs<F>& out, const Shell& shell, const Pack& pack, GlobalLabels fixed) {
    for (int side = 0; side < 2; ++side) {
        std::array<std::array<Column<F>, 16>, 2> columns;
        std::array<unsigned, 2> built{};
        for (int id = 0; id < Plan.used[side]; ++id) {
            const auto& key = Plan.shifts[side][id];
            for (int j = 0; j < 2; ++j) {
                const int shift = key[j];
                if (!(built[j] & (1u << shift))) {
                    build_column(columns[j][shift], shell, pack, fixed, 2 * side + j,
                                shift % 4, shift / 4);
                    built[j] |= 1u << shift;
                }
            }
            for (int r = 0; r < ShellRows; ++r)
                out[side][id][r] = merge(columns[0][key[0]][r], columns[1][key[1]][r]);
        }
    }
}

struct B2Scratch {
    Pairs<2> a3;
    Pairs<1> a4, a5;
};

void build_b2_scores(B2& out, const ShellSet& shells, const Pack& pack, GlobalLabels fixed,
             std::unique_ptr<B2Scratch>& scratch) {
    const Shell& a3 = shells[shell_index(3, 2)];
    const Shell& a4 = shells[shell_index(4, 2)];
    const Shell& a5 = shells[shell_index(5, 2)];
    const bool use3 = pack.uses(a3), use4 = pack.uses(a4), use5 = pack.uses(a5);
    if (!use3 && !use4 && !use5) return;
    if (!scratch) scratch = std::make_unique<B2Scratch>();
    if (use3) build_pairs(scratch->a3, a3, pack, fixed);
    if (use4) build_pairs(scratch->a4, a4, pack, fixed);
    if (use5) build_pairs(scratch->a5, a5, pack, fixed);

    for (const auto& choice : Plan.choices) {
        const int lo = choice[0], hi = choice[1], l = choice[2], h = choice[3];
        std::array<Packet, ShellRows> v4{}, v5{};
        Packet free4, free5;
        for (int r = 0; r < ShellRows; ++r) {
            if (use4) {
                v4[r] = value(scratch->a4[0][l][r], scratch->a4[1][h][r]);
                free4 = lane_max(free4, v4[r]);
            }
            if (use5) {
                v5[r] = value(scratch->a5[0][l][r], scratch->a5[1][h][r]);
                free5 = lane_max(free5, v5[r]);
            }
        }
        for (int r = 0; r < ShellRows; ++r) {
            const Packet common = average(v4[r], free4, 2) + average(v5[r], free5, 3);
            Packet br0, br1;
            if (use3) {
                br0 = value(scratch->a3[0][l][r], scratch->a3[1][h][r], 0);
                br1 = value(scratch->a3[0][l][r], scratch->a3[1][h][r], 1);
            }
            const Packet free = lane_max(br0, br1);
            const Packet a = common + average(br0, free, 2);
            const Packet b = common + average(br1, free, 2);
            const int i = 2 * lo * ShellRows + r, j = 2 * hi * ShellRows + r;
            out[i] = lane_max(out[i], a);
            out[i + ShellRows] = lane_max(out[i + ShellRows], b);
            out[j] = lane_max(out[j], a);
            out[j + ShellRows] = lane_max(out[j + ShellRows], b);
        }
    }
}

struct ParentScore {
    Packet base, top;
    std::array<Packet, 4> coarse{}, same{}, outside_column{};
};

using B1Scores = std::array<std::array<ParentScore, 10>, 5>;

// Assigning two row labels in the same parent yields ten shift patterns.
constexpr int RowShift[10][3] = {
    {0, 0, 0},
    {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
    {2, 0, 0}, {0, 2, 0}, {0, 0, 2},
    {0, 1, 1}, {1, 0, 1}, {1, 1, 0}
};

template<bool Pair>
void build_b1_scores(B1Scores& scores, const Shell& shell, const Pack& pack,
                   GlobalLabels fixed, int bc) {
    constexpr int states = Pair ? 10 : 4;
    constexpr int shifts = Pair ? 3 : 2;
    const int n = shell.a - 2;

    for (int p = 0; p < 5; ++p) {
        const int br = int(p >= 2);
        std::array<std::array<Packet, 4>, states> fine{};
        for (int c = 0; c < 4; ++c) {
            const int z = 1 + (br == fixed.br) + (p == fixed.row) +
                          (c == fixed.col) + (4 * br + c == bc);
            std::array<std::array<Rate, shifts>, 3> weighted{};
            for (int j = 0; j < 3; ++j) {
                const U64 mass = shell.mass[12 * p + 4 * j + c];
                if (!mass) continue;
                const Packet w = Packet::broadcast(mass);
                for (int shift = 0; shift < shifts; ++shift) {
                    const Rate a = rates(pack, z + (Pair ? shift : shift * n), 1, n);
                    weighted[j][shift] = {w * a.base, w * a.coarse, w * a.fine,
                                          w * a.boosted};
                }
            }
            for (int state = 0; state < states; ++state) {
                const auto& mask = RowShift[state];
                const auto& a = weighted[0][mask[0]];
                const auto& b = weighted[1][mask[1]];
                const auto& d = weighted[2][mask[2]];
                auto& out = scores[p][state];
                out.base += a.base + b.base + d.base;
                out.coarse[c] = a.coarse + b.coarse + d.coarse;
                out.same[c] = lane_max(lane_max(a.boosted, b.boosted), d.boosted);
                fine[state][c] = lane_max(lane_max(a.fine, b.fine), d.fine);
            }
        }
        for (int state = 0; state < states; ++state) {
            auto& out = scores[p][state];
            const auto& f = fine[state];
            const Packet a = lane_max(f[0], f[1]), b = lane_max(f[2], f[3]);
            out.top = lane_max(a, b);
            out.outside_column = {lane_max(f[1], b), lane_max(f[0], b),
                                 lane_max(f[3], a), lane_max(f[2], a)};
        }
    }
}

template<bool Split>
void evaluate_b1(const B1Scores& scores, int row, int other, Coarse& out0, Coarse& out1) {
    std::array<int, 5> state{};
    const int p = row / 3, j = row % 3;
    state[p] = 1 + j;
    if (other >= 0) {
        const int q = other / 3, k = other % 3;
        if (p != q) state[q] = 1 + k;
        else state[p] = j == k ? 4 + j : 7 + (3 - j - k);
    }

    const auto& a = scores[0][state[0]];
    const auto& b = scores[1][state[1]];
    const auto& c = scores[2][state[2]];
    const auto& d = scores[3][state[3]];
    const auto& e = scores[4][state[4]];
    const std::array<const ParentScore*, 5> parents{&a, &b, &c, &d, &e};
    const Packet base = a.base + b.base + c.base + d.base + e.base;
    const Packet cd = lane_max(c.top, d.top);
    const std::array<Packet, 2> top{lane_max(a.top, b.top), lane_max(cd, e.top)};
    const std::array<Packet, 5> siblings{
        b.top, a.top, lane_max(d.top, e.top), lane_max(c.top, e.top), cd
    };

    for (int parent_id = 0; parent_id < 5; ++parent_id) {
        const auto& group = *parents[parent_id];
        const int own = int(parent_id >= 2);
        const Packet opposite = top[1 - own];
        for (int col = 0; col < 4; ++col) {
            const int k = 4 * parent_id + col;
            const Packet within = lane_max(group.same[col],
                                       lane_max(group.outside_column[col], siblings[parent_id]));
            const Packet coarse = base + group.coarse[col];
            if constexpr (Split) {
                out0[k] = coarse + (own ? opposite : within);
                out1[k] = coarse + (own ? within : opposite);
            } else {
                out0[k] = coarse + lane_max(within, opposite);
            }
        }
    }
}

using B1Outside = std::array<TwoBranches, ShellRows>;
B1 build_b1_bound(const ShellSet& shells, const Pack& pack, GlobalLabels fixed, int bc, B1Outside* outside = nullptr, B1Outside* a4_part = nullptr) {
    std::array<Coarse, ShellRows> deep{};
    for (int a = 5; a <= A; ++a) {
        const Shell& shell = shells[shell_index(a, 1)];
        if (!pack.uses(shell)) continue;
        B1Scores scores{};
        build_b1_scores<false>(scores, shell, pack, fixed, bc);
        std::array<Coarse, ShellRows> forced{};
        Coarse free{};
        for (int r = 0; r < ShellRows; ++r) {
            evaluate_b1<false>(scores, r, -1, forced[r], forced[r]);
            for (int k = 0; k < Groups; ++k)
                free[k] = lane_max(free[k], forced[r][k]);
        }
        for (int r = 0; r < ShellRows; ++r)
            for (int k = 0; k < Groups; ++k)
                deep[r][k] += average(forced[r][k], free[k], a - 2);
    }

    std::array<TwoBranches, ShellRows> a4{};
    const Shell& shell4 = shells[shell_index(4, 1)];
    if (pack.uses(shell4)) {
        B1Scores scores{};
        build_b1_scores<true>(scores, shell4, pack, fixed, bc);
        for (int r = 0; r < ShellRows; ++r) {
            for (int q = r; q < ShellRows; ++q) {
                TwoBranches pair;
                evaluate_b1<true>(scores, r, q, pair[0], pair[1]);
                for (int br = 0; br < 2; ++br) {
                    for (int k = 0; k < Groups; ++k) {
                        a4[r][br][k] = lane_max(a4[r][br][k], pair[br][k]);
                        a4[q][br][k] = lane_max(a4[q][br][k], pair[br][k]);
                    }
                }
            }
        }
    }

    const Shell& shell3 = shells[shell_index(3, 1)];
    const bool use3 = !outside && pack.uses(shell3);
    B1Scores scores3{};
    if (use3) build_b1_scores<false>(scores3, shell3, pack, fixed, bc);
    B1 best{};
    for (int r = 0; r < ShellRows; ++r) {
        TwoBranches a3{};
        if (use3) evaluate_b1<true>(scores3, r, -1, a3[0], a3[1]);
        for (int k = 0; k < Groups; ++k) {
            const Packet free = lane_max(a4[r][0][k], a4[r][1][k]);
            for (int br = 0; br < 2; ++br) {
                const Packet a4_score = average(a4[r][br][k], free, 2);
                if (a4_part) (*a4_part)[r][br][k] = a4_score;
                const Packet base = deep[r][k] + a4_score;
                if (outside) (*outside)[r][br][k] = base;
                const Packet score = base + a3[br][k];
                best[br][r] = lane_max(best[br][r], score);
            }
        }
    }
    return best;
}

// Scalar upper bound. Fix the actual fine target t of (3,1) throughout
// b=1. Given the (3,0) target r, independently pile the a-3 remaining
// subrow labels and a-3 remaining cell labels on each shell.
struct Path {
    Int score, outside;
    int fixed, strip, row, br;
    bool operator<(const Path& b)const{return score<b.score;}
};
inline Int stronger(const ShellSet& shells,const Pack& pack,int lane,
                    std::vector<Path>& paths,Int stock) {
    if(!stock)return 0;
    std::make_heap(paths.begin(),paths.end());
    check(!paths.empty() && paths.front().score==stock,"path maximum");
    Int best=0;
    int budget=48;
    U64 f[Last+1]{};
    for(int z=1;z<=Last;z++)f[z]=pack.payoff[z].lane[lane];
    while(!paths.empty() && paths.front().score>best) {
        if(--budget<0)return paths.front().score;
        auto p=paths.front();
        std::pop_heap(paths.begin(),paths.end());paths.pop_back();
        int id=p.fixed;
        GlobalLabels fixed{id/20,(id/4)%5,id%4};
        B1Outside old{};
        build_b1_bound(shells,pack,fixed,p.strip,&old);
        Int local=0,original=0;
        for(int k=0;k<Groups;++k){
            std::array<int,Cells> z{};
            std::array<U64,Cells> bonus{};
            const auto& s3=shells[shell_index(3,1)];
            U64 shallow=0,peak=0;
            for(int t=0;t<Cells;t++){
                int u=t/4,b=branch(u);
                z[t]=1+(b==fixed.br)+(u/3==fixed.row)+(t%4==fixed.col)
                      +(4*b+t%4==p.strip)+(u==p.row)+(group(t)==k);
                shallow+=s3.mass[t]*f[z[t]];
                if(b==p.br){
                    bonus[t]=s3.mass[t]*(f[z[t]+1]-f[z[t]]);
                    peak=std::max(peak,bonus[t]);
                }
            }
            const Int oldtotal=p.outside+shallow+peak+old[p.row][p.br][k].lane[lane];
            original=std::max(original,oldtotal);
            if(oldtotal<=std::max(best,local))continue;
            for(int a=4;a<=A;a++){
                const auto& s=shells[shell_index(a,1)];
                int n=a-3;
                if(!s.total || !f[s.high()])continue;
                std::array<U64,Cells> optimum{};
                for(int v=0;v<15;v++){
                    U64 base=0,free=0;
                    for(int t=0;t<Cells;t++){
                        int x=z[t]+n*(t/4==v);
                        base+=s.mass[t]*f[x];
                        free=std::max(free,s.mass[t]*(f[x+n]-f[x]));
                    }
                    for(int t=p.br?24:0;t<(p.br?60:24);t++){
                        int x=z[t]+n*(t/4==v);
                        U64 one=s.mass[t]*(f[x+1]-f[x]);
                        U64 both=s.mass[t]*(f[x+1+n]-f[x]);
                        // If free is attained at t itself, convexity gives
                        // one + free <= both. Thus duplicates are safe.
                        optimum[t]=std::max(optimum[t],base+std::max(both,one+free));
                    }
                }
                for(int t=0;t<Cells;t++)bonus[t]+=optimum[t];
            }
            local=std::max(local,std::min(oldtotal,p.outside+shallow+largest(bonus)));
        }
        check(original==p.score,"shallow reconstruction");
        best=std::max(best,local);
    }
    return best;
}

struct LiveLabels {
    unsigned branches = 0;
    unsigned parents = 0;
    unsigned columns = 0;
    unsigned strips = 0;
    unsigned rows = 0;

    explicit LiveLabels(const ShellSet& shells) {
        U64 atoms = 0;
        for (const Shell& shell : shells) {
            for (int i = 0; i < Cells; ++i)
                if (shell.mass[i]) atoms |= U64(1) << i;
        }
        while (atoms != 0) {
            const int i = std::countr_zero(atoms);
            atoms &= atoms - 1;
            const int row = i / 4;
            const int col = i % 4;
            const int br = branch(row);
            branches |= 1U << br;
            parents |= 1U << (row / 3);
            columns |= 1U << col;
            strips |= 1U << (4 * br + col);
            rows |= 1U << row;
        }
    }
};

using Caps = std::vector<Int>;

struct Jobs {
    std::vector<int> knots;
    std::vector<Payoff> payoff;
    int ray_jobs;
    std::vector<Pack> packs;

    static std::vector<Payoff> ray_jobs_for(const Table& table, bool direct) {
        const int count = direct ? int(table.rays.size()) : Prefix;
        std::vector<Payoff> result;
        result.reserve(count);
        for (int j = 0; j < count; ++j) result.push_back(ray_payoff(table.rays[j]));
        return result;
    }

    explicit Jobs(const Table& table, bool direct = false) : Jobs(ray_jobs_for(table, direct)) {}

    explicit Jobs(const std::vector<Payoff>& rays)
        : payoff(Last + rays.size() + 2), ray_jobs(int(rays.size())) {
        for (int s = 2; s <= 30; ++s) knots.push_back(s);
        for (int s : {32, 34, 37, 40, 44, 48, 54, 61, 69, 78, 88, 99, 100}) {
            knots.push_back(s);
        }
        std::vector<std::pair<int, int>> order;
        for (int s : knots) {
            if (s <= 2 || s > Last) continue;
            for (int z = s; z <= Last; ++z) payoff[s][z] = z - s + 1;
            order.emplace_back(s, s);
        }
        for (int j = 0; j < ray_jobs; ++j) {
            const int id = Last + 1 + j;
            payoff[id] = rays[j];
            const int first = std::find_if(payoff[id].begin(), payoff[id].end(),
                                          [](U64 x) { return x != 0; }) - payoff[id].begin();
            if (first <= Last) order.emplace_back(first, id);
        }
        for (int z = 2; z <= Last; ++z) payoff.back()[z] = U64(z) * z * z - 1;
        order.emplace_back(2, int(payoff.size()) - 1);
        std::sort(order.begin(), order.end());
        for (std::size_t i = 0; i < order.size(); ++i) {
            if (i % Lanes == 0) {
                packs.emplace_back();
                packs.back().job.fill(-1);
                packs.back().threshold = order[i].first;
            }
            const auto [first, id] = order[i];
            Pack& pack = packs.back();
            const int lane = i % Lanes;
            pack.job[lane] = id;
            for (int z = first; z <= Last; ++z) pack.payoff[z].lane[lane] = payoff[id][z];
        }
    }
};

bool deep_shell(const Shell& shell) {
    return shell.b >= 3 || (shell.b == 2 && shell.a >= 6);
}

// A local result is bounded by the mass times the payoff at maximum load.
// The remote interpolation multiplies this bound by its denominator.
// Each part fits in a word under these tests. The final sum uses Int.
bool narrow_safe(const ShellSet& shells, const Payoff& payoff) {
    constexpr Int limit = std::numeric_limits<U64>::max();
    std::array<Int, 3> bounds{};
    for (const Shell& shell : shells) {
        const Int bound = Int(shell.total) * payoff[shell.high()];
        const bool remote = deep_shell(shell);
        if (remote && bound * ((shell.a - 2) * shell.b) > limit) return false;
        bounds[remote ? 2 : shell.b - 1] += bound;
    }
    return largest(bounds) <= limit;
}

// Part scores are indexed by the exact weighted mass vectors of their
// input shells. Each cache retains the last CacheWays distinct mass
// vectors for its part (least recently used is evicted); an entry is
// reused only on exact equality of every input shell mass vector.
constexpr int CacheWays = 4;

template<class Scores>
struct Part {
    struct Way {
        std::vector<std::array<U64, Cells>> masses;
        std::vector<Scores> scores;
        std::vector<unsigned char> ready;
        U64 stamp = 0;
        bool valid = false;
    };
    std::vector<int> ids;
    std::array<Way, CacheWays> ways;
    int current = 0;
    U64 clock = 0;

    void prepare(const ShellSet& shells, std::size_t slots) {
        std::vector<std::array<U64, Cells>> key(ids.size());
        for (std::size_t n = 0; n < ids.size(); ++n) key[n] = shells[ids[n]].mass;
        ++clock;
        int victim = 0;
        for (int w = 0; w < CacheWays; ++w) {
            Way& way = ways[w];
            if (way.valid && way.ready.size() == slots && way.masses == key) {
                current = w;
                way.stamp = clock;
                return;
            }
            const Way& v = ways[victim];
            if (v.valid && (!way.valid || way.stamp < v.stamp)) victim = w;
        }
        Way& way = ways[victim];
        way.masses = std::move(key);
        way.scores.resize(slots);
        way.ready.assign(slots, 0);
        way.valid = true;
        way.stamp = clock;
        current = victim;
    }

    template<class Build>
    const Scores& get(std::size_t slot, const Build& build) {
        Way& way = ways[current];
        if (!way.ready[slot]) {
            way.scores[slot] = Scores{};
            build(way.scores[slot]);
            way.ready[slot] = 1;
        }
        return way.scores[slot];
    }
};

using WideScores = std::array<Int, Lanes>;
using StripBounds = std::array<WideScores, Labels>;
using Loss = std::array<std::array<U64, 5>, FixedCount>;

// Reorder whole child rows within their parent exactly as rectangles()
// permits. A successful alignment makes every weighted shell mass
// coordinatewise dominated by the reference.
Geometry align(const Geometry& geometry, const Geometry& reference, const Weights& weights,
               bool& dominated) {
    Geometry aligned{};
    dominated = true;
    for (int p = 0; p < 5; ++p) {
        const int base = 12 * p;
        std::array<int, 3> perm{0, 1, 2};
        int best = -1;
        do {
            int matches = 0;
            bool fits = true;
            for (int j = 0; j < 12; ++j) {
                if (weights[group(base + j)] == 0) continue;
                const auto& g = geometry[base + 4 * perm[j / 4] + j % 4];
                const auto& r = reference[base + j];
                fits &= g.first <= r.first && g.second <= r.second;
                matches += (g.first == r.first) + (g.second == r.second);
            }
            if (fits && matches > best) {
                best = matches;
                for (int j = 0; j < 12; ++j)
                    aligned[base + j] = geometry[base + 4 * perm[j / 4] + j % 4];
            }
        } while (std::next_permutation(perm.begin(), perm.end()));
        if (best < 0) {
            dominated = false;
            return geometry;
        }
    }
    return aligned;
}

Loss guaranteed_loss(const Geometry& geometry, const Geometry& reference, const Weights& w) {
    std::array<U64, Groups> delta{};
    for (int i = 0; i < Cells; ++i) {
        const auto [x, y] = geometry[i];
        const auto [rx, ry] = reference[i];
        if (w[group(i)] != 0)
            delta[group(i)] += (U64(rx) * ry - U64(x) * y) * w[group(i)];
    }
    Loss result{};
    for (int fixed = 0; fixed < FixedCount; ++fixed) {
        for (int k = 0; k < Groups; ++k) {
            const int z = 1 + (coarse_branch(k) == fixed / 20) +
                          (k / 4 == (fixed / 4) % 5) + (k % 4 == fixed % 4);
            result[fixed][z] += delta[k];
        }
    }
    return result;
}

inline bool can_improve(const WideScores& upper, const WideScores& best,
                        const WideScores& loss) {
    for (int lane = 0; lane < Lanes; ++lane)
        if (upper[lane] > best[lane] && upper[lane] - best[lane] > loss[lane]) return true;
    return false;
}

struct Work {
    const Jobs& jobs;
    std::array<Part<Deep>, 3> deep;
    Part<B2> b2;
    Part<B1> b1;
    std::unique_ptr<B2Scratch> scratch;
    std::optional<Geometry> reference;
    Weights reference_weights{};
    std::vector<StripBounds> reference_bounds;
    std::vector<std::array<int, Lanes>> reference_winners;
    std::vector<unsigned char> reference_valid;

    explicit Work(const Jobs& jobs_) : jobs(jobs_) {
        for (int a = 3; a <= A; ++a) {
            for (int b = 1; b <= B; ++b) {
                const int id = shell_index(a, b);
                if (b == 1) b1.ids.push_back(id);
                else if (b == 2 && a <= 5) b2.ids.push_back(id);
                else deep[std::min(a - 3, 2)].ids.push_back(id);
            }
        }

        reference_bounds.resize(jobs.packs.size() * FixedCount);
        reference_winners.resize(jobs.packs.size());
        reference_valid.resize(jobs.packs.size());
    }

    WideScores run_pack(const ShellSet& shells, const LiveLabels& live,
                        std::size_t pack_id, const Pack& pack, bool use_cache,
                        bool record, const Loss* loss) {
        WideScores best{};
        std::array<std::vector<Path>,Lanes> paths;
        auto& winners = reference_winners[pack_id];
        U64 visited = 0;
        // A dead target has zero mass everywhere. Replacing it by a live
        // target only raises loads for the same choices of the other labels.
        for (int i = loss ? -Lanes : 0; i < FixedCount; ++i) {
            const int id = i < 0 ? winners[i + Lanes] : i;
            const U64 bit = U64(1) << id;
            if (visited & bit) continue;
            visited |= bit;
            const GlobalLabels fixed{id / 20, (id / 4) % 5, id % 4};
            if (!(live.branches & (1U << fixed.br)) || !(live.parents & (1U << fixed.row)) ||
                !(live.columns & (1U << fixed.col))) continue;
            const std::size_t slot = pack_id * FixedCount + id;
            auto& bounds = reference_bounds[slot];
            unsigned strips = live.strips;
            WideScores base_loss{};
            if (loss) {
                // All assignments pay the load from the three global
                // labels. After subtracting it, every atom still has
                // nonnegative payoff. Floors commute with the integer
                // baseline, including the conditioned shell averages.
                for (int z = 2; z <= 4; ++z)
                    for (int lane = 0; lane < Lanes; ++lane)
                        base_loss[lane] += Int((*loss)[id][z]) * pack.payoff[z].lane[lane];
                for (int bc = 0; bc < Labels; ++bc)
                    if (!can_improve(bounds[bc], best, base_loss)) strips &= ~(1U << bc);
                if (strips == 0) continue;
            }
            Deep remote{};
            for (auto& part : deep) {
                const auto build = [&](Deep& out) {
                    for (int shell : part.ids) add_remote_shell(out, shells[shell], pack, fixed);
                };
                if (use_cache) {
                    const auto& value = part.get(slot, build);
                    for (std::size_t j = 0; j < remote.size(); ++j) remote[j] += value[j];
                } else {
                    build(remote);
                }
            }
            const auto build_b2 = [&](B2& out) { build_b2_scores(out, shells, pack, fixed, scratch); };
            B2 wide{};
            if (!use_cache) build_b2(wide);
            const B2& shallow = use_cache ? b2.get(slot, build_b2) : wide;
            while (strips != 0) {
                const int bc = std::countr_zero(strips);
                strips &= strips - 1;
                if (loss && !can_improve(bounds[bc], best, base_loss)) continue;
                const auto build_b1 = [&](B1& out) { out = build_b1_bound(shells, pack, fixed, bc); };
                B1 one_off{};
                if (!use_cache) build_b1(one_off);
                const B1& one = use_cache ? b1.get(slot * Labels + bc, build_b1) : one_off;
                WideScores strip_best{};
                for (int r = 0; r < ShellRows; ++r) {
                    if (!(live.rows & (1U << r))) continue;
                    const Packet common = remote[bc * ShellRows + r];
                    const int j = 2 * bc * ShellRows + r;
                    for (int lane = 0; lane < Lanes; ++lane) {
                        const Int q0 = Int(one[0][r].lane[lane]) + shallow[j].lane[lane];
                        const Int q1 = Int(one[1][r].lane[lane]) + shallow[j + ShellRows].lane[lane];
                        for(int br=0;br<2;br++){
                            Int outside=Int(common.lane[lane])+shallow[j+br*ShellRows].lane[lane];
                            Int score=outside+one[br][r].lane[lane];
                            if(score)paths[lane].push_back({score,outside,id,bc,r,br});
                        }
                        strip_best[lane] = std::max(strip_best[lane],
                            common.lane[lane] + std::max(q0, q1));
                    }
                }
                if (record) {
                    bounds[bc] = strip_best;
                    for (int lane = 0; lane < Lanes; ++lane)
                        if (strip_best[lane] > best[lane]) winners[lane] = id;
                }
                for (int lane = 0; lane < Lanes; ++lane)
                    best[lane] = std::max(best[lane], strip_best[lane]);
            }
        }
        for(int l=0;l<Lanes;l++)best[l]=stronger(shells,pack,l,paths[l],best[l]);
        return best;
    }

    Caps evaluate(const Geometry& input, const Weights& weights) {
        const bool record = !reference || reference_weights != weights;
        bool dominated = false;
        const Geometry geometry = record ? input : align(input, *reference, weights, dominated);
        const std::optional<Loss> loss = dominated ?
            std::optional(guaranteed_loss(geometry, *reference, weights)) : std::nullopt;
        const auto shells = make_shells(geometry, weights);
        const LiveLabels live(shells);
        const std::size_t slots = jobs.packs.size() * FixedCount;
        for (auto& part : deep) part.prepare(shells, slots);
        b2.prepare(shells, slots);
        b1.prepare(shells, slots * Labels);

        Caps result(jobs.payoff.size());
        std::optional<ShellGrid> wide;
        for (std::size_t p = 0; p < jobs.packs.size(); ++p) {
            const Pack& original = jobs.packs[p];
            Pack pack = original;
            bool use_cache = true;
            bool any_narrow = false;
            for (int lane = 0; lane < Lanes; ++lane) {
                const int id = pack.job[lane];
                if (id < 0) continue;
                if (narrow_safe(shells, jobs.payoff[id])) {
                    any_narrow = true;
                } else {
                    if (!wide) wide = make_shell_grid(geometry, weights);
                    result[id] = shell_cap(*wide, jobs.payoff[id]);
                    pack.job[lane] = -1;
                    for (Packet& pay : pack.payoff) pay.lane[lane] = 0;
                    use_cache = false;
                }
            }
            if (record) reference_valid[p] = use_cache;
            if (!any_narrow) continue;
            const Loss* prune = nullptr;
            const WideScores best = run_pack(shells, live, p, pack, use_cache, record, prune);
            for (int lane = 0; lane < Lanes; ++lane) {
                if (pack.job[lane] >= 0) result[pack.job[lane]] = best[lane];
            }
        }
        if (record) {
            reference = input;
            reference_weights = weights;
        }
        return result;
    }
};

} // namespace batched_cap

using ChargeWork = batched_cap::Work;

Layers interpolate_caps(const Layers& raw, const std::vector<int>& knots) {
    std::vector<int> hull;
    for (int s : knots) {
        while (hull.size() >= 2) {
            const int a = hull[hull.size() - 2];
            const int b = hull.back();
            const Int chord = add(mul(raw[a], s - b), mul(raw[s], b - a));
            if (mul(raw[b], s - a) < chord) break;
            hull.pop_back();
        }
        hull.push_back(s);
    }

    Layers cap{};
    for (std::size_t j = hull.size() - 1; j > 0; --j) {
        const int a = hull[j - 1];
        const int b = hull[j];
        const Int slope = ceil_div(subtract(raw[a], raw[b]), b - a);
        for (int s = b - 1; s >= a; --s) cap[s] = add(cap[s + 1], slope);
    }
    for (int s : knots) check(cap[s] >= raw[s], "interpolated cap misses a knot");
    for (int s = 2; s <= Last; ++s) {
        check(cap[s] >= cap[s + 1], "increasing cap");
        check(add(cap[s], cap[s + 2]) >= mul(2, cap[s + 1]), "nonconvex cap");
    }
    return cap;
}

Int ray_point(const Ray& ray, const Layers& cap) {
    Int sum = 0;
    for (const Bend& bend : ray.bends) sum = add(sum, mul(bend.value, cap[bend.layer]));
    return sum;
}

std::array<Int, 4> tail_multipliers(const Weights& w) {
    std::array<Int, 15> rows{};
    std::array<Int, 4> cols{};
    std::array<Int, 8> strips{};
    std::array<Int, Groups> blocks{};
    Int total = 0;
    for (int i = 0; i < Cells; ++i) {
        const int u = i / 4;
        const int c = i % 4;
        const int weight = w[group(i)];
        rows[u] += weight;
        cols[c] += weight;
        strips[4 * branch(u) + c] += weight;
        blocks[group(i)] += weight;
        total += weight;
    }
    return {largest(rows), largest(cols) + largest(strips) + largest(blocks),
            Int(largest(w)), total};
}

struct Charge {
    Int positive = 0;
    Int drop = 0;
    Int saving = 0;
    Int tail = 0;

    Fraction ratio(const Table& table, Int mass) const {
        Int plus = positive;
        Int minus = saving;
        if (mass >= drop) {
            plus = add(plus, mul(mass - drop, table.upper[1]));
        } else {
            minus = add(minus, mul(drop - mass, table.lower[1]));
        }
        return {add(subtract(plus, minus), tail), mul(mass, Scale)};
    }
};


Charge charge(const Table& table, const Geometry& geometry, const Weights& w, ChargeWork& work) {
    auto values = work.evaluate(geometry, w);
    const auto& knots = work.jobs.knots;

    Layers raw{};
    raw[2] = first_layer(geometry, w);
    for (int s : knots) {
        if (s > 2 && s <= Last) raw[s] = values[s];
    }

    const Layers cap = interpolate_caps(raw, knots);
    Charge out;
    out.drop = subtract(cap[2], cap[3]);
    for (int s = 2; s <= Last; ++s) {
        const Int curvature = subtract(add(cap[s], cap[s + 2]), mul(2, cap[s + 1]));
        out.positive = add(out.positive, mul(curvature, table.upper[s]));
    }

    for (int j = 0; j < int(table.rays.size()); ++j) {
        const Ray& ray = table.rays[j];
        const Int saving = positive_part(ray_point(ray, cap), values[Last+1+j]);
        out.saving = add(out.saving, mul(ray.amplitude, saving));
    }

    Int weighted_area = 0;
    for (int i = 0; i < Cells; ++i) {
        weighted_area += Int(geometry[i].first) * geometry[i].second * w[group(i)];
    }

    const auto factors = tail_multipliers(w);
    Int finite = 0;
    Int omitted_cubic = 0;
    for (int j = 0; j < 4; ++j) {
        finite = add(finite, mul(factors[j], table.depth[j]));
        omitted_cubic = add(omitted_cubic, mul(factors[j], table.cubic_depth[j]));
    }
    // The unrestricted geometric third moments are 33/4 and 115/32.
    const Int ambient = ceil_div(mul(mul(Grid, factors[2]), 3795), 128);
    const Int geometric = add(add(weighted_area, values.back()), omitted_cubic);
    out.tail = add(finite, ceil_div(mul(table.future, std::min(ambient, geometric)), CubicScale));
    return out;
}

} // namespace

#include <numeric>
// One chart at a time, in the coordinates generated by verify.py.
struct Point { int i,j; Int mass; Geometry g; };
int main(int argc,char** argv) try {
    Table table("rays.dat");
    if(argc==2 && std::string_view(argv[1])=="--ledger"){
        const PrimeBounds primes;
        const Diagonal diagonal(primes.finite,true);
        table.verify_constants(primes,diagonal);
        check(mul(table.upper[1],10000)<mul(76,Scale),"D(1) bound");
        check(mul(table.future,1000000000)<mul(365,mul(Scale,CubicScale)),"future bound");
        verify_per_cofactor_ledger("ledger.dat",table,primes,diagonal);
        check(primes.finite.size()==348509,"prime count");
        std::cout<<"PASS 348509 primes, 309593 cofactors, 95 direct rays"<<std::endl;
        return 0;
    }
    check(argc==1,"unexpected option");
    batched_cap::Jobs full(table,true);
    Table cheap=table;
    cheap.rays.resize(64);
    batched_cap::Jobs fast(cheap,true);
    int id,stage,nx,ny,nv,tau;
    while(std::cin>>id>>stage){
        check(0<=stage && stage<=3,"stage");
        Weights w{};
        for(int& v:w)std::cin>>v;
        std::cin>>tau>>nx>>ny>>nv;
        check(bool(std::cin) && tau>0 && std::find(w.begin(),w.end(),tau)!=w.end(),"threshold");
        for (auto v:w) check(0<=v && v<=WeightLimit,"weight");
        check(nx>0 && nx<=30 && ny>0 && ny<=32 && nv>0 && nv<=nx*ny,"generator count");
        std::vector<Axis> xs(nx),ys(ny);
        for(auto& a:xs)for(auto& x:a)std::cin>>x;
        for(auto& a:ys)for(auto& y:a)std::cin>>y;
        check(bool(std::cin),"case input");
        for(const auto& a:xs)for(int v:a)check(0<=v && v<=NX/27,"width");
        for(const auto& a:ys)for(int v:a)check(0<=v && v<=NY/5,"height");
        std::set<Geometry> seen;
        std::vector<Point> pts;
        for(int i=0;i<nx;i++)for(int j=0;j<ny;j++){
            auto g=rectangles(xs[i],ys[j]);
            if(seen.insert(g).second)pts.push_back({i,j,live(g,w,tau,stage),g});
        }
        check(int(pts.size())==nv,"count");
        std::stable_sort(pts.begin(),pts.end(),[](auto& a,auto& b){return a.mass<b.mass;});
        ChargeWork prefix(fast),direct(full);
        Fraction worst{};
        int used=0,idx=-1;
        auto accept=[&](Fraction r){
            if(r.num>=r.den)return false;
            if(less(worst,r))worst=r;
            return true;
        };
        auto exact=[&](int i){
            const auto& p=pts[i];
            if(accept(charge(cheap,p.g,w,prefix).ratio(table,p.mass)))return;
            ++used;
            auto ch=charge(table,p.g,w,direct);
            if(accept(ch.ratio(table,p.mass)))return;
            worst=ch.ratio(table,p.mass);idx=i;
        };
        auto visit=[&](auto&& self,std::vector<int> ids)->void{
            if(idx!=-1 || ids.empty())return;
            if(ids.size()>2){
                Axis x{},y{};
                for(int i:ids)for(int j=0;j<Cells;j++){
                    x[j]=std::max(x[j],xs[pts[i].i][j]);y[j]=std::max(y[j],ys[pts[i].j][j]);
                }
                auto g=rectangles(x,y);
                auto ch=charge(cheap,g,w,prefix);
                std::erase_if(ids,[&](int i){return accept(ch.ratio(table,pts[i].mass));});
            }
            if(ids.size()<=2){for(int i:ids){exact(i);if(idx!=-1)break;}return;}
            std::set<int> xx,yy;
            for(int i:ids){xx.insert(pts[i].i);yy.insert(pts[i].j);}
            bool byx=xx.size()>=yy.size();
            const auto& keys=byx?xx:yy;
            check(keys.size()>1,"unsplittable");
            int k=*std::next(keys.begin(),keys.size()/2);
            auto mid=std::stable_partition(ids.begin(),ids.end(),[&](int i){return (byx?pts[i].i:pts[i].j)<k;});
            self(self,std::vector<int>(ids.begin(),mid));self(self,std::vector<int>(mid,ids.end()));
        };
        std::vector<int> ids(nv);std::iota(ids.begin(),ids.end(),0);
        visit(visit,ids);
        check(worst.num && worst.den,"empty result");
        std::cout<<id<<' '<<nv<<' '<<decimal(worst.num)<<'/'<<decimal(worst.den)
                 <<' '<<(used ? 95 : 64)<<std::endl;
    }
    check(std::cin.eof(),"invalid input");
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
