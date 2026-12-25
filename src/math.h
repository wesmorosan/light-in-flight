#pragma once
// Vectors, random numbers, sampling and a parallel loop.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <functional>
#include <thread>
#include <vector>

constexpr double PI = 3.14159265358979323846, INF = 1e30, SPEED_OF_LIGHT = 299792458.0; // m/s

// Three doubles, used for points, directions and colors.
struct Vec {
    double x = 0, y = 0, z = 0;
    Vec() = default;
    explicit Vec(double v) : x(v), y(v), z(v) {}
    Vec(double a, double b, double c) : x(a), y(b), z(c) {}
    double operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
    double& operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
    Vec operator-() const { return {-x, -y, -z}; }
    Vec& operator+=(const Vec& b) {
        x += b.x;
        y += b.y;
        z += b.z;
        return *this;
    }
    Vec& operator*=(const Vec& b) {
        x *= b.x;
        y *= b.y;
        z *= b.z;
        return *this;
    }
    Vec& operator*=(double s) {
        x *= s;
        y *= s;
        z *= s;
        return *this;
    }
};
inline Vec operator+(Vec a, const Vec& b) { return a += b; }
inline Vec operator-(const Vec& a, const Vec& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec operator*(Vec a, const Vec& b) { return a *= b; }
inline Vec operator*(Vec a, double s) { return a *= s; }
inline Vec operator*(double s, Vec a) { return a *= s; }
inline Vec operator/(const Vec& a, double s) { return a * (1 / s); }
inline double dot(const Vec& a, const Vec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec cross(const Vec& a, const Vec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double length(const Vec& a) { return std::sqrt(dot(a, a)); }
inline Vec normalize(const Vec& a) { return a / length(a); }
inline double maxOf(const Vec& a) { return std::max({a.x, a.y, a.z}); }
inline double mean(const Vec& a) { return (a.x + a.y + a.z) / 3; }

// Origin and unit direction.
struct Ray {
    Vec o, d;
    Vec at(double t) const { return o + d * t; }
};

// Axis-aligned bounding box.
struct Box {
    Vec lo{INF}, hi{-INF};
    void add(const Vec& p) {
        for (int i = 0; i < 3; i++) {
            lo[i] = std::min(lo[i], p[i]);
            hi[i] = std::max(hi[i], p[i]);
        }
    }
    void add(const Box& b) {
        add(b.lo);
        add(b.hi);
    }
    double area() const {
        Vec d = hi - lo;
        return d.x < 0 ? 0 : 2 * (d.x * d.y + d.y * d.z + d.z * d.x);
    }
    Vec center() const { return (lo + hi) * .5; }
    bool hit(const Vec& o, const Vec& inv, double tmax) const {
        double a = 0, b = tmax;
        for (int i = 0; i < 3; i++) {
            double t0 = (lo[i] - o[i]) * inv[i], t1 = (hi[i] - o[i]) * inv[i];
            if (t0 > t1) std::swap(t0, t1);
            a = std::max(a, t0);
            b = std::min(b, t1);
        }
        return a <= b * (1 + 1e-12);
    }
};

struct Frame { // orthonormal basis around n
    Vec t, b, n;
    explicit Frame(const Vec& normal) : n(normal) {
        double s = n.z >= 0 ? 1 : -1, a = -1 / (s + n.z), c = n.x * n.y * a;
        t = {1 + s * n.x * n.x * a, s * c, -s * n.x};
        b = {c, s + n.y * n.y * a, -n.y};
    }
    Vec world(const Vec& v) const { return t * v.x + b * v.y + n * v.z; }
};

class Rng { // PCG32
public:
    Rng(uint64_t seed, uint64_t stream) : inc_(stream << 1 | 1) {
        next();
        state_ += seed * 0x9E3779B97F4A7C15ull;
        next();
    }
    uint32_t next() {
        uint64_t o = state_;
        state_ = o * 6364136223846793005ull + inc_;
        uint32_t x = uint32_t(((o >> 18) ^ o) >> 27), r = uint32_t(o >> 59);
        return x >> r | x << (-int32_t(r) & 31);
    }
    double operator()() { return (next() + .5) * (1.0 / 4294967296.0); }
    double gauss() { return std::sqrt(-2 * std::log((*this)())) * std::cos(2 * PI * (*this)()); }

private:
    uint64_t state_ = 0, inc_;
};

// Radical inverse of i in the given base: well-spread sample positions.
inline double halton(uint64_t i, int base) {
    double f = 1, r = 0;
    while (i) {
        f /= base;
        r += f * double(i % base);
        i /= base;
    }
    return r;
}

// Uniform numbers to directions: cosine-weighted around +z, and uniform over the sphere.
inline Vec cosineSample(double u, double v) {
    double r = std::sqrt(u), p = 2 * PI * v;
    return {r * std::cos(p), r * std::sin(p), std::sqrt(std::max(0.0, 1 - u))};
}
inline Vec sphereSample(double u, double v) {
    double z = 1 - 2 * u, r = std::sqrt(std::max(0.0, 1 - z * z)), p = 2 * PI * v;
    return {r * std::cos(p), r * std::sin(p), z};
}

// Henyey-Greenstein: c is the cosine between the old and the new direction of travel.
inline double phase(double c, double g) {
    double d = 1 + g * g - 2 * g * c;
    return (1 - g * g) / (4 * PI * d * std::sqrt(d));
}

// Scattering direction from the Henyey-Greenstein phase function with asymmetry g.
inline Vec samplePhase(const Vec& d, double g, double u, double v) {
    double c = std::abs(g) < 1e-3 ? 1 - 2 * u
                                  : (1 + g * g - std::pow((1 - g * g) / (1 - g + 2 * g * u), 2)) / (2 * g),
           s = std::sqrt(std::max(0.0, 1 - c * c)), p = 2 * PI * v;
    return Frame(d).world({s * std::cos(p), s * std::sin(p), c});
}

// Exact dielectric Fresnel reflectance. eta = n(incident side) / n(other side). Returns the transmitted
// cosine too.
inline double fresnel(double ci, double eta, double& ct) {
    double s2 = eta * eta * (1 - ci * ci);
    if (s2 >= 1) {
        ct = 0;
        return 1;
    }
    ct = std::sqrt(1 - s2);
    double rs = (eta * ci - ct) / (eta * ci + ct), rp = (eta * ct - ci) / (eta * ct + ci);
    return (rs * rs + rp * rp) / 2;
}

// Number of worker threads. By default, two are left free for the rest of the system.
inline unsigned& threadCount() {
    static unsigned n =
        std::max(1u, std::thread::hardware_concurrency() > 2 ? std::thread::hardware_concurrency() - 2 : 1u);
    return n;
}
template<class F> void parallel(int64_t n, F&& body, int64_t grain = 1) { // body(index, thread)
    std::atomic<int64_t> next{0};
    std::vector<std::thread> pool;
    unsigned k = unsigned(std::min<int64_t>(threadCount(), (n + grain - 1) / grain));
    auto work = [&](unsigned id) {
        for (;;) {
            int64_t a = next.fetch_add(grain);
            if (a >= n) return;
            for (int64_t i = a; i < std::min(n, a + grain); i++) body(i, id);
        }
    };
    for (unsigned i = 1; i < k; i++) pool.emplace_back(work, i);
    work(0);
    for (auto& t : pool) t.join();
}
