// Checks the renderer against formulas, and against a second renderer that works in a completely different
// way.
#include "reference.h"
#include <chrono>
#include <cstdio>
#include <cstring>

static int failures = 0, checks = 0;
static const char* curves = nullptr; // --csv file: also write the time curve of the sphere test

// Compares a value with its expected value and prints one line.
static void check(const char* what, double value, double expected, double tolerance, const char* unit = "") {
    bool ok = std::abs(value - expected) <= tolerance;
    checks++;
    failures += !ok;
    printf("  %s %-66s %12.6g   expected %12.6g +- %.2g %s\n", ok ? "ok  " : "FAIL", what, value, expected,
           tolerance, unit);
    fflush(stdout);
}
static void title(const char* t) { printf("\n%s\n", t); }

// A scene with a camera and nothing in it.
static Scene emptyScene() {
    Scene s;
    s.camera = {{0, 0, 2}, {0, 0, 0}, 40};
    return s;
}

// ---------------------------------------------------------------- building blocks
static void sampling() {
    title("Sampling and optics");
    Rng rng(3, 9);
    const int n = 400000;
    for (double g : {-.4, 0.0, .55, .9}) {
        double c = 0, sum = 0;
        for (int i = 0; i < n; i++) c += samplePhase({0, 0, 1}, g, rng(), rng()).z / n;
        for (int i = 0; i < 20000; i++) {
            double z = -1 + 2 * (i + .5) / 20000;
            sum += phase(z, g) * 2 * PI * 2 / 20000;
        }
        char t[80];
        snprintf(t, sizeof t, "phase function g = %.2f: mean cosine", g);
        check(t, c, g, .004);
        snprintf(t, sizeof t, "phase function g = %.2f: integral over the sphere", g);
        check(t, sum, 1, .002);
    }
    double ct;
    check("Fresnel at normal incidence, n = 1.5", fresnel(1, 1 / 1.5, ct), .04, 1e-12);
    double brewster = std::cos(std::atan(1.5));
    double F = fresnel(brewster, 1 / 1.5, ct);
    double rs = (brewster / 1.5 - ct) / (brewster / 1.5 + ct);
    check("Fresnel at Brewster's angle: only s-polarised light is left", F, rs * rs / 2, 1e-12);
    check("total internal reflection past the critical angle",
          fresnel(std::cos(std::asin(1 / 1.5) + .01), 1.5, ct), 1, 0);
    Medium m{1.728, .01342, 0};
    double l = .55, h = 1e-5, n0 = m.index(l), dn = (m.index(l + h) - m.index(l - h)) / (2 * h);
    check("group index against n - lambda dn/dlambda", m.groupIndex(l), n0 - l * dn, 1e-6);
    Vec white;
    for (int i = 0; i < 4096; i++) white += sampleWavelength((i + .5) / 4096).rgb / 4096;
    check("all wavelengths together are white (red)", white.x, 1, 1e-3);
    check("all wavelengths together are white (blue)", white.z, 1, 1e-3);
}

// The acceleration structure must agree with testing every triangle.
static void tree() {
    title("Ray tracing");
    Rng rng(5, 1);
    Scene s = emptyScene();
    int id = s.surface({});
    struct T {
        Vec a, b, c;
    };
    std::vector<T> t;
    for (int i = 0; i < 3000; i++) {
        Vec a(rng() * 2 - 1, rng() * 2 - 1, rng() * 2 - 1);
        T q{a, a + Vec(rng() - .5, rng() - .5, rng() - .5) * .2,
            a + Vec(rng() - .5, rng() - .5, rng() - .5) * .2};
        t.push_back(q);
        s.triangle(q.a, q.b, q.c, id);
    }
    s.build();
    int wrong = 0;
    for (int i = 0; i < 4000; i++) {
        Ray r{sphereSample(rng(), rng()) * 3, {}};
        r.d = normalize(Vec(rng() - .5, rng() - .5, rng() - .5) - r.o * .5);
        double best = INF;
        for (auto& q : t) {
            Vec e1 = q.b - q.a, e2 = q.c - q.a, p = cross(r.d, e2);
            double det = dot(e1, p);
            if (det == 0) continue;
            Vec o = r.o - q.a;
            double u = dot(o, p) / det;
            Vec c = cross(o, e1);
            double v = dot(r.d, c) / det, x = dot(e2, c) / det;
            if (u >= 0 && v >= 0 && u + v <= 1 && x > 1e-9 && x < best) best = x;
        }
        Hit h;
        bool hit = s.intersect(r, 1e9, h);
        wrong += hit != (best < INF) || (hit && std::abs(h.t - best) > 1e-9);
    }
    check("4000 rays against 3000 triangles: disagreements with brute force", wrong, 0, 0);
}

// ---------------------------------------------------------------- time of flight
static void slab() {
    title("A laser through a glass plate");
    const double n0 = 1.728, b = .01342, thick = .2, angle = 40 * PI / 180;
    for (double um : {.45, .65}) {
        Scene s = emptyScene();
        s.media.push_back({n0, b, 0});
        int glass = s.surface({Surface::Glass, Vec(1), 0, 1}), wall = s.surface({Surface::Diffuse, Vec(.5)});
        s.box({0, -5, -5}, {thick, 5, 5}, glass);
        s.quad({1, -5, -5}, {1, -5, 5}, {1, 5, 5}, {1, 5, -5}, wall);
        s.source.direction = {std::cos(angle), std::sin(angle), 0};
        s.source.position = Vec(0, 0, 0) - s.source.direction * .5;
        s.source.radius = 0;
        s.build();
        auto light = Tracer(s).shoot(0, 40000, um, Vec(1), 1, 0);
        double n = n0 + b / (um * um), ng = n0 + 3 * b / (um * um), st = std::sin(angle) / n,
               ctt = std::sqrt(1 - st * st), y = thick * st / ctt + (1 - thick) * std::tan(angle),
               time = .5 + thick / ctt * ng + (1 - thick) / std::cos(angle), F, ct;
        F = fresnel(std::cos(angle), 1 / n, ct);
        double first = 0, my = 0, mt = 0, power = 0;
        for (auto& p : light.photons)
            if (std::abs(p.p.x - 1) < 1e-9 && std::abs(p.time - time) < 1e-3) {
                first++;
                my += p.p.y;
                mt += p.time;
                power += p.power.x;
            }
        char t[90];
        snprintf(t, sizeof t, "%.0f nm: where the pulse lands", um * 1000);
        check(t, my / first, y, 1e-9, "m");
        snprintf(t, sizeof t, "%.0f nm: arrival, slowed by the group index", um * 1000);
        check(t, mt / first, time, 1e-9, "m");
        snprintf(t, sizeof t, "%.0f nm: share that goes straight through, (1 - F)^2", um * 1000);
        check(t, power, (1 - F) * (1 - F), .008);
    }
}

// A flash in the focus of a parabola leaves as a flat front, so all of it arrives at the same time.
static void mirror() {
    title("A flash at the focus of a parabolic mirror");
    const Vec focus(0, 0, 0);
    const double f = .30;
    Scene bare;
    bare.source.kind = Source::Spot;
    bare.source.direction = {-1, 0, 0};
    bare.source.cosAngle = std::cos(.35);
    int m = bare.surface({Surface::Mirror, Vec(1)}), w = bare.surface({Surface::Diffuse, Vec(.5)});
    std::vector<std::pair<double, double>> p;
    for (int i = 0; i <= 80; i++) {
        double r = .30 * i / 80;
        p.push_back({r * r / (4 * f), r});
    }
    bare.revolve(p, 192, m, focus - Vec(f, 0, 0));
    bare.quad(focus + Vec(.7, -2, -2), focus + Vec(.7, -2, 2), focus + Vec(.7, 2, 2), focus + Vec(.7, 2, -2),
              w);
    bare.build();
    auto l = Tracer(bare).shoot(0, 60000, .55, Vec(1), 1, 0);
    double a = 0, v = 0, off = 0;
    size_t n = 0;
    for (auto& q : l.photons)
        if (std::abs(q.p.x - focus.x - .7) < 1e-6 && q.time < 1.5) {
            a += q.time;
            n++;
        }
    a /= double(n);
    for (auto& q : l.photons)
        if (std::abs(q.p.x - focus.x - .7) < 1e-6 && q.time < 1.5) {
            v += (q.time - a) * (q.time - a) / double(n);
            off += std::abs(q.d.y) / double(n);
        }
    check("the reflected front is flat: every path is 2f + 0.7 m long", a, 2 * f + .7, 2e-4, "m");
    check("spread of the arrival times", std::sqrt(v), 0, 2e-4, "m");
    check("the reflected light travels straight ahead: mean |dy|", off, 0, 2e-3);
}

// What is absorbed plus what escapes has to equal what was sent.
static void energy() {
    title("Energy");
    for (const char* name : {"bottle", "prism", "focus"}) {
        Scene s = makeScene(name);
        for (auto& m : s.media) m.albedo = Vec(1);
        for (auto& f : s.surfaces) f.color = f.kind == Surface::Diffuse ? Vec(0) : Vec(1);
        auto l = Tracer(s).shoot(0, 60000, .55, Vec(1), 2, 0, 4000);
        char t[90];
        snprintf(t, sizeof t, "%s: absorbed + escaped, against what the source sent", name);
        check(t, (l.absorbed + l.escaped) / mean(s.source.color), 1, .004);
    }
}

// Inside a white sphere the light bounces with chords whose length has the density l / (2 R^2), and each
// generation is dimmer by the albedo.
static void sphere() {
    title("An integrating sphere");
    Scene s = emptyScene();
    const double R = .5, rho = .7;
    int w = s.surface({Surface::Diffuse, Vec(rho)});
    s.sphere({0, 0, 0}, R, w);
    s.source.kind = Source::Point;
    s.source.position = {0, 0, 0};
    s.source.white = false;
    s.camera = {{0, 0, .001}, {0, 0, -1}, 60};
    s.photonRadius = .05;
    s.photons = 60000;
    s.build();
    Settings o;
    o.width = 8;
    o.height = 6;
    o.bins = 200;
    o.passes = 80;
    o.cameraTime = false;
    o.fixedWavelength = .55;
    Film f(o.width, o.height, o.bins, 0, 4);
    Tracer(s).render(f, o);
    std::vector<double> h(200);
    double total = 0;
    for (int y = 0; y < 6; y++)
        for (int x = 0; x < 8; x++)
            for (int b = 0; b < 200; b++) h[size_t(b)] += f.pixel(x, y)[b * 3] / 48.0;
    for (double v : h) total += v;
    const double E = 1 / (4 * PI * R * R), L = E * rho / PI;
    double b0 = 0;
    for (int b = 24; b <= 25; b++) b0 += h[size_t(b)];
    check("first arrival at the wall: direct light only", b0 / L, 1, .02);
    // Every bounce adds one chord. Convolve the chord density with itself and add up the generations.
    std::vector<double> g(4000), k(4000), sum(4000);
    const double dt = 4.0 / 4000;
    auto at = [&](double t) { return size_t(t / dt); };
    g[at(R)] = 1;
    sum = g;
    for (int bounce = 1; bounce < 12; bounce++) {
        std::fill(k.begin(), k.end(), 0.0);
        for (size_t i = 0; i < 4000; i++)
            if (g[i] > 1e-12)
                for (size_t j = 0; j * dt < 2 * R && i + j < 4000; j++) {
                    double x0 = j * dt, x1 = x0 + dt;
                    k[i + j] += g[i] * rho * (x1 * x1 - x0 * x0) / (4 * R * R);
                }
        g = k;
        for (size_t i = 0; i < 4000; i++) sum[i] += g[i];
    }
    if (FILE* c = curves ? fopen(curves, "w") : nullptr) {
        fprintf(c, "metres,measured,theory\n");
        for (int b = 0; b < 200; b++) {
            double e = 0;
            for (int i = 0; i < 20; i++) e += sum[size_t(b * 20 + i)];
            fprintf(c, "%.3f,%.6f,%.6f\n", (b + .5) * .02, h[size_t(b)] / L, e);
        }
        fclose(c);
    }
    double worst = 0, area = 0;
    for (int b = 0; b < 200; b++) {
        double e = 0;
        for (int i = 0; i < 20; i++) e += sum[size_t(b * 20 + i)];
        if (b < 23 || b > 27) worst = std::max(worst, std::abs(h[size_t(b)] / L - e));
        area += e;
    }
    check("time curve against the convolution of chord lengths, largest gap", worst, 0, .004);
    check("total light in the first 4 m of travel", total / L, area, .02 * area);
    Film all(o.width, o.height, 1, 0, 1000);
    o.passes = 40;
    o.maxDepth = 1000;
    o.seed = 4;
    Tracer(s).render(all, o);
    double end = 0;
    for (int i = 0; i < 48; i++) end += all.data[size_t(i) * 3] / 48;
    check("steady state 1 / (1 - albedo)", end / L, 1 / (1 - rho), .05);
}

// ---------------------------------------------------------------- single scattering has a closed form
static void beam() {
    title("A laser beam in fog");
    const double sigma = .8, g = .3;
    Scene s = emptyScene();
    s.media[0] = {1, 0, sigma, Vec(1), g};
    int black = s.surface({Surface::Diffuse, Vec(0)});
    s.box({-3, -3, -3}, {3, 3, 3}, black, true);
    s.source.position = {-1.5, .2, 0};
    s.source.radius = 0;
    s.source.white = false;
    s.camera = {{.3, .1, 1.6}, {0, .2, 0}, 30};
    s.beamRadius = .03;
    s.beams = 1;
    s.photons = 0;
    s.build();
    Settings o;
    o.width = 160;
    o.height = 90;
    o.bins = 400;
    o.passes = 160;
    o.fixedWavelength = .55;
    o.maxDepth = 1;
    o.alpha = 1;
    Film f(o.width, o.height, o.bins, 1, 6);
    Tracer(s).render(f, o);
    const Vec eye = s.camera.eye, forward = normalize(s.camera.target - eye);
    const double tall = 2 * std::tan(15 * PI / 180), aspect = 160.0 / 90,
                 area = tall / o.height * tall * aspect / o.width;
    double worst = 0, late = 0;
    // The plane through the eye and one image column at u meets the beam at this distance from the laser.
    auto meet = [&](double u) {
        Vec n = cross(s.camera.ray(u, .5, aspect).d, s.camera.ray(u, .2, aspect).d);
        return dot(eye - s.source.position, n) / n.x;
    };
    for (int x = 20; x < 140; x += 10) {
        double got = 0, time = 0, want = 0, path = 0;
        for (int y = 0; y < o.height; y++)
            for (int b = 0; b < o.bins; b++) {
                double v = f.pixel(x, y)[b * 3];
                got += v;
                time += v * (f.begin + (b + .5) * f.binWidth());
            }
        time /= got;
        const int n = 200;
        for (int j = 0; j < n; j++) {
            double u = (x + (j + .5) / n) / o.width, along = meet(u),
                   dsdu = std::abs(meet(u + 1e-5) - meet(u - 1e-5)) / 2e-5;
            Vec v = s.source.position + Vec(along, 0, 0) - eye;
            double r = length(v), pixel = area * std::pow(dot(v, forward) / r, 3);
            want += sigma * phase(-v.x / r, g) * std::exp(-sigma * (along + r)) / (r * r) * dsdu / o.width /
                    pixel / n;
            path +=
                (along + r) / n; // intensity scattered towards the eye, spread over the pixel's solid angle
        }
        worst = std::max(worst, std::abs(got / want - 1));
        late = std::max(late, std::abs(time - path));
    }
    check("brightness along the beam, largest relative error", worst, 0, .02);
    check("arrival time along the beam, largest error", late, 0, .002, "m");
}

// Checks the brightness of a wall that is seen through glass.
static void radiance() {
    title("Looking through glass");
    auto wall = [](int mode) {
        Scene s = emptyScene();
        s.media.push_back({1.5, 0, 0});
        int w = s.surface({Surface::Diffuse, Vec(.5)}), g = s.surface({Surface::Glass, Vec(1), 0, 1});
        s.quad({-2, -2, 0}, {2, -2, 0}, {2, 2, 0}, {-2, 2, 0}, w);
        if (mode) s.box({-1, -1, mode == 2 ? -.5 : 1.0}, {1, 1, 1.2}, g);
        s.source.kind = Source::Spot;
        s.source.position = {0, 0, .6};
        s.source.direction = {0, 0, -1};
        s.source.cosAngle = std::cos(.9);
        s.source.white = false;
        s.sourceMedium = mode == 2 ? 1 : 0;
        s.camera = {{0, 0, 2.5}, {0, 0, 0}, 3};
        s.photonRadius = .03;
        s.photons = 60000;
        s.build();
        Settings o;
        o.width = o.height = 16;
        o.bins = 1;
        o.passes = 60;
        o.fixedWavelength = .55;
        o.maxDepth = 1;
        Film f(16, 16, 1, 0, 100);
        Tracer(s).render(f, o);
        double v = 0;
        for (int i = 0; i < 256; i++) v += f.data[size_t(i) * 3] / 256;
        return v;
    };
    double bare = wall(0), plate = wall(1), block = wall(2);
    check("a plate in front of a wall passes (1 - F) / (1 + F)", plate / bare, .96 / 1.04, .01);
    check("a wall seen inside glass is dimmer by (1 - F) / n^2", block / bare, .96 / 2.25, .006);
}

// ---------------------------------------------------------------- the two renderers
static void compare() {
    title("Against the reference path tracer (a foggy room with a ball)");
    Scene s;
    s.media[0] = {1.1, 0, .6, Vec(.9), .35};
    int w = s.surface({Surface::Diffuse, Vec(.75)}), r = s.surface({Surface::Diffuse, Vec(.7, .15, .1)}),
        b = s.surface({Surface::Diffuse, Vec(.6)});
    s.box({-1, 0, -1}, {1, 1.6, 1.4}, w, true);
    s.quad({-.98, 0, -1}, {-.98, 0, 1.4}, {-.98, 1.6, 1.4}, {-.98, 1.6, -1}, r);
    s.sphere({.25, .45, -.2}, .35, b);
    s.source.kind = Source::Point;
    s.source.position = {-.35, 1.2, .2};
    s.source.white = false;
    s.camera = {{0, .8, 1.35}, {0, .7, 0}, 60};
    s.beamRadius = .05;
    s.photonRadius = .06;
    s.photons = 40000;
    s.beams = 9000;
    s.build();
    Settings o;
    o.width = 16;
    o.height = 9;
    o.bins = 60;
    o.passes = 120;
    o.fixedWavelength = .55;
    Film a(16, 9, 60, 0, 12), c(16, 9, 60, 0, 12);
    Tracer(s).render(a, o);
    renderReference(s, c, 16000, 5, true, .55);
    double worst = 0, sum = 0, ref = 0;
    int blocks = 0;
    for (int y = 0; y < 9; y += 3)
        for (int x = 0; x < 16; x += 4) {
            double u = 0, v = 0;
            for (int j = 0; j < 3; j++)
                for (int i = 0; i < 4; i++) {
                    u += mean(a.total(x + i, y + j));
                    v += mean(c.total(x + i, y + j));
                }
            worst = std::max(worst, std::abs(u / v - 1));
            blocks++;
        }
    std::vector<double> ha(60), hc(60);
    for (int y = 0; y < 9; y++)
        for (int x = 0; x < 16; x++)
            for (int k = 0; k < 60; k++) {
                ha[size_t(k)] += a.pixel(x, y)[k * 3 + 1];
                hc[size_t(k)] += c.pixel(x, y)[k * 3 + 1];
            }
    double gap = 0;
    for (int k = 0; k < 60; k++) {
        sum += ha[size_t(k)];
        ref += hc[size_t(k)];
    }
    for (int k = 0; k < 60; k++) gap += std::abs(ha[size_t(k)] - hc[size_t(k)]) / ref;
    check("total light, ratio", sum / ref, 1, .02);
    check("brightness of 12 image blocks, largest relative difference", worst, 0, .05);
    check("time curve of the whole image, area between the curves", gap, 0, .03);
    // nothing may arrive before light could have made the trip
    double early = 0;
    Film one(16, 9, 600, 0, 3);
    o.passes = 10;
    Tracer(s).render(one, o);
    double soonest = length(s.source.position - s.camera.eye) * 1.1 - 2 * .06;
    for (int y = 0; y < 9; y++)
        for (int x = 0; x < 16; x++)
            for (int k = 0; k < 600; k++)
                if ((k + 1) * one.binWidth() < soonest) early += one.pixel(x, y)[k * 3];
    check("light that arrives before the direct route allows", early, 0, 0);
}

int main(int argc, char** argv) {
    struct Test {
        const char* name;
        void (*run)();
    } list[] = {{"sampling", sampling}, {"tree", tree},         {"slab", slab},
                {"mirror", mirror},     {"energy", energy},     {"sphere", sphere},
                {"beam", beam},         {"radiance", radiance}, {"compare", compare}};
    if (argc > 2 && !strcmp(argv[argc - 2], "--csv")) {
        curves = argv[argc - 1];
        argc -= 2;
    }
    auto t0 = std::chrono::steady_clock::now();
    for (auto& t : list) {
        bool on = argc < 2;
        for (int i = 1; i < argc; i++) on |= !strcmp(argv[i], t.name);
        if (on) t.run();
    }
    printf("\n%d checks, %d failed, %.1f s\n", checks, failures,
           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return failures > 0;
}
