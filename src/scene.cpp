// Builds the scenes and intersects rays with them.

#include "scene.h"
#include <stdexcept>

// Adds a box. With inward set, its faces point to the inside, as for a room.
void Scene::box(const Vec& lo, const Vec& hi, int s, bool inward) {
    Vec p[8];
    for (int i = 0; i < 8; i++) p[i] = {i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z};
    const int f[6][4] = {{0, 4, 6, 2}, {1, 3, 7, 5}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 2, 3, 1}, {4, 5, 7, 6}};
    for (auto& q : f)
        if (inward)
            quad(p[q[3]], p[q[2]], p[q[1]], p[q[0]], s);
        else
            quad(p[q[0]], p[q[1]], p[q[2]], p[q[3]], s);
}

// Turns a profile of (x, radius) pairs around the x axis into a mesh with the given number of segments.
void Scene::revolve(const std::vector<std::pair<double, double>>& f, int around, int s, const Vec& o,
                    bool smooth) {
    size_t n = f.size();
    std::vector<std::pair<double, double>> nr(n); // normals in the (x, radius) plane
    for (size_t i = 0; i < n; i++) {
        auto a = f[i ? i - 1 : 0], b = f[std::min(n - 1, i + 1)];
        double dx = b.first - a.first, dr = b.second - a.second, l = std::hypot(dx, dr);
        nr[i] = {-dr / l, dx / l};
    }
    auto point = [&](size_t i, int k) {
        double a = 2 * PI * k / around;
        return o + Vec(f[i].first, f[i].second * std::cos(a), f[i].second * std::sin(a));
    };
    auto normal = [&](size_t i, int k) {
        double a = 2 * PI * k / around;
        return Vec(nr[i].first, nr[i].second * std::cos(a), nr[i].second * std::sin(a));
    };
    for (size_t i = 0; i + 1 < n; i++)
        for (int k = 0; k < around; k++) {
            Vec a = point(i, k), b = point(i + 1, k), c = point(i + 1, k + 1), d = point(i, k + 1),
                na = normal(i, k), nb = normal(i + 1, k), nc = normal(i + 1, k + 1), nd = normal(i, k + 1);
            if (!smooth) na = nb = nc = nd = normalize(na + nb + nc + nd);
            auto add = [&](const Vec& p, const Vec& q, const Vec& r, const Vec& np, const Vec& nq,
                           const Vec& nr2) {
                Vec g = cross(q - p, r - p);
                if (length(g) < 1e-18) return;
                if (dot(g, np + nq + nr2) >= 0)
                    triangle(p, q, r, np, nq, nr2, s);
                else
                    triangle(p, r, q, np, nr2, nq, s);
            };
            add(a, b, c, na, nb, nc);
            add(a, c, d, na, nc, nd);
        }
}

// Builds the acceleration structure. Call it after the last shape was added.
void Scene::build() {
    std::vector<Box> b;
    for (auto& t : tris_) {
        Box x;
        x.add(t.a);
        x.add(t.a + t.e1);
        x.add(t.a + t.e2);
        b.push_back(x);
    }
    for (auto& s : balls_) {
        Box x;
        x.add(s.c - Vec(s.r));
        x.add(s.c + Vec(s.r));
        b.push_back(x);
    }
    bvh_.build(b);
    bounds = {};
    for (auto& x : b) bounds.add(x);
    bounds.add(camera.eye);
    bounds.add(source.position);
    bounds.lo = bounds.lo - Vec(.05);
    bounds.hi = bounds.hi + Vec(.05);
}

// Finds the nearest hit closer than tmax.
bool Scene::intersect(const Ray& r, double tmax, Hit& h) const {
    double t = tmax, bu = 0, bv = 0;
    int64_t best = -1;
    const double eps = 1e-9;
    bvh_.traverse(r, t, [&](uint32_t i) {
        if (i < tris_.size()) {
            const Tri& q = tris_[i];
            Vec p = cross(r.d, q.e2);
            double det = dot(q.e1, p);
            if (det == 0) return;
            double inv = 1 / det;
            Vec s = r.o - q.a;
            double u = dot(s, p) * inv;
            if (u < 0 || u > 1) return;
            Vec c = cross(s, q.e1);
            double v = dot(r.d, c) * inv;
            if (v < 0 || u + v > 1) return;
            double x = dot(q.e2, c) * inv;
            if (x > eps && x < t) {
                t = x;
                best = i;
                bu = u;
                bv = v;
            }
        } else {
            const Ball& s = balls_[i - tris_.size()];
            Vec o = r.o - s.c;
            double b = dot(o, r.d);
            Vec m = o - r.d * b;
            double q = s.r * s.r - dot(m, m);
            if (q < 0) return;
            q = std::sqrt(q);
            double x = -b - q;
            if (x <= eps * 10) x = -b + q;
            if (x > eps * 10 && x < t) {
                t = x;
                best = i;
            }
        }
    });
    if (best < 0) return false;
    h.t = t;
    h.p = r.at(t);
    if (size_t(best) < tris_.size()) {
        const Tri& q = tris_[size_t(best)];
        h.n = normalize(cross(q.e1, q.e2));
        h.ns = normalize(q.na * (1 - bu - bv) + q.nb * bu + q.nc * bv);
        h.surface = q.s;
    } else {
        const Ball& s = balls_[size_t(best) - tris_.size()];
        h.n = h.ns = (h.p - s.c) / s.r;
        h.p = s.c + h.n * s.r;
        h.surface = s.s;
    }
    h.front = dot(h.n, r.d) < 0;
    if (!h.front) {
        h.n = -h.n;
        h.ns = -h.ns;
    }
    if (dot(h.ns, r.d) >= 0) h.ns = h.n;
    return true;
}

// -------------------------------------------------------------------------------------------- scenes
static std::vector<std::pair<double, double>>
spline(const std::vector<std::pair<double, double>>& k,
       int steps) { // centripetal Catmull-Rom through the control points
    std::vector<std::pair<double, double>> out;
    auto at = [&](int i) { return k[size_t(std::clamp(i, 0, int(k.size()) - 1))]; };
    for (int i = 0; i + 1 < int(k.size()); i++)
        for (int s = 0; s < steps; s++) {
            double t = double(s) / steps;
            auto p0 = at(i - 1), p1 = at(i), p2 = at(i + 1), p3 = at(i + 2);
            auto f = [&](double a, double b, double c, double d) {
                return .5 * (2 * b + (c - a) * t + (2 * a - 5 * b + 4 * c - d) * t * t +
                             (3 * b - a - 3 * c + d) * t * t * t);
            };
            out.push_back({f(p0.first, p1.first, p2.first, p3.first),
                           std::max(0.0, f(p0.second, p1.second, p2.second, p3.second))});
        }
    out.push_back(k.back());
    return out;
}

// A nod to the 2011 MIT experiment (Velten et al.): a pulse enters the bottom of a bottle and leaves through
// the neck.
static Scene bottle() {
    Scene s;
    s.media.push_back({1.5046, .0042, 0});                               // 1: glass (BK7)
    s.media.push_back({1.3199, .0031, 5.0, Vec(.996, .998, .999), .55}); // 2: water with a drop of milk
    int table = s.surface({Surface::Diffuse, Vec(.60, .43, .31)}),
        wall = s.surface({Surface::Diffuse, Vec(.20, .31, .42)}),
        outer = s.surface({Surface::Glass, Vec(1), 0, 1}), inner = s.surface({Surface::Glass, Vec(1), 1, 2}),
        cap = s.surface({Surface::Diffuse, Vec(.75, .12, .08)});
    std::vector<std::pair<double, double>> k{
        {0, 0},        {.0006, .012}, {.001, .022},  {.004, .0285}, {.012, .0305}, {.03, .0302},
        {.052, .0275}, {.078, .0272}, {.104, .0302}, {.128, .0305}, {.150, .0262}, {.172, .0185},
        {.192, .0138}, {.212, .0128}, {.226, .0135}, {.230, .0128}, {.2305, .006}, {.2306, 0}};
    std::vector<std::pair<double, double>> in;
    for (auto p : k)
        in.push_back(
            {.003 + p.first * (.224 / .2306), std::max(0.0, p.second - (p.second > .01 ? .0022 : 0))});
    in.back().second = 0;
    in.front().second = 0;
    Vec o(-.115, .0306, 0);
    s.revolve(spline(k, 12), 192, outer, o);
    s.revolve(spline(in, 12), 192, inner, o);
    std::vector<std::pair<double, double>> c{{.2312, 0},     {.2312, .0145}, {.2312, .0152},
                                             {.2445, .0152}, {.2452, .0145}, {.2452, 0}};
    s.revolve(c, 96, cap, o, false);
    s.quad({-1, 0, .6}, {1, 0, .6}, {1, 0, -.35}, {-1, 0, -.35}, table);
    s.quad({-1, 0, -.35}, {1, 0, -.35}, {1, .8, -.35}, {-1, .8, -.35}, wall);
    s.source.position = {-.30, .0306, 0};
    s.source.direction = {1, 0, 0};
    s.source.radius = .005;
    s.source.duration = .004;
    s.source.color = Vec(1, .97, .92);
    s.camera = {{.01, .135, .40}, {.004, .027, 0}, 29};
    s.begin = .54;
    s.end = 1.50;
    s.beamRadius = .0025;
    s.photonRadius = .004;
    s.photons = 60000;
    s.note = "A 13 ps pulse crosses a bottle of cloudy water";
    return s;
}

// White light through dense flint glass. Blue bends more, and blue also travels slower.
static Scene prism() {
    Scene s;
    s.media[0] = {1, 0, .55, Vec(1), .2};
    s.media.push_back({1.7280, .01342, 0}); // haze; SF10 glass
    int floor = s.surface({Surface::Diffuse, Vec(.24, .25, .30)}),
        wall = s.surface({Surface::Diffuse, Vec(.8)}), glass = s.surface({Surface::Glass, Vec(1), 0, 1});
    const double r = .10, h = .06, up = .36;
    Vec p[3];
    for (int i = 0; i < 3; i++) {
        double a = PI / 2 + i * 2 * PI / 3;
        p[i] = {r * std::cos(a), up + r * std::sin(a), 0};
    }
    Vec z(0, 0, h);
    s.triangle(p[0] + z, p[1] + z, p[2] + z, glass);
    s.triangle(p[0] - z, p[2] - z, p[1] - z, glass);
    for (int i = 0; i < 3; i++) {
        Vec a = p[i], b = p[(i + 1) % 3];
        s.quad(a - z, b - z, b + z, a + z, glass);
    }
    s.quad({-1.2, 0, .8}, {1.2, 0, .8}, {1.2, 0, -.5}, {-1.2, 0, -.5}, floor);
    s.quad({.44, 0, -.16}, {.44, 0, .16}, {.44, .34, .16}, {.44, .34, -.16}, wall);
    s.quad({-1.2, 0, -.5}, {1.2, 0, -.5}, {1.2, 1, -.5}, {-1.2, 1, -.5}, floor);
    s.source.direction = normalize(Vec(1, .52, 0));
    s.source.position = Vec(-.045, up + .022, 0) - s.source.direction * .40;
    s.source.radius = .004;
    s.source.duration = .004;
    s.camera = {{-.02, .42, 1.0}, {.045, .245, 0}, 33};
    s.begin = .98;
    s.end = 2.18;
    s.beamRadius = .003;
    s.photonRadius = .006;
    s.photons = 60000;
    s.note = "Colors separate in space and in time";
    return s;
}

// A flash at the focus of a parabolic mirror: the sphere of light comes back as a flat sheet, and a glass
// ball focuses it again.
static Scene focus() {
    Scene s;
    s.media[0] = {1, 0, .35, Vec(1), 0};
    s.media.push_back({1.5046, .0042, 0});
    int floor = s.surface({Surface::Diffuse, Vec(.64, .44, .28)}),
        wall = s.surface({Surface::Diffuse, Vec(.20, .36, .55)}),
        mirror = s.surface({Surface::Mirror, Vec(.94)}), back = s.surface({Surface::Diffuse, Vec(.12)}),
        glass = s.surface({Surface::Glass, Vec(1), 0, 1});
    const double f = .30;
    Vec v(-.75, .32, 0);
    std::vector<std::pair<double, double>> m, rim;
    for (int i = 0; i <= 80; i++) {
        double r = .30 * i / 80;
        m.push_back({r * r / (4 * f), r});
    }
    s.revolve(m, 192, mirror, v);
    for (auto p : m) rim.push_back({p.first - .006, p.second * 1.01});
    s.revolve(rim, 96, back, v);
    s.sphere({.32, .20, .02}, .13, glass);
    s.quad({-1.3, 0, .9}, {1.3, 0, .9}, {1.3, 0, -.6}, {-1.3, 0, -.6}, floor);
    s.quad({-1.3, 0, -.6}, {1.3, 0, -.6}, {1.3, 1.3, -.6}, {-1.3, 1.3, -.6}, wall);
    s.quad({1.0, 0, -.6}, {1.0, 0, .9}, {1.0, 1.3, .9}, {1.0, 1.3, -.6}, wall);
    s.source.kind = Source::Point;
    s.source.position = v + Vec(f, 0, 0);
    s.source.duration = .008;
    s.camera = {{.12, .52, 1.75}, {.05, .30, 0}, 34};
    s.begin = 1.70;
    s.end = 4.10;
    s.beamRadius = .012;
    s.photonRadius = .014;
    s.photons = 120000;
    s.beams = 4000;
    s.note = "A flash, a parabolic mirror and a glass ball";
    return s;
}

std::vector<std::string> sceneNames() { return {"bottle", "prism", "focus"}; }

// Builds one of the scenes from sceneNames(). Throws for any other name.
Scene makeScene(const std::string& n) {
    Scene s = n == "bottle"  ? bottle()
              : n == "prism" ? prism()
              : n == "focus" ? focus()
                             : throw std::runtime_error("Unknown scene " + n);
    s.name = n;
    s.build();
    return s;
}
