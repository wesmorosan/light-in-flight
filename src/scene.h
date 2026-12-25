#pragma once
// Geometry, optical media, surfaces and the pulsed light source.
#include "bvh.h"
#include <string>

// Glass, water or air. The refractive index follows Cauchy's formula n = a + b / lambda^2 (lambda in
// micrometres). Rays bend according to n. A pulse travels at c / groupIndex, which is slower than c / n
// wherever n depends on color.
struct Medium {
    double a = 1, b = 0;
    double sigma = 0;
    Vec albedo{1};
    double g = 0; // extinction per metre, single scattering albedo, anisotropy
    double index(double um) const { return a + b / (um * um); }
    double groupIndex(double um) const { return a + 3 * b / (um * um); } // n - lambda dn/dlambda
};

// What a surface does with light, and the media on both sides of it.
struct Surface {
    enum Kind { Diffuse, Mirror, Glass } kind = Diffuse;
    Vec color{.7};
    int outside = 0, inside = 0;
}; // media are only used by Glass

// Nearest intersection, with the geometric normal n and the shading normal ns.
struct Hit {
    double t = INF;
    Vec p, n, ns;
    int surface = -1;
    bool front = true;
}; // n: geometric, ns: shading, both on the side the ray came from

// The pulsed light source.
struct Source {
    enum Kind { Laser, Point, Spot } kind = Laser;
    Vec position, direction{1, 0, 0};
    double radius = .002, cosAngle = 1;
    double duration = 0;
    Vec color{1};
    double power = 1;
    bool white = true;
};

// Pinhole camera.
struct Camera {
    Vec eye, target;
    double fov = 40; // vertical, degrees
    Ray ray(double u, double v, double aspect) const {
        Vec f = normalize(target - eye), r = normalize(cross(f, {0, 1, 0})), up = cross(r, f);
        double h = std::tan(fov * PI / 360);
        return {eye, normalize(f + r * ((2 * u - 1) * h * aspect) + up * ((1 - 2 * v) * h))};
    }
};

// Shapes, materials, light and camera. Call build() before tracing.
class Scene {
public:
    std::vector<Medium> media{{}};
    std::vector<Surface> surfaces;
    Source source;
    Camera camera;
    int cameraMedium = 0, sourceMedium = 0;
    double begin = 0, end = 1;
    std::string name, note;
    Box bounds;
    double beamRadius = .003, photonRadius = .006;
    int beams = 1000, photons = 60000; // first-pass kernel sizes and light paths per pass

    int surface(const Surface& s) {
        surfaces.push_back(s);
        return int(surfaces.size()) - 1;
    }
    void triangle(const Vec& a, const Vec& b, const Vec& c, int s) {
        Vec n = normalize(cross(b - a, c - a));
        triangle(a, b, c, n, n, n, s);
    }
    void triangle(const Vec& a, const Vec& b, const Vec& c, const Vec& na, const Vec& nb, const Vec& nc,
                  int s) {
        tris_.push_back({a, b - a, c - a, na, nb, nc, s});
    }
    void quad(const Vec& a, const Vec& b, const Vec& c, const Vec& d, int s) {
        triangle(a, b, c, s);
        triangle(a, c, d, s);
    }
    void sphere(const Vec& c, double r, int s) { balls_.push_back({c, r, s}); }
    void box(const Vec& lo, const Vec& hi, int s, bool inward = false);
    // Surface of revolution around the x axis. profile: (x, radius); outward normals point away from the
    // axis.
    void revolve(const std::vector<std::pair<double, double>>& profile, int around, int s, const Vec& origin,
                 bool smooth = true);
    void build();
    bool intersect(const Ray& r, double tmax, Hit& h) const;
    bool blocked(const Vec& a, const Vec& b) const {
        Vec d = b - a;
        double l = length(d);
        Hit h;
        return intersect({a, d / l}, l * (1 - 1e-9), h);
    }
    double exit(const Ray& r) const {
        double t = INF;
        for (int i = 0; i < 3; i++)
            if (r.d[i] != 0) t = std::min(t, ((r.d[i] > 0 ? bounds.hi[i] : bounds.lo[i]) - r.o[i]) / r.d[i]);
        return std::max(0.0, t);
    } // haze ends at the bounds of the scene
    size_t triangles() const { return tris_.size(); }

private:
    struct Tri {
        Vec a, e1, e2, na, nb, nc;
        int s;
    };
    struct Ball {
        Vec c;
        double r;
        int s;
    };
    std::vector<Tri> tris_;
    std::vector<Ball> balls_;
    Bvh bvh_;
};

Scene makeScene(const std::string& name);
std::vector<std::string> sceneNames();
