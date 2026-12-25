// The two halves of a pass: shooting light into beams and photons, and gathering them along camera rays.

#include "tracer.h"

// CIE 1931 color matching functions, multi-lobe fit by Wyman, Sloan and Shirley (JCGT 2013), then linear
// sRGB.
static Vec spectralRgb(double um) {
    double l = um * 1000;
    auto g = [&](double m, double a, double b) {
        double t = (l - m) * (l < m ? a : b);
        return std::exp(-.5 * t * t);
    };
    double X = .362 * g(442.0, .0624, .0374) + 1.056 * g(599.8, .0264, .0323) - .065 * g(501.1, .0490, .0382),
           Y = .821 * g(568.8, .0213, .0247) + .286 * g(530.9, .0613, .0322),
           Z = 1.217 * g(437.0, .0845, .0278) + .681 * g(459.0, .0385, .0725);
    return {3.2406 * X - 1.5372 * Y - .4986 * Z, -.9689 * X + 1.8758 * Y + .0415 * Z,
            .0557 * X - .2040 * Y + 1.0570 * Z};
}

// Maps u to 400-700 nm. The colors are scaled so that all wavelengths together give white.
Wavelength sampleWavelength(double u) {
    static const Vec average = [] {
        Vec s;
        const int n = 4000;
        for (int i = 0; i < n; i++) s += spectralRgb(.40 + .30 * (i + .5) / n);
        return s / n;
    }();
    double um = .40 + .30 * u;
    Vec c = spectralRgb(um);
    return {um, {c.x / average.x, c.y / average.y, c.z / average.z}};
}

// Reflects or refracts at a glass surface. "balanced" keeps both branches likely, whatever their share of the
// light.
Bounce glassBounce(const Scene& s, const Hit& h, const Vec& d, double um, double u, bool balanced) {
    const Surface& f = s.surfaces[size_t(h.surface)];
    int from = h.front ? f.outside : f.inside, to = h.front ? f.inside : f.outside;
    double eta = s.media[size_t(from)].index(um) / s.media[size_t(to)].index(um), ci = -dot(d, h.ns), ct;
    double F = fresnel(ci, eta, ct), p = F >= 1 ? 1 : balanced ? .25 + .5 * F : F;
    if (u < p) {
        Vec r = d + h.ns * (2 * ci);
        if (dot(r, h.n) <= 0) r = d - h.n * (2 * dot(d, h.n));
        return {normalize(r), false, F, p, 1, from};
    }
    Vec t = d * eta + h.ns * (eta * ci - ct);
    if (dot(t, h.n) >= 0) t = t - h.n * (dot(t, h.n) + 1e-6);
    return {normalize(t), true, F, 1 - p, eta, to};
}

// ---------------------------------------------------------------------------------------- light pass
Tracer::Light Tracer::shoot(int beams, int photons, double um, const Vec& tint, uint64_t seed, uint64_t pass,
                            int maxDepth) const {
    const int chunk = 256, total = std::max(beams, photons), chunks = (total + chunk - 1) / chunk;
    std::vector<Light> part(static_cast<size_t>(chunks));
    const Source& q = scene_.source;
    Frame frame(normalize(q.direction));
    parallel(chunks, [&](int64_t c, unsigned) {
        Light& out = part[size_t(c)];
        for (int i = int(c) * chunk; i < std::min(total, int(c + 1) * chunk); i++) {
            Rng rng(seed * 0x9E3779B97F4A7C15ull + pass, uint64_t(i) + 1);
            bool asBeam = i < beams, asPoint = i < photons;
            Vec o = q.position, d;
            // stratified emission; each pass is shifted by a different offset
            double u = std::fmod(halton(uint64_t(i) + 1, 2) + halton(pass + 1, 5), 1.0),
                   v = std::fmod(halton(uint64_t(i) + 1, 3) + halton(pass + 1, 7), 1.0);
            if (q.kind == Source::Laser) {
                double r = q.radius * std::sqrt(u), a = 2 * PI * v;
                o += frame.world({r * std::cos(a), r * std::sin(a), 0});
                d = frame.n;
            } else if (q.kind == Source::Point)
                d = sphereSample(u, v);
            else {
                double z = 1 - u * (1 - q.cosAngle), r = std::sqrt(1 - z * z), a = 2 * PI * v;
                d = frame.world({r * std::cos(a), r * std::sin(a), z});
            }
            Vec power = q.color * tint * q.power;
            double time = q.duration * rng.gauss();
            int medium = scene_.sourceMedium;
            for (int depth = 0; depth < maxDepth; depth++) {
                const Medium& m = scene_.media[size_t(medium)];
                Hit h;
                bool hit = scene_.intersect({o, d}, 1e3, h);
                double group = m.groupIndex(um), far = hit ? h.t : scene_.exit({o, d});
                if (m.sigma > 0) {
                    if (asBeam) out.beams.push_back({o, d, far, time, power / beams, medium});
                    double s = -std::log(rng()) / m.sigma;
                    if (s < far) {
                        o = o + d * s;
                        time += s * group;
                        power *= m.albedo;
                        d = samplePhase(d, m.g, rng(), rng());
                        if (depth > 6) {
                            double keep =
                                std::min(.98, maxOf(power) / std::max(1e-12, maxOf(q.color * q.power)));
                            if (rng() >= keep) break;
                            power *= 1 / keep;
                        }
                        continue;
                    }
                }
                if (!hit) {
                    if (asPoint) out.escaped += mean(power) / photons;
                    break;
                }
                time += h.t * group;
                const Surface& f = scene_.surfaces[size_t(h.surface)];
                if (f.kind == Surface::Glass) {
                    Bounce b = glassBounce(scene_, h, d, um, rng(), false);
                    d = b.d;
                    o = h.p;
                    medium = b.medium;
                    continue;
                } // chosen with the Fresnel probability, so the power stays the same
                if (f.kind == Surface::Mirror) {
                    power *= f.color;
                    d = normalize(d - h.ns * (2 * dot(d, h.ns)));
                    o = h.p;
                    continue;
                }
                if (asPoint) out.photons.push_back({h.p, d, h.n, time, power / photons, h.surface});
                double keep = std::min(1.0, maxOf(f.color));
                if (rng() >= keep) {
                    if (asPoint) out.absorbed += mean(power) / photons;
                    break;
                }
                power *= f.color / keep;
                d = Frame(h.ns).world(cosineSample(rng(), rng()));
                if (dot(d, h.n) <= 0) break;
                o = h.p;
            }
        }
    });
    Light all;
    size_t nb = 0, np = 0;
    for (auto& p : part) {
        nb += p.beams.size();
        np += p.photons.size();
    }
    all.beams.reserve(nb);
    all.photons.reserve(np);
    for (auto& p : part) {
        all.beams.insert(all.beams.end(), p.beams.begin(), p.beams.end());
        all.photons.insert(all.photons.end(), p.photons.begin(), p.photons.end());
        all.escaped += p.escaped;
        all.absorbed += p.absorbed;
    }
    return all;
}

// ---------------------------------------------------------------------------------------- lookups
namespace {

// Hash grid for finding the photons near a point.
class PhotonGrid {
public:
    PhotonGrid(std::vector<Photon>& photons, double radius) : r_(radius), inv_(1 / (2 * radius)) {
        size_t n = photons.size();
        size_ = 1;
        while (size_ < n) size_ *= 2;
        start_.assign(size_ + 1, 0);
        std::vector<uint32_t> key(n);
        parallel(
            int64_t(n), [&](int64_t i, unsigned) { key[size_t(i)] = cell(photons[size_t(i)].p); }, 4096);
        for (uint32_t k : key) start_[k + 1]++;
        for (size_t i = 0; i < size_; i++) start_[i + 1] += start_[i];
        std::vector<uint32_t> at(start_.begin(), start_.end() - 1);
        sorted_.resize(n);
        for (size_t i = 0; i < n; i++) sorted_[at[key[i]]++] = photons[i];
        photons.clear();
    }
    template<class F> void near(const Vec& p, F&& visit) const {
        if (sorted_.empty()) return;
        int64_t lo[3], hi[3];
        for (int i = 0; i < 3; i++) {
            lo[i] = int64_t(std::floor((p[i] - r_) * inv_));
            hi[i] = int64_t(std::floor((p[i] + r_) * inv_));
        }
        uint32_t seen[8];
        int n = 0;
        for (int64_t z = lo[2]; z <= hi[2]; z++)
            for (int64_t y = lo[1]; y <= hi[1]; y++)
                for (int64_t x = lo[0]; x <= hi[0]; x++) {
                    uint32_t k = hash(x, y, z);
                    bool old = false;
                    for (int i = 0; i < n; i++) old |= seen[i] == k;
                    if (old || n == 8) continue;
                    seen[n++] = k;
                    for (uint32_t i = start_[k]; i < start_[k + 1]; i++) {
                        Vec d = sorted_[i].p - p;
                        double q = dot(d, d);
                        if (q < r_ * r_) visit(sorted_[i], q);
                    }
                }
    }

private:
    uint32_t hash(int64_t x, int64_t y, int64_t z) const {
        uint64_t h = uint64_t(x) * 0x9E3779B97F4A7C15ull ^ uint64_t(y) * 0xC2B2AE3D27D4EB4Full ^
                     uint64_t(z) * 0x165667B19E3779F9ull;
        h ^= h >> 29;
        h *= 0xBF58476D1CE4E5B9ull;
        h ^= h >> 32;
        return uint32_t(h & (size_ - 1));
    }
    uint32_t cell(const Vec& p) const {
        return hash(int64_t(std::floor(p.x * inv_)), int64_t(std::floor(p.y * inv_)),
                    int64_t(std::floor(p.z * inv_)));
    }
    double r_, inv_;
    size_t size_;
    std::vector<uint32_t> start_;
    std::vector<Photon> sorted_;
};

// Part of a beam. Long beams are cut up so that their bounding boxes stay small.
struct Piece {
    uint32_t beam;
    float from, to;
}; // long beams are cut up so that their boxes stay small

// Bounding volume hierarchy over the pieces of all beams.
class BeamTree {
public:
    BeamTree(const std::vector<Beam>& beams, double radius) : beams_(beams), r_(radius) {
        const double step = radius * 24;
        std::vector<Box> boxes;
        for (uint32_t i = 0; i < beams.size(); i++) {
            const Beam& b = beams[i];
            int n = std::clamp(int(std::ceil(b.length / step)), 1, 64);
            for (int k = 0; k < n; k++) {
                Piece p{i, float(b.length * k / n), float(b.length * (k + 1) / n)};
                Box x;
                x.add(b.o + b.d * p.from);
                x.add(b.o + b.d * p.to);
                x.lo = x.lo - Vec(radius);
                x.hi = x.hi + Vec(radius);
                pieces_.push_back(p);
                boxes.push_back(x);
            }
        }
        tree_.build(boxes);
    }
    // visit(beam, s, t, distance, sine): closest approach at s along the beam and t along the ray
    template<class F> void cross(const Ray& r, double tmax, int medium, F&& visit) const {
        double far = tmax;
        tree_.traverse(r, far, [&](uint32_t i) {
            const Piece& p = pieces_[i];
            const Beam& b = beams_[p.beam];
            if (b.medium != medium) return;
            Vec w = b.o - r.o;
            double c = dot(b.d, r.d), s2 = 1 - c * c;
            if (s2 < 1e-7) return;
            double wb = dot(w, b.d), wr = dot(w, r.d), s = (c * wr - wb) / s2, t = (wr - c * wb) / s2;
            if (s < p.from || s >= p.to || t <= 0 || t >= tmax) return;
            double sine = std::sqrt(s2), dist = std::abs(dot(w, ::cross(b.d, r.d))) / sine;
            if (dist < r_) visit(b, s, t, dist, sine, c);
        });
    }

private:
    const std::vector<Beam>& beams_;
    double r_;
    std::vector<Piece> pieces_;
    Bvh tree_;
};
} // namespace

// ---------------------------------------------------------------------------------------- camera pass
void Tracer::render(Film& film, const Settings& s) const {
    double shrink1 = 1, shrink2 = 1;
    bool haze = false;
    for (auto& m : scene_.media) haze |= m.sigma > 0;
    for (int pass = 0; pass < s.passes; pass++) {
        if (pass) {
            shrink1 *= (pass + s.alpha) / (pass + 1.0);
            shrink2 *= (pass + s.alpha) / (pass + 1.0);
        } // 1D kernels shrink by R, 2D kernels by R^2
        if (pass < s.first) continue;
        double beamR = scene_.beamRadius * shrink1, photonR = scene_.photonRadius * std::sqrt(shrink2);
        Wavelength w = s.fixedWavelength > 0 ? Wavelength{s.fixedWavelength, Vec(1)}
                       : scene_.source.white
                           ? sampleWavelength(std::fmod(
                                 halton(uint64_t(pass), 2) + halton(s.seed, 3) / 256 + .5 / 512, 1.0))
                           : Wavelength{.532, Vec(1)};
        Light light =
            shoot(haze ? scene_.beams : 0, scene_.photons, w.um, w.rgb, s.seed, uint64_t(pass), s.maxDepth);
        BeamTree beams(light.beams, beamR);
        PhotonGrid grid(light.photons, photonR);
        parallel(film.height, [&](int64_t y, unsigned) {
            Rng rng(s.seed + 77, uint64_t(pass) * 100003 + uint64_t(y) + 1);
            for (int x = 0; x < film.width; x++) {
                Ray ray = scene_.camera.ray((x + rng()) / film.width, (double(y) + rng()) / film.height,
                                            double(film.width) / film.height);
                int medium = scene_.cameraMedium;
                Vec through(1.0 / s.passes);
                double back = 0;
                for (int depth = 0; depth < 24; depth++) {
                    const Medium& m = scene_.media[size_t(medium)];
                    Hit h;
                    bool hit = scene_.intersect(ray, 1e3, h);
                    double group = m.groupIndex(w.um), far = hit ? h.t : scene_.exit(ray);
                    if (m.sigma > 0) {
                        beams.cross(
                            ray, far, medium,
                            [&](const Beam& b, double bs, double bt, double dist, double sine, double c) {
                                double kernel = .75 / beamR * (1 - dist * dist / (beamR * beamR)),
                                       value = m.sigma * phase(-c, m.g) * std::exp(-m.sigma * (bs + bt)) *
                                               kernel / sine;
                                film.add(x, int(y),
                                         b.time + bs * group + (s.cameraTime ? back + bt * group : 0),
                                         through * m.albedo * b.power * value);
                            });
                        through *= std::exp(-m.sigma * far);
                    }
                    if (!hit) break;
                    back += h.t * group;
                    const Surface& f = scene_.surfaces[size_t(h.surface)];
                    if (f.kind == Surface::Diffuse) {
                        double scale = 2 / (PI * photonR * photonR) / PI;
                        grid.near(h.p, [&](const Photon& p, double q) {
                            if (p.surface != h.surface || dot(p.n, h.n) < .8) return;
                            film.add(x, int(y), p.time + (s.cameraTime ? back : 0),
                                     through * f.color * p.power * (scale * (1 - q / (photonR * photonR))));
                        });
                        break;
                    }
                    if (f.kind == Surface::Mirror) {
                        through *= f.color;
                        ray = {h.p, normalize(ray.d - h.ns * (2 * dot(ray.d, h.ns)))};
                        continue;
                    }
                    Bounce b = glassBounce(scene_, h, ray.d, w.um, rng(), depth < 3);
                    through *= (b.transmitted ? (1 - b.fresnel) * b.eta * b.eta : b.fresnel) / b.probability;
                    medium = b.medium;
                    ray = {h.p, b.d}; // radiance changes by eta^2 when it crosses into another medium
                }
            }
        });
        if (s.progress) s.progress(pass + 1);
    }
}

// Glass and mirrors reflect a dark room with two softboxes, everything else gets simple soft light.
Picture Tracer::photo(int width, int height, int samples) const {
    Picture out(width, height);
    auto studio = [](const Vec& d) {
        auto lamp = [&](const Vec& at, double w, double h) {
            Vec z = normalize(at);
            Frame f(z);
            double c = dot(d, z);
            if (c <= 0) return 0.0;
            return std::abs(dot(d, f.t) / c) < w && std::abs(dot(d, f.b) / c) < h ? 1.0 : 0.0;
        };
        return Vec(.035, .04, .05) * (1 + d.y) + Vec(2.4) * lamp({-.7, .75, .55}, .16, .7) +
               Vec(1.5, 1.7, 2.0) * lamp({.9, .5, .3}, .12, .6);
    };
    parallel(height, [&](int64_t y, unsigned) {
        Rng rng(99, uint64_t(y) + 1);
        const Vec key = normalize(Vec(-.5, .8, .6));
        for (int x = 0; x < width; x++)
            for (int k = 0; k < samples; k++) {
                Ray r = scene_.camera.ray((x + rng()) / width, (double(y) + rng()) / height,
                                          double(width) / height);
                Vec through(1.0 / samples);
                for (int depth = 0; depth < 16; depth++) {
                    Hit h;
                    if (!scene_.intersect(r, 1e3, h)) {
                        out.at(x, int(y)) += through * studio(r.d);
                        break;
                    }
                    const Surface& f = scene_.surfaces[size_t(h.surface)];
                    if (f.kind == Surface::Diffuse) {
                        double light = std::max(0.0, dot(h.n, key));
                        if (light > 0) {
                            Hit b;
                            if (scene_.intersect({h.p, normalize(key + sphereSample(rng(), rng()) * .25)},
                                                 1e3, b))
                                light *= .25;
                        }
                        out.at(x, int(y)) += through * f.color * (.22 + .8 * light);
                        break;
                    }
                    if (f.kind == Surface::Mirror) {
                        through *= f.color;
                        r = {h.p, normalize(r.d - h.ns * (2 * dot(r.d, h.ns)))};
                        continue;
                    }
                    Bounce b = glassBounce(scene_, h, r.d, .55, rng(), true);
                    through *= (b.transmitted ? 1 - b.fresnel : b.fresnel) / b.probability;
                    r = {h.p, b.d};
                }
            }
    });
    return out;
}
