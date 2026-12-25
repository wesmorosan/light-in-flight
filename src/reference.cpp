// The reference path tracer. It is slow on purpose: simple enough to be trusted when both renderers disagree.

#include "reference.h"

// Follows random paths from the camera and connects every scattering point to the source.
void renderReference(const Scene& s, Film& film, int samples, uint64_t seed, bool cameraTime, double um) {
    const Source& q = s.source;
    const Vec axis = normalize(q.direction);
    double solid = q.kind == Source::Point ? 4 * PI : 2 * PI * (1 - q.cosAngle);
    parallel(film.height, [&](int64_t y, unsigned) {
        Rng rng(seed, uint64_t(y) + 1);
        for (int x = 0; x < film.width; x++)
            for (int k = 0; k < samples; k++) {
                Ray ray = s.camera.ray((x + rng()) / film.width, (double(y) + rng()) / film.height,
                                       double(film.width) / film.height);
                const Medium& m = s.media[size_t(s.cameraMedium)];
                double group = m.groupIndex(um), path = 0;
                Vec through(1.0 / samples);
                auto connect = [&](const Vec& p, const Vec& scatter,
                                   double cosine) { // light that comes straight from the source to p
                    Vec to = q.position - p;
                    double l = length(to);
                    to = to / l;
                    if (q.kind == Source::Spot && dot(-to, axis) < q.cosAngle) return;
                    if (s.blocked(p, q.position)) return;
                    film.add(x, int(y), path + l * group + q.duration * rng.gauss(),
                             through * scatter * q.color *
                                 (q.power / solid / (l * l) * std::exp(-m.sigma * l) * cosine));
                };
                for (int depth = 0; depth < 400; depth++) {
                    Hit h;
                    bool hit = s.intersect(ray, 1e3, h);
                    double far = hit ? h.t : INF, d = m.sigma > 0 ? -std::log(rng()) / m.sigma : INF;
                    if (std::min(d, far) >= INF) break;
                    bool inside = d < far;
                    double step = inside ? d : far;
                    Vec p = ray.at(step);
                    if (depth || cameraTime) path += step * group;
                    if (inside) {
                        Vec l = normalize(q.position - p);
                        connect(p, m.albedo * phase(dot(l, ray.d), m.g), 1);
                        through *= m.albedo;
                        ray = {p, -samplePhase(-ray.d, m.g, rng(), rng())};
                    } // light runs the other way, so both directions flip
                    else {
                        const Surface& f = s.surfaces[size_t(h.surface)];
                        if (f.kind != Surface::Diffuse) break;
                        double c = dot(normalize(q.position - h.p), h.n);
                        if (c > 0) connect(h.p, f.color / PI, c);
                        through *= f.color;
                        ray = {h.p, Frame(h.n).world(cosineSample(rng(), rng()))};
                    }
                    if (depth > 4) {
                        double keep = std::min(.95, maxOf(through) * samples);
                        if (rng() >= keep) break;
                        through *= 1 / keep;
                    }
                }
            }
    });
}
