#pragma once
// Progressive, time-resolved photon beams and photon mapping.
//
// Every pass picks one wavelength, sends pulses of light through the scene and then looks at the result from
// the camera. Light that crosses a scattering medium is stored as beams, light that lands on a diffuse
// surface as points. Both remember their optical path length, so each contribution lands in the right time
// bin.
#include "film.h"
#include "scene.h"

// A straight flight of light through a medium.
struct Beam {
    Vec o, d;
    double length, time;
    Vec power;
    int medium;
}; // time: optical path from the source to o, in metres

// Light arriving on a matte surface.
struct Photon {
    Vec p, d, n;
    double time;
    Vec power;
    int surface;
};

// Settings of a render.
struct Settings {
    int width = 640, height = 360, bins = 240, passes = 64;
    uint64_t seed = 1;
    int first = 0;          // passes already in the film: an interrupted render continues here
    bool cameraTime = true; // include the way back to the camera; off shows when light arrives at each point
    double alpha = .7;      // how quickly the kernels shrink from pass to pass
    int maxDepth = 96;
    double fixedWavelength = 0; // micrometres; 0 samples the visible range
    std::function<void(int)> progress;
};

// A wavelength in micrometers and the color it contributes.
struct Wavelength {
    double um;
    Vec rgb;
};
Wavelength sampleWavelength(double u); // averages to white (1, 1, 1) over u

// Renders a scene into a film, one progressive pass after another.
class Tracer {
public:
    explicit Tracer(const Scene& s) : scene_(s) {}
    void render(Film& film, const Settings& s) const;
    Picture photo(int width, int height,
                  int samples) const; // the same view under ordinary studio light, without any time

    // The two halves of a pass, also used directly by the tests.
    struct Light {
        std::vector<Beam> beams;
        std::vector<Photon> photons;
        double escaped = 0, absorbed = 0;
    };
    Light shoot(int beams, int photons, double um, const Vec& tint, uint64_t seed, uint64_t pass,
                int maxDepth = 96) const;

private:
    const Scene& scene_;
};

// Bends a direction at a glass surface, or reflects it. Returns the probability of the event that was picked.
struct Bounce {
    Vec d;
    bool transmitted;
    double fresnel, probability, eta;
    int medium;
};
Bounce glassBounce(const Scene& s, const Hit& h, const Vec& d, double um, double u, bool balanced);
