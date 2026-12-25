#pragma once
// A film with a time axis: every pixel holds a histogram of arrival times.
#include "math.h"
#include <string>

// A plain image with linear colors.
struct Picture {
    int width = 0, height = 0;
    std::vector<Vec> data;
    Picture() = default;
    Picture(int w, int h) : width(w), height(h), data(size_t(w) * h) {}
    Vec& at(int x, int y) { return data[size_t(y) * width + x]; }
    const Vec& at(int x, int y) const { return data[size_t(y) * width + x]; }
};

// Radiance per pixel and time slot. Time is measured as optical path length in meters.
class Film {
public:
    int width = 0, height = 0, bins = 0;
    double begin = 0, end = 1; // metres of optical path
    std::vector<float> data;   // rgb, [y][x][bin]
    Picture photo;             // the scene under ordinary light
    Film() = default;
    Film(int w, int h, int n, double a, double b)
        : width(w), height(h), bins(n), begin(a), end(b), data(size_t(w) * h * n * 3, 0.f) {}
    double binWidth() const { return (end - begin) / bins; }
    float* pixel(int x, int y) { return &data[(size_t(y) * width + x) * bins * 3]; }
    const float* pixel(int x, int y) const { return &data[(size_t(y) * width + x) * bins * 3]; }
    void add(int x, int y, double t, const Vec& v) {
        double k = (t - begin) / (end - begin) * bins;
        if (!(k >= 0) || k >= bins) return;
        float* p = pixel(x, y) + size_t(k) * 3;
        p[0] += float(v.x);
        p[1] += float(v.y);
        p[2] += float(v.z);
    }
    Vec total(int x, int y) const {
        Vec s;
        const float* p = pixel(x, y);
        for (int i = 0; i < bins; i++, p += 3) s += Vec(p[0], p[1], p[2]);
        return s;
    }
};

void writePng(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb);
