// Light in Flight: renders what a scene looks like while light is still traveling through it.
//
//   flight render bottle --passes 400 --out results/bottle    trace light, save the film (.tof)
//   flight develop results/bottle.tof --out frames/bottle     film -> PNG frames, steady picture, arrival map
//   flight sight bottle                                       which point of the laser each image column sees
//   flight list                                               the scenes that are built in
#include "tracer.h"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>
namespace fs = std::filesystem;

// Positional words and --name value pairs from the command line.
struct Options {
    std::vector<std::string> words;
    std::map<std::string, std::string> named;
    double number(const char* k, double d) const {
        auto i = named.find(k);
        return i == named.end() ? d : std::stod(i->second);
    }
    std::string text(const char* k, const std::string& d) const {
        auto i = named.find(k);
        return i == named.end() ? d : i->second;
    }
    bool has(const char* k) const { return named.count(k) > 0; }
};

// Splits the command line. A name without a value counts as switched on.
static Options parse(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a.rfind("--", 0)) {
            o.words.push_back(a);
            continue;
        }
        a = a.substr(2);
        if (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0))
            o.named[a] = argv[++i];
        else
            o.named[a] = "1";
    }
    return o;
}

// Writes a film. The four-byte signature lets load() reject other files.
static void save(const Film& f, const std::string& path) {
    FILE* o = fopen(path.c_str(), "wb");
    if (!o) throw std::runtime_error("Cannot write " + path);
    int32_t h[4] = {0x31464F54, f.width, f.height, f.bins};
    double r[2] = {f.begin, f.end};
    bool ok = fwrite(h, 4, 4, o) == 4 && fwrite(r, 8, 2, o) == 2 &&
              fwrite(f.data.data(), 4, f.data.size(), o) == f.data.size() &&
              fwrite(f.photo.data.data(), sizeof(Vec), f.photo.data.size(), o) == f.photo.data.size();
    ok = fclose(o) == 0 && ok;
    if (!ok) throw std::runtime_error("The disk is full or cannot be written: " + path);
}

// Reads a film and checks its signature and size.
static Film load(const std::string& path) {
    FILE* i = fopen(path.c_str(), "rb");
    if (!i) throw std::runtime_error("Cannot read " + path);
    int32_t h[4];
    double r[2];
    if (fread(h, 4, 4, i) != 4 || h[0] != 0x31464F54 || fread(r, 8, 2, i) != 2) {
        fclose(i);
        throw std::runtime_error(path + " is not a film");
    }
    Film f(h[1], h[2], h[3], r[0], r[1]);
    size_t n = fread(f.data.data(), 4, f.data.size(), i);
    f.photo = Picture(h[1], h[2]);
    if (fread(f.photo.data.data(), sizeof(Vec), f.photo.data.size(), i) != f.photo.data.size()) n = 0;
    fclose(i);
    if (n != f.data.size()) throw std::runtime_error(path + " is cut short");
    return f;
}

// Filmic curve (Hable), then sRGB. Colors outside the display range lose saturation instead of clipping.
static Vec display(Vec c) {
    double l = std::max(1e-9, .2126 * c.x + .7152 * c.y + .0722 * c.z), lo = std::min({c.x, c.y, c.z});
    if (lo < 0) {
        double k = l / (l - lo);
        c = Vec(l) + (c - Vec(l)) * k;
    }
    auto curve = [](double x) {
        return ((x * (.15 * x + .05) + .004) / (x * (.15 * x + .5) + .06)) - .02 / .3;
    };
    Vec o;
    for (int i = 0; i < 3; i++) {
        double v = std::clamp(curve(2 * std::max(0.0, c[i])) / curve(11.2), 0.0, 1.0);
        o[i] = v <= .0031308 ? 12.92 * v : 1.055 * std::pow(v, 1 / 2.4) - .055;
    }
    return o;
}

// Converts a picture to 8 bits, with a little noise against banding.
static std::vector<uint8_t> bytes(const Picture& p, double exposure) {
    std::vector<uint8_t> o(size_t(p.width) * p.height * 3);
    parallel(p.height, [&](int64_t y, unsigned) {
        for (int x = 0; x < p.width; x++) {
            Vec c = display(p.at(x, int(y)) * exposure);
            for (int i = 0; i < 3; i++) {
                uint32_t h = uint32_t(x) * 1973 + uint32_t(y) * 9277 + uint32_t(i) * 26699;
                h = (h ^ h >> 13) * 0x5bd1e995;
                h ^= h >> 15;
                o[(size_t(y) * p.width + x) * 3 + i] =
                    uint8_t(std::clamp(c[i] * 255 + (h & 0xffff) / 65536.0, 0.0, 255.0));
            }
        }
    });
    return o;
}

// Brightness that a share q of the lit pixels stays below. Used to set the exposure.
static double percentile(const Picture& p, double q) {
    std::vector<double> v;
    for (auto& c : p.data) {
        double m = maxOf(c);
        if (m > 0) v.push_back(m);
    }
    if (v.empty()) return 1;
    size_t k = std::min(v.size() - 1, size_t(q * v.size()));
    std::nth_element(v.begin(), v.begin() + int64_t(k), v.end());
    return v[k];
}

// flight render: traces a scene and saves progress along the way.
static int render(const Options& o) {
    if (o.words.size() < 2) throw std::runtime_error("Which scene? Try: flight list");
    Scene scene = makeScene(o.words[1]);
    Settings s;
    s.width = int(o.number("width", 640));
    s.height = int(o.number("height", 360));
    s.bins = int(o.number("bins", 240));
    s.passes = int(o.number("passes", 100));
    s.seed = uint64_t(o.number("seed", 1));
    s.cameraTime = !o.has("unwarp");
    scene.beams = int(o.number("beams", scene.beams));
    scene.photons = int(o.number("photons", scene.photons));
    double begin = o.number("begin", scene.begin), end = o.number("end", scene.end);
    std::string out = o.text("out", "results/" + scene.name);
    fs::create_directories(fs::absolute(out).parent_path());
    Film film(s.width, s.height, s.bins, begin, end);
    printf("%s: %s\n%zu triangles, %d x %d x %d bins of %.2f ps, %d passes on %u threads\n",
           scene.name.c_str(), scene.note.c_str(), scene.triangles(), s.width, s.height, s.bins,
           film.binWidth() / SPEED_OF_LIGHT * 1e12, s.passes, threadCount());
    // Every pass has its own random numbers, so continuing from a checkpoint gives exactly the picture an
    // uninterrupted render would.
    const std::string part = out + ".part", note = out + ".part.txt",
                      key = scene.name + " " + std::to_string(s.width) + " " + std::to_string(s.height) +
                            " " + std::to_string(s.bins) + " " + std::to_string(s.passes) + " " +
                            std::to_string(s.seed) + " " + std::to_string(s.cameraTime) + " " +
                            std::to_string(scene.beams) + " " + std::to_string(scene.photons) + " " +
                            std::to_string(begin) + " " + std::to_string(end);
    if (std::ifstream in{note}) {
        std::string was;
        int done = 0;
        in >> done;
        in.get();
        std::getline(in, was);
        if (was == key && done > 0 && done < s.passes) {
            film = load(part);
            s.first = done;
            printf("Continuing after pass %d\n", done);
        }
    }
    Tracer tracer(scene);
    if (!s.first) film.photo = tracer.photo(s.width, s.height, 64);
    auto t0 = std::chrono::steady_clock::now();
    double saved = 0;
    const double every = o.number("checkpoint", 300);
    s.progress = [&](int n) {
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (n == s.passes || n % std::max(1, s.passes / 20) == 0) {
            printf("  pass %d of %d, %.0f s\n", n, s.passes, t);
            fflush(stdout);
        }
        if (t - saved < every || n == s.passes) return;
        saved = t;
        save(film, part + ".new");
        fs::remove(note);
        fs::rename(part + ".new", part);
        std::ofstream(note) << n << "\n" << key << "\n";
        if (o.has("stop-after") && t > o.number("stop-after", 0)) {
            printf("Stopped after pass %d, run the same command to continue\n", n);
            std::exit(0);
        }
    };
    tracer.render(film, s);
    save(film, out + ".tof");
    fs::remove(part);
    fs::remove(note);
    printf("Saved %s.tof\n", out.c_str());
    return 0;
}

// flight develop: turns a film into frames, a steady picture, an arrival map and a streak image.
static int develop(const Options& o) {
    if (o.words.size() < 2) throw std::runtime_error("Which film? Give a .tof file.");
    Film film = load(o.words[1]);
    std::string out = o.text("out", "frames");
    fs::create_directories(out);
    int w = film.width, h = film.height;
    Picture steady(w, h), peak(w, h);
    std::vector<double> arrival(size_t(w) * h, 0);
    const double sigma = o.number("smooth", .8);
    int r = std::max(0, int(std::ceil(2.5 * sigma)));
    std::vector<double> k;
    double sum = 0;
    for (int i = -r; i <= r; i++) {
        k.push_back(sigma > 0 ? std::exp(-.5 * i * i / (sigma * sigma)) : 1);
        sum += k.back();
    }
    for (double& v : k) v /= sum; // a little smoothing along time only
    parallel(h, [&](int64_t y, unsigned) {
        std::vector<float> line(size_t(film.bins) * 3);
        for (int x = 0; x < w; x++) {
            float* p = film.pixel(x, int(y));
            std::fill(line.begin(), line.end(), 0.f);
            for (int b = 0; b < film.bins; b++)
                for (int i = -r; i <= r; i++) {
                    int j = b + i;
                    if (j < 0 || j >= film.bins) continue;
                    for (int c = 0; c < 3; c++)
                        line[size_t(b) * 3 + c] += float(k[size_t(i + r)]) * p[j * 3 + c];
                }
            std::copy(line.begin(), line.end(), p);
            steady.at(x, int(y)) = film.total(x, int(y));
            double best = 0, at = 0;
            for (int b = 0; b < film.bins; b++) {
                double l = .2126 * p[b * 3] + .7152 * p[b * 3 + 1] + .0722 * p[b * 3 + 2];
                if (l > best) {
                    best = l;
                    at = b + .5;
                    peak.at(x, int(y)) = Vec(p[b * 3], p[b * 3 + 1], p[b * 3 + 2]);
                }
            }
            arrival[size_t(y) * w + x] = at;
        }
    });
    double es = o.number("steady-exposure", 1) * .9 / percentile(steady, .97),
           ep = o.number("exposure", 1) * 1.6 / percentile(peak, .985), ghost = o.number("ghost", .02),
           lamp = o.number("photo", .025);
    writePng(out + "/photo.png", w, h, bytes(film.photo, .8));
    writePng(out + "/steady.png", w, h, bytes(steady, es));
    // every pixel at the moment it is brightest, with bands of equal arrival time like the rings of a tree
    Picture map(w, h);
    double bands = o.number("bands", 24);
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            double a = arrival[size_t(y) * w + x] / film.bins, c = std::cos(2 * PI * a * bands),
                   g = std::pow(std::max(0.0, c), 6);
            Vec hue(.5 + .5 * std::cos(2 * PI * (a + .02)), .5 + .5 * std::cos(2 * PI * (a - .31)),
                    .5 + .5 * std::cos(2 * PI * (a - .64)));
            Vec v = steady.at(x, y) * es;
            double l = mean(v);
            map.at(x, y) = (hue * (l * 1.5)) * (.25 + 1.1 * g);
        }
    writePng(out + "/arrival.png", w, h, bytes(map, 1));
    int row = int(o.number("streak", h / 2));
    Picture streak(w, film.bins);
    for (int b = 0; b < film.bins; b++)
        for (int x = 0; x < w; x++)
            for (int j = std::max(0, row - 2); j <= std::min(h - 1, row + 2); j++) {
                const float* p = film.pixel(x, j) + b * 3;
                streak.at(x, b) += Vec(p[0], p[1], p[2]) * .2;
            }
    writePng(out + "/streak.png", w, film.bins, bytes(streak, ep));
    if (!o.has("stills"))
        parallel(film.bins, [&](int64_t b, unsigned) {
            Picture f(w, h);
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++) {
                    const float* p = film.pixel(x, y) + b * 3;
                    f.at(x, y) = Vec(p[0], p[1], p[2]) * ep + steady.at(x, y) * (es * ghost) +
                                 film.photo.at(x, y) * lamp;
                }
            char n[32];
            snprintf(n, sizeof n, "/f%04d.png", int(b));
            std::vector<uint8_t> rgb(size_t(w) * h * 3);
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++) {
                    Vec c = display(f.at(x, y));
                    for (int i = 0; i < 3; i++) {
                        uint32_t q = uint32_t(x) * 1973 + uint32_t(y) * 9277 + uint32_t(i) * 26699;
                        q = (q ^ q >> 13) * 0x5bd1e995;
                        q ^= q >> 15;
                        rgb[(size_t(y) * w + x) * 3 + i] =
                            uint8_t(std::clamp(c[i] * 255 + (q & 0xffff) / 65536.0, 0.0, 255.0));
                    }
                }
            writePng(out + n, w, h, rgb);
        });
    // a small history for each block of pixels: what a very fast light sensor would record there
    int cell = int(o.number("cell", 8)), cw = w / cell, ch = h / cell, cb = int(o.number("history", 120)),
        step = std::max(1, film.bins / cb);
    cb = film.bins / step;
    std::vector<float> hist(size_t(cw) * ch * cb, 0.f);
    parallel(ch, [&](int64_t y, unsigned) {
        for (int x = 0; x < cw; x++)
            for (int j = 0; j < cell; j++)
                for (int i = 0; i < cell; i++) {
                    const float* p = film.pixel(x * cell + i, int(y) * cell + j);
                    for (int b = 0; b < cb * step; b++)
                        hist[(size_t(y) * cw + x) * cb + b / step] +=
                            std::max(0.f, .2126f * p[b * 3] + .7152f * p[b * 3 + 1] + .0722f * p[b * 3 + 2]);
                }
    });
    FILE* f = fopen((out + "/history.bin").c_str(), "wb");
    if (!f) throw std::runtime_error("Cannot write history.bin");
    int32_t head[3] = {cw, ch, cb};
    fwrite(head, 4, 3, f);
    for (int i = 0; i < cw * ch; i++) {
        float m = 0;
        for (int b = 0; b < cb; b++) m = std::max(m, hist[size_t(i) * cb + b]);
        fwrite(&m, 4, 1, f);
        std::vector<uint8_t> v(static_cast<size_t>(cb));
        for (int b = 0; b < cb; b++)
            v[size_t(b)] = uint8_t(m > 0 ? std::lround(255 * std::sqrt(hist[size_t(i) * cb + b] / m)) : 0);
        fwrite(v.data(), 1, v.size(), f);
    }
    fclose(f);
    printf("%d x %d, %d bins of %.3f ps from %.4f to %.4f m. Exposure %.4g, steady %.4g\n", w, h, film.bins,
           film.binWidth() / SPEED_OF_LIGHT * 1e12, film.begin, film.end, ep, es);
    return 0;
}

// Which point of the laser does every image column look at? Glass and water bend the line of sight, so this
// is not where it seems to be.
static int sight(const Options& o) {
    if (o.words.size() < 2) throw std::runtime_error("sight needs a scene name");
    Scene s = makeScene(o.words[1]);
    int w = int(o.number("width", 800)), h = int(o.number("height", 450));
    const Vec origin = s.source.position, axis = normalize(s.source.direction);
    printf("column,row,along,miss\n");
    for (int x = 0; x < w; x++) {
        double best = 1e9, along = 0;
        int row = 0;
        for (int y = 0; y < h; y++) {
            Ray ray = s.camera.ray((x + .5) / w, (y + .5) / h, double(w) / h);
            int medium = s.cameraMedium;
            for (int depth = 0; depth < 12; depth++) {
                Hit hit;
                bool found = s.intersect(ray, 1e3, hit);
                double far = found ? hit.t : 1;
                if (s.media[size_t(medium)].sigma > 0) { // closest approach of the two lines
                    Vec d = origin - ray.o;
                    double c = dot(ray.d, axis), k = 1 - c * c;
                    if (k > 1e-9) {
                        double t = (dot(d, ray.d) - dot(d, axis) * c) / k,
                               a = (dot(d, ray.d) * c - dot(d, axis)) / k,
                               miss = length(ray.at(t) - (origin + axis * a));
                        if (t > 0 && t < far && miss < best) {
                            best = miss;
                            along = a;
                            row = y;
                        }
                    }
                }
                if (!found || s.surfaces[size_t(hit.surface)].kind != Surface::Glass) break;
                Bounce b = glassBounce(s, hit, ray.d, .555, 1,
                                       false); // always pass through, unless everything is reflected
                medium = b.medium;
                ray = {hit.p, b.d};
            }
        }
        if (best < .002) printf("%d,%d,%.6f,%.6f\n", x, row, along, best);
    }
    return 0;
}

int main(int argc, char** argv) {
    try {
        Options o = parse(argc, argv);
        if (o.has("threads")) threadCount() = unsigned(std::max(1.0, o.number("threads", 1)));
        std::string c = o.words.empty() ? "" : o.words[0];
        if (c == "render") return render(o);
        if (c == "develop") return develop(o);
        if (c == "sight") return sight(o);
        if (c == "list") {
            for (auto& n : sceneNames()) printf("%-8s %s\n", n.c_str(), makeScene(n).note.c_str());
            return 0;
        }
        printf("flight render <scene> [--passes n --width w --height h --bins n --begin m --end m]\n"
               "              [--photons n --beams n --unwarp --seed n --threads n --checkpoint seconds]\n"
               "              [--out path]\n"
               "flight develop <film.tof> [--out folder --exposure x --ghost x --smooth bins --streak row]\n"
               "              [--stills]\n"
               "flight sight <scene> [--width w --height h]\n"
               "flight list\n");
        return c.empty() ? 0 : 1;
    } catch (const std::exception& e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
