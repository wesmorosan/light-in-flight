// Film storage, tone mapping and PNG output.

#include "film.h"
#include <cstdio>
#include <stdexcept>

// PNG with stored (uncompressed) deflate blocks: larger files, but no dependency.
void writePng(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb) {
    static uint32_t table[256];
    if (!table[1])
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = i;
            for (int k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            table[i] = c;
        }
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("Cannot write " + path);
    auto be = [](std::vector<uint8_t>& o, uint32_t v) {
        for (int s = 24; s >= 0; s -= 8) o.push_back(uint8_t(v >> s));
    };
    auto chunk = [&](const char* type, const std::vector<uint8_t>& d) {
        std::vector<uint8_t> o;
        be(o, uint32_t(d.size()));
        size_t from = o.size();
        o.insert(o.end(), type, type + 4);
        o.insert(o.end(), d.begin(), d.end());
        uint32_t c = ~0u;
        for (size_t i = from; i < o.size(); i++) c = table[(c ^ o[i]) & 255] ^ (c >> 8);
        be(o, ~c);
        fwrite(o.data(), 1, o.size(), f);
    };
    fwrite("\x89PNG\r\n\x1a\n", 1, 8, f);
    std::vector<uint8_t> head;
    be(head, uint32_t(w));
    be(head, uint32_t(h));
    head.insert(head.end(), {8, 2, 0, 0, 0});
    chunk("IHDR", head);
    std::vector<uint8_t> raw;
    raw.reserve(size_t(h) * (3 * w + 1));
    for (int y = 0; y < h; y++) {
        raw.push_back(0);
        raw.insert(raw.end(), rgb.begin() + size_t(y) * w * 3, rgb.begin() + size_t(y + 1) * w * 3);
    }
    std::vector<uint8_t> z{0x78, 1};
    uint32_t a = 1, b = 0;
    for (uint8_t v : raw) {
        a = (a + v) % 65521;
        b = (b + a) % 65521;
    }
    for (size_t i = 0; i < raw.size();) {
        size_t n = std::min<size_t>(65535, raw.size() - i);
        z.push_back(i + n == raw.size());
        z.push_back(uint8_t(n));
        z.push_back(uint8_t(n >> 8));
        z.push_back(uint8_t(~n));
        z.push_back(uint8_t(~n >> 8));
        z.insert(z.end(), raw.begin() + int64_t(i), raw.begin() + int64_t(i + n));
        i += n;
    }
    be(z, b << 16 | a);
    chunk("IDAT", z);
    chunk("IEND", {});
    fclose(f);
}
