#pragma once
// A bounding volume hierarchy over anything with a box. Used for triangles and for photon beams.
#include "math.h"
#include <numeric>

// Built over bounding boxes only. The caller tests the actual shapes during traversal.
class Bvh {
public:
    struct Node {
        Box box;
        uint32_t first = 0, count = 0;
    }; // count 0: inner node, children at first and first + 1
    void build(const std::vector<Box>& boxes, int leaf = 4) {
        order.resize(boxes.size());
        std::iota(order.begin(), order.end(), 0u);
        nodes.assign(std::max<size_t>(1, 2 * boxes.size()), {});
        leaf_ = leaf;
        std::atomic<uint32_t> used{1};
        if (boxes.empty()) {
            nodes.resize(1);
            return;
        }
        centers_.resize(boxes.size());
        parallel(
            int64_t(boxes.size()),
            [&](int64_t i, unsigned) { centers_[size_t(i)] = boxes[size_t(i)].center(); }, 4096);
        // split the top of the tree on this thread, then finish the subtrees in parallel
        std::vector<Task> open{{0, 0, uint32_t(boxes.size())}}, rest;
        size_t target = boxes.size() / 64 + 64;
        while (!open.empty()) {
            Task t = open.back();
            open.pop_back();
            if (t.count <= target) {
                rest.push_back(t);
                continue;
            }
            Task a, b;
            if (split(boxes, t, a, b, used)) {
                open.push_back(a);
                open.push_back(b);
            }
        }
        parallel(int64_t(rest.size()), [&](int64_t i, unsigned) {
            std::vector<Task> s{rest[size_t(i)]};
            while (!s.empty()) {
                Task t = s.back();
                s.pop_back();
                Task a, b;
                if (split(boxes, t, a, b, used)) {
                    s.push_back(a);
                    s.push_back(b);
                }
            }
        });
        nodes.resize(used);
        centers_.clear();
    }
    // visit(item) for every item whose box the ray enters before tmax; visit may shorten tmax
    template<class F> void traverse(const Ray& r, double& tmax, F&& visit) const {
        if (order.empty()) return;
        Vec inv(1 / r.d.x, 1 / r.d.y, 1 / r.d.z);
        uint32_t stack[96];
        int n = 0;
        stack[n++] = 0;
        while (n) {
            const Node& k = nodes[stack[--n]];
            if (!k.box.hit(r.o, inv, tmax)) continue;
            if (k.count)
                for (uint32_t i = 0; i < k.count; i++) visit(order[k.first + i]);
            else {
                stack[n++] = k.first;
                stack[n++] = k.first + 1;
            }
        }
    }
    std::vector<Node> nodes;
    std::vector<uint32_t> order;

private:
    struct Task {
        uint32_t node, first, count;
    };
    bool split(const std::vector<Box>& boxes, const Task& t, Task& a, Task& b, std::atomic<uint32_t>& used) {
        Node& n = nodes[t.node];
        Box c;
        for (uint32_t i = 0; i < t.count; i++) {
            uint32_t k = order[t.first + i];
            n.box.add(boxes[k]);
            c.add(centers_[k]);
        }
        Vec d = c.hi - c.lo;
        int axis = d.x > d.y ? (d.x > d.z ? 0 : 2) : (d.y > d.z ? 1 : 2);
        if (int(t.count) <= leaf_ || d[axis] <= 0) {
            n.first = t.first;
            n.count = t.count;
            return false;
        }
        const int B = 16;
        Box bin[B];
        uint32_t num[B] = {};
        double k = B / d[axis], lo = c.lo[axis];
        auto slot = [&](uint32_t i) { return std::min(B - 1, int((centers_[i][axis] - lo) * k)); };
        for (uint32_t i = 0; i < t.count; i++) {
            uint32_t j = order[t.first + i];
            int s = slot(j);
            bin[s].add(boxes[j]);
            num[s]++;
        }
        double right[B] = {}, best = INF;
        Box r;
        uint32_t m = 0;
        int cut = B / 2;
        for (int i = B - 1; i > 0; i--) {
            r.add(bin[i]);
            m += num[i];
            right[i] = r.area() * m;
        }
        Box l;
        m = 0;
        for (int i = 1; i < B; i++) {
            l.add(bin[i - 1]);
            m += num[i - 1];
            double cost = l.area() * m + right[i];
            if (m && m < t.count && cost < best) {
                best = cost;
                cut = i;
            }
        }
        auto from = order.begin() + t.first, to = from + t.count,
             mid = std::partition(from, to, [&](uint32_t i) { return slot(i) < cut; });
        if (mid == from || mid == to) {
            mid = from + t.count / 2;
            std::nth_element(from, mid, to,
                             [&](uint32_t x, uint32_t y) { return centers_[x][axis] < centers_[y][axis]; });
        }
        uint32_t child = used.fetch_add(2), left = uint32_t(mid - from);
        n.first = child;
        n.count = 0;
        a = {child, t.first, left};
        b = {child + 1, t.first + left, t.count - left};
        return true;
    }
    std::vector<Vec> centers_;
    int leaf_ = 4;
};
