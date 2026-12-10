#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>

using namespace std;

struct Point {
    double x, y;
};

double get_dist(Point a, Point b) {
    return hypot(a.x - b.x, a.y - b.y);
}

// Stitch two closed rings (inner c1 and outer c2) into a single tour via minimal bridges
vector<int> stitch_rings(const vector<Point>& pts, const vector<int>& c1, const vector<int>& c2) {
    if (c1.empty()) return c2;
    if (c2.empty()) return c1;

    // Single center node: insert it into the closest edge of the outer ring
    if (c1.size() == 1) {
        int single = c1[0];
        int best_edge = 0;
        double min_extra = 1e18;

        for (int j = 0; j < c2.size(); ++j) {
            int u = c2[j];
            int v = c2[(j + 1) % c2.size()];
            double extra = get_dist(pts[u], pts[single]) + get_dist(pts[single], pts[v]) - get_dist(pts[u], pts[v]);
            if (extra < min_extra) {
                min_extra = extra;
                best_edge = j;
            }
        }
        vector<int> result = c2;
        result.insert(result.begin() + best_edge + 1, single);
        return result;
    }

    // Find the closest pair of edges between rings to build a bridge
    int best_i = 0, best_j = 0;
    bool go_backwards = false;
    double best_gain = 1e18;

    for (int i = 0; i < c1.size(); ++i) {
        int u1 = c1[i];
        int v1 = c1[(i + 1) % c1.size()];
        double edge1 = get_dist(pts[u1], pts[v1]);

        for (int j = 0; j < c2.size(); ++j) {
            int u2 = c2[j];
            int v2 = c2[(j + 1) % c2.size()];
            double edge2 = get_dist(pts[u2], pts[v2]);

            // Check forward traversal of the inner ring
            double gain_forward = get_dist(pts[u2], pts[v1]) + get_dist(pts[u1], pts[v2]) - edge1 - edge2;
            if (gain_forward < best_gain) {
                best_gain = gain_forward;
                best_i = i; best_j = j;
                go_backwards = false;
            }

            // Check reverse traversal to prevent edge crossings
            double gain_reverse = get_dist(pts[u2], pts[u1]) + get_dist(pts[v1], pts[v2]) - edge1 - edge2;
            if (gain_reverse < best_gain) {
                best_gain = gain_reverse;
                best_i = i; best_j = j;
                go_backwards = true;
            }
        }
    }

    // Merge tours: follow outer ring, dive into inner ring, and return
    vector<int> merged;
    for (int k = 0; k <= best_j; ++k) {
        merged.push_back(c2[k]);
    }

    int len1 = c1.size();
    for (int k = 0; k < len1; ++k) {
        int idx = go_backwards ? (best_i - k + len1) % len1 : (best_i + 1 + k) % len1;
        merged.push_back(c1[idx]);
    }

    for (int k = best_j + 1; k < c2.size(); ++k) {
        merged.push_back(c2[k]);
    }

    return merged;
}

// Main algorithm: concentric polygon decomposition with symmetry balancing
vector<int> solve_ringbridge_tsp(vector<Point> pts, int nodes_per_ring = 7) {
    int real_count = pts.size();
    if (real_count <= 2) {
        return real_count == 2 ? vector<int>{0, 1} : vector<int>{0};
    }

    // 1. Find the two farthest cities (main map axis)
    int far_a = 0, far_b = 1;
    double max_span = -1.0;
    for (int i = 0; i < real_count; ++i) {
        for (int j = i + 1; j < real_count; ++j) {
            double d = get_dist(pts[i], pts[j]);
            if (d > max_span) {
                max_span = d;
                far_a = i; far_b = j;
            }
        }
    }

    // 2. Add 2 virtual pseudo-cities on the sides if the map is heavily elongated
    if (max_span > 1e-9) {
        double perp_x = -(pts[far_b].y - pts[far_a].y) / max_span;
        double perp_y =  (pts[far_b].x - pts[far_a].x) / max_span;

        double max_width = 0.0;
        for (int i = 0; i < real_count; ++i) {
            double side_dist = abs((pts[i].x - pts[far_a].x) * perp_x + (pts[i].y - pts[far_a].y) * perp_y);
            max_width = max(max_width, side_dist);
        }

        if (max_span > 2.5 * max_width) {
            double mid_x = (pts[far_a].x + pts[far_b].x) / 2.0;
            double mid_y = (pts[far_a].y + pts[far_b].y) / 2.0;
            pts.push_back({mid_x + perp_x * (max_span / 2.0), mid_y + perp_y * (max_span / 2.0)});
            pts.push_back({mid_x - perp_x * (max_span / 2.0), mid_y - perp_y * (max_span / 2.0)});
        }
    }

    // 3. Compute center of mass and max radius (pseudo-cities balance the grid)
    double cx = 0, cy = 0;
    for (auto& p : pts) {
        cx += p.x;
        cy += p.y;
    }
    cx /= pts.size();
    cy /= pts.size();

    double max_radius = 0;
    for (auto& p : pts) {
        max_radius = max(max_radius, get_dist(p, {cx, cy}));
    }

    // 4. Group real cities into radial rings (ignore pseudo-cities by index)
    int rings_count = max(2, real_count / nodes_per_ring);
    vector<vector<int>> rings(rings_count);

    for (int i = 0; i < real_count; ++i) {
        double r = get_dist(pts[i], {cx, cy});
        int ring_id = (max_radius > 1e-9) ? min(rings_count - 1, int((r / max_radius) * rings_count)) : 0;
        rings[ring_id].push_back(i);
    }

    // 5. Sort each ring by polar angle to form polygons and stitch from inside out
    vector<int> tour;
    for (auto& ring : rings) {
        if (ring.empty()) continue;

        sort(ring.begin(), ring.end(), [&](int i, int j) {
            return atan2(pts[i].y - cy, pts[i].x - cx) < atan2(pts[j].y - cy, pts[j].x - cx);
        });

        tour = stitch_rings(pts, tour, ring);
    }

    return tour;
}

int main() {
    vector<Point> cities = {
        {0, 10}, {9.5, 3.1}, {5.9, -8.1}, {-5.9, -8.1}, {-9.5, 3.1}, {0, 0}
    };

    vector<int> path = solve_ringbridge_tsp(cities);

    double total_len = 0;
    for (int i = 0; i < path.size(); ++i) {
        cout << path[i] << " -> ";
        total_len += get_dist(cities[path[i]], cities[path[(i + 1) % path.size()]]);
    }
    cout << path[0] << "\nTotal tour length: " << total_len << "\n";

    return 0;
}
