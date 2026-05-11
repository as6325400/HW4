#include <bits/stdc++.h>
using namespace std;

struct Net {
    string name;
    int sx = 0;
    int sy = 0;
    int tx = 0;
    int ty = 0;
    vector<int> path;
};

struct QueueNode {
    double f = 0.0;
    double g = 0.0;
    int id = 0;

    bool operator>(const QueueNode &rhs) const {
        if (f != rhs.f) return f > rhs.f;
        return g > rhs.g;
    }
};

struct Router {
    int cols = 0;
    int rows = 0;
    int cap_h = 0;
    int cap_v = 0;
    int node_count = 0;
    int h_edges = 0;
    int v_edges = 0;

    vector<int> h_demand;
    vector<int> v_demand;
    vector<int> h_history;
    vector<int> v_history;
    vector<char> h_over;
    vector<char> v_over;

    vector<double> dist;
    vector<int> parent;
    vector<int> stamp;
    int stamp_id = 0;

    vector<int> simplify_pos;
    vector<int> simplify_stamp;
    int simplify_stamp_id = 0;

    Router(int c, int r, int ch, int cv)
        : cols(c),
          rows(r),
          cap_h(ch),
          cap_v(cv),
          node_count(c * r),
          h_edges(r * (c - 1)),
          v_edges((r - 1) * c),
          h_demand(h_edges, 0),
          v_demand(v_edges, 0),
          h_history(h_edges, 1),
          v_history(v_edges, 1),
          h_over(h_edges, 0),
          v_over(v_edges, 0),
          dist(node_count, 0.0),
          parent(node_count, -1),
          stamp(node_count, 0),
          simplify_pos(node_count, -1),
          simplify_stamp(node_count, 0) {}

    int node_id(int x, int y) const {
        return y * cols + x;
    }

    int node_x(int id) const {
        return id % cols;
    }

    int node_y(int id) const {
        return id / cols;
    }

    int h_index(int x, int y) const {
        return y * (cols - 1) + x;
    }

    int v_index(int x, int y) const {
        return y * cols + x;
    }

    bool horizontal_edge(int a, int b) const {
        return node_y(a) == node_y(b);
    }

    int edge_index(int a, int b) const {
        int ax = node_x(a);
        int ay = node_y(a);
        int bx = node_x(b);
        int by = node_y(b);
        if (ay == by) return h_index(min(ax, bx), ay);
        return v_index(ax, min(ay, by));
    }

    int edge_capacity(bool horizontal) const {
        return horizontal ? cap_h : cap_v;
    }

    int edge_demand(bool horizontal, int idx) const {
        return horizontal ? h_demand[idx] : v_demand[idx];
    }

    int edge_history(bool horizontal, int idx) const {
        return horizontal ? h_history[idx] : v_history[idx];
    }

    void add_edge_demand(bool horizontal, int idx, int delta) {
        if (horizontal) {
            h_demand[idx] += delta;
        } else {
            v_demand[idx] += delta;
        }
    }

    void add_path_demand(const vector<int> &path, int delta) {
        for (size_t i = 1; i < path.size(); ++i) {
            bool horizontal = horizontal_edge(path[i - 1], path[i]);
            int idx = edge_index(path[i - 1], path[i]);
            add_edge_demand(horizontal, idx, delta);
        }
    }

    int path_wirelength(const vector<int> &path) const {
        return path.empty() ? 0 : (int)path.size() - 1;
    }

    vector<int> build_l_path(const Net &net, bool horizontal_first) const {
        vector<int> path;
        int manhattan = abs(net.sx - net.tx) + abs(net.sy - net.ty);
        path.reserve(manhattan + 1);

        int x = net.sx;
        int y = net.sy;
        path.push_back(node_id(x, y));

        auto walk_x = [&]() {
            while (x != net.tx) {
                x += (net.tx > x) ? 1 : -1;
                path.push_back(node_id(x, y));
            }
        };

        auto walk_y = [&]() {
            while (y != net.ty) {
                y += (net.ty > y) ? 1 : -1;
                path.push_back(node_id(x, y));
            }
        };

        if (horizontal_first) {
            walk_x();
            walk_y();
        } else {
            walk_y();
            walk_x();
        }
        return path;
    }

    double pattern_cost(const vector<int> &path) const {
        double cost = 0.0;
        for (size_t i = 1; i < path.size(); ++i) {
            bool horizontal = horizontal_edge(path[i - 1], path[i]);
            int idx = edge_index(path[i - 1], path[i]);
            int cap = edge_capacity(horizontal);
            int demand = edge_demand(horizontal, idx);
            int after = demand + 1;
            int overflow = max(0, after - cap);
            double usage = (double)after / (double)cap;

            cost += 1.0 + 3.0 * usage * usage + 50.0 * overflow * overflow;
        }
        return cost;
    }

    vector<int> pattern_route(const Net &net) const {
        vector<int> hv = build_l_path(net, true);
        vector<int> vh = build_l_path(net, false);

        double hv_cost = pattern_cost(hv);
        double vh_cost = pattern_cost(vh);
        if (vh_cost < hv_cost) return vh;
        return hv;
    }

    void begin_search() {
        ++stamp_id;
        if (stamp_id == INT_MAX) {
            fill(stamp.begin(), stamp.end(), 0);
            stamp_id = 1;
        }
    }

    void touch(int id) {
        if (stamp[id] == stamp_id) return;
        stamp[id] = stamp_id;
        dist[id] = numeric_limits<double>::infinity();
        parent[id] = -1;
    }

    vector<int> maze_route(const Net &net,
                           double present_factor,
                           double history_factor,
                           bool hard_capacity,
                           int margin) {
        int minx = 0;
        int maxx = cols - 1;
        int miny = 0;
        int maxy = rows - 1;

        if (margin >= 0) {
            minx = max(0, min(net.sx, net.tx) - margin);
            maxx = min(cols - 1, max(net.sx, net.tx) + margin);
            miny = max(0, min(net.sy, net.ty) - margin);
            maxy = min(rows - 1, max(net.sy, net.ty) + margin);
        }

        int source = node_id(net.sx, net.sy);
        int target = node_id(net.tx, net.ty);
        begin_search();

        auto heuristic = [&](int id) {
            return (double)(abs(node_x(id) - net.tx) + abs(node_y(id) - net.ty));
        };

        priority_queue<QueueNode, vector<QueueNode>, greater<QueueNode>> pq;
        touch(source);
        dist[source] = 0.0;
        pq.push({heuristic(source), 0.0, source});

        const int dx[4] = {1, -1, 0, 0};
        const int dy[4] = {0, 0, 1, -1};

        while (!pq.empty()) {
            QueueNode cur = pq.top();
            pq.pop();
            if (cur.g != dist[cur.id]) continue;
            if (cur.id == target) break;

            int x = node_x(cur.id);
            int y = node_y(cur.id);
            for (int dir = 0; dir < 4; ++dir) {
                int nx = x + dx[dir];
                int ny = y + dy[dir];
                if (nx < minx || nx > maxx || ny < miny || ny > maxy) continue;

                int next = node_id(nx, ny);
                bool horizontal = (ny == y);
                int idx = horizontal ? h_index(min(x, nx), y) : v_index(x, min(y, ny));
                int cap = edge_capacity(horizontal);
                int demand = edge_demand(horizontal, idx);
                int after = demand + 1;

                if (hard_capacity && after > cap) continue;

                int overflow = max(0, after - cap);
                double usage = (double)after / (double)cap;
                double cost = 1.0;
                cost += 1.5 * usage * usage;
                cost += present_factor * (double)overflow * (double)overflow;
                cost += history_factor * (double)edge_history(horizontal, idx);

                touch(next);
                double nd = cur.g + cost;
                if (nd < dist[next]) {
                    dist[next] = nd;
                    parent[next] = cur.id;
                    pq.push({nd + heuristic(next), nd, next});
                }
            }
        }

        vector<int> path;
        if (stamp[target] != stamp_id || !isfinite(dist[target])) return path;

        for (int cur = target; cur != -1; cur = parent[cur]) {
            path.push_back(cur);
        }
        reverse(path.begin(), path.end());
        return path;
    }

    vector<int> maze_route_with_retries(const Net &net,
                                        double present_factor,
                                        double history_factor,
                                        bool hard_capacity) {
        int manhattan = abs(net.sx - net.tx) + abs(net.sy - net.ty);
        int base_margin = max(2, manhattan / 4);
        int attempts[5] = {
            base_margin,
            base_margin + 4,
            base_margin + 10,
            base_margin + 24,
            -1,
        };

        for (int margin : attempts) {
            vector<int> path = maze_route(net, present_factor, history_factor, hard_capacity, margin);
            if (!path.empty()) return path;
        }
        return {};
    }

    long long mark_overflow() {
        long long overflow = 0;
        fill(h_over.begin(), h_over.end(), 0);
        fill(v_over.begin(), v_over.end(), 0);

        for (int i = 0; i < h_edges; ++i) {
            if (h_demand[i] > cap_h) {
                h_over[i] = 1;
                overflow += h_demand[i] - cap_h;
            }
        }

        for (int i = 0; i < v_edges; ++i) {
            if (v_demand[i] > cap_v) {
                v_over[i] = 1;
                overflow += v_demand[i] - cap_v;
            }
        }

        return overflow;
    }

    void update_history_from_overflow() {
        for (int i = 0; i < h_edges; ++i) {
            if (h_over[i]) ++h_history[i];
        }
        for (int i = 0; i < v_edges; ++i) {
            if (v_over[i]) ++v_history[i];
        }
    }

    int overflow_edges_on_path(const vector<int> &path) const {
        int count = 0;
        for (size_t i = 1; i < path.size(); ++i) {
            bool horizontal = horizontal_edge(path[i - 1], path[i]);
            int idx = edge_index(path[i - 1], path[i]);
            if (horizontal) {
                count += h_over[idx] ? 1 : 0;
            } else {
                count += v_over[idx] ? 1 : 0;
            }
        }
        return count;
    }

    vector<int> simplify_path(const vector<int> &path) {
        if (path.size() < 2) return path;

        ++simplify_stamp_id;
        if (simplify_stamp_id == INT_MAX) {
            fill(simplify_stamp.begin(), simplify_stamp.end(), 0);
            simplify_stamp_id = 1;
        }

        vector<int> stack;
        stack.reserve(path.size());
        for (int id : path) {
            int pos = (simplify_stamp[id] == simplify_stamp_id) ? simplify_pos[id] : -1;
            if (pos == -1) {
                simplify_stamp[id] = simplify_stamp_id;
                simplify_pos[id] = (int)stack.size();
                stack.push_back(id);
                continue;
            }

            for (int i = (int)stack.size() - 1; i > pos; --i) {
                simplify_pos[stack[i]] = -1;
            }
            stack.resize(pos + 1);
        }
        return stack;
    }

    void rebuild_demands(const vector<Net> &nets) {
        fill(h_demand.begin(), h_demand.end(), 0);
        fill(v_demand.begin(), v_demand.end(), 0);
        for (const Net &net : nets) {
            add_path_demand(net.path, 1);
        }
    }
};

struct RerouteItem {
    int idx = 0;
    int overflow_edges = 0;
    int wirelength = 0;
    int manhattan = 0;
};

int main(int argc, char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    if (argc < 3) {
        cerr << "Usage: " << argv[0] << " <input> <output>\n";
        return 1;
    }

    ifstream in(argv[1]);
    if (!in) {
        cerr << "Failed to open input file\n";
        return 1;
    }

    string token;
    int cols = 0;
    int rows = 0;
    int cap_h = 0;
    int cap_v = 0;
    int num_nets = 0;

    in >> token >> cols >> rows;
    in >> token >> cap_h >> cap_v;
    in >> token >> num_nets;

    vector<Net> nets;
    nets.reserve(num_nets);

    for (int i = 0; i < num_nets; ++i) {
        Net net;
        int pins = 0;
        string pin_name;
        in >> token >> net.name >> pins;
        in >> token >> pin_name >> net.sx >> net.sy;
        in >> token >> pin_name >> net.tx >> net.ty;
        nets.push_back(std::move(net));
    }

    Router router(cols, rows, cap_h, cap_v);

    vector<int> order(nets.size());
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int a, int b) {
        int da = abs(nets[a].sx - nets[a].tx) + abs(nets[a].sy - nets[a].ty);
        int db = abs(nets[b].sx - nets[b].tx) + abs(nets[b].sy - nets[b].ty);
        if (da != db) return da > db;
        return nets[a].name < nets[b].name;
    });

    for (int idx : order) {
        nets[idx].path = router.pattern_route(nets[idx]);
        router.add_path_demand(nets[idx].path, 1);
    }

    long long total_overflow = router.mark_overflow();
    router.update_history_from_overflow();

    const int max_rounds = 35;
    long long best_overflow = total_overflow;
    int stagnant_rounds = 0;

    for (int round = 1; round <= max_rounds && total_overflow > 0; ++round) {
        vector<RerouteItem> reroute;
        reroute.reserve(nets.size() / 8 + 1);

        for (int i = 0; i < (int)nets.size(); ++i) {
            int over_count = router.overflow_edges_on_path(nets[i].path);
            if (over_count == 0) continue;

            int wirelength = router.path_wirelength(nets[i].path);
            int manhattan = abs(nets[i].sx - nets[i].tx) + abs(nets[i].sy - nets[i].ty);
            reroute.push_back({i, over_count, wirelength, manhattan});
        }

        if (reroute.empty()) break;

        sort(reroute.begin(), reroute.end(), [](const RerouteItem &a, const RerouteItem &b) {
            if (a.overflow_edges != b.overflow_edges) return a.overflow_edges > b.overflow_edges;
            if (a.wirelength != b.wirelength) return a.wirelength > b.wirelength;
            if (a.manhattan != b.manhattan) return a.manhattan > b.manhattan;
            return a.idx < b.idx;
        });

        double present_factor = 20.0 + 6.0 * (double)round + 15.0 * (double)stagnant_rounds;
        double history_factor = 0.15 + 0.05 * (double)round;
        bool hard_capacity = false;

        if (stagnant_rounds >= 3 && round > 8) {
            hard_capacity = true;
        }

        for (const RerouteItem &item : reroute) {
            Net &net = nets[item.idx];
            vector<int> old_path = net.path;
            router.add_path_demand(old_path, -1);

            vector<int> new_path = router.maze_route_with_retries(
                net, present_factor, history_factor, hard_capacity);

            if (new_path.empty() && hard_capacity) {
                new_path = router.maze_route_with_retries(
                    net, present_factor * 1.5, history_factor, false);
            }

            if (new_path.empty()) {
                net.path = std::move(old_path);
            } else {
                net.path = std::move(new_path);
            }

            router.add_path_demand(net.path, 1);
        }

        total_overflow = router.mark_overflow();
        router.update_history_from_overflow();

        if (total_overflow < best_overflow) {
            best_overflow = total_overflow;
            stagnant_rounds = 0;
        } else {
            ++stagnant_rounds;
        }
    }

    if (total_overflow > 0) {
        const int legalize_rounds = 8;

        for (int round = 0; round < legalize_rounds && total_overflow > 0; ++round) {
            vector<RerouteItem> reroute;
            reroute.reserve(nets.size() / 8 + 1);

            for (int i = 0; i < (int)nets.size(); ++i) {
                int over_count = router.overflow_edges_on_path(nets[i].path);
                if (over_count == 0) continue;

                int wirelength = router.path_wirelength(nets[i].path);
                int manhattan = abs(nets[i].sx - nets[i].tx) + abs(nets[i].sy - nets[i].ty);
                reroute.push_back({i, over_count, wirelength, manhattan});
            }

            if (reroute.empty()) break;

            sort(reroute.begin(), reroute.end(), [](const RerouteItem &a, const RerouteItem &b) {
                if (a.overflow_edges != b.overflow_edges) return a.overflow_edges > b.overflow_edges;
                if (a.wirelength != b.wirelength) return a.wirelength > b.wirelength;
                if (a.manhattan != b.manhattan) return a.manhattan > b.manhattan;
                return a.idx < b.idx;
            });

            for (const RerouteItem &item : reroute) {
                router.add_path_demand(nets[item.idx].path, -1);
            }

            for (const RerouteItem &item : reroute) {
                Net &net = nets[item.idx];
                vector<int> new_path = router.maze_route_with_retries(
                    net, 120.0 + 30.0 * round, 1.0 + 0.2 * round, true);

                if (new_path.empty()) {
                    new_path = router.maze_route_with_retries(
                        net, 180.0 + 30.0 * round, 1.0 + 0.2 * round, false);
                }

                if (!new_path.empty()) {
                    net.path = std::move(new_path);
                }
                router.add_path_demand(net.path, 1);
            }

            total_overflow = router.mark_overflow();
            router.update_history_from_overflow();
        }
    }

    bool changed = false;
    for (Net &net : nets) {
        vector<int> simple = router.simplify_path(net.path);
        if (simple.size() != net.path.size()) {
            net.path = std::move(simple);
            changed = true;
        }
    }
    if (changed) {
        router.rebuild_demands(nets);
        total_overflow = router.mark_overflow();
    }

    long long total_wirelength = 0;
    for (const Net &net : nets) {
        total_wirelength += router.path_wirelength(net.path);
    }

    ofstream out(argv[2]);
    if (!out) {
        cerr << "Failed to open output file\n";
        return 1;
    }

    out << "Wirelength " << total_wirelength << "\n";
    for (const Net &net : nets) {
        out << "Net " << net.name << "\n";
        const vector<int> &path = net.path;
        if (path.size() < 2) continue;

        int seg_start = path[0];
        int prev = path[0];
        int dir_x = router.node_x(path[1]) - router.node_x(path[0]);
        int dir_y = router.node_y(path[1]) - router.node_y(path[0]);

        for (size_t i = 1; i < path.size(); ++i) {
            int cur = path[i];
            int ndx = router.node_x(cur) - router.node_x(prev);
            int ndy = router.node_y(cur) - router.node_y(prev);

            if (ndx != dir_x || ndy != dir_y) {
                int end = prev;
                out << "Segment "
                    << router.node_x(seg_start) << " "
                    << router.node_y(seg_start) << " "
                    << router.node_x(end) << " "
                    << router.node_y(end) << "\n";
                seg_start = prev;
                dir_x = ndx;
                dir_y = ndy;
            }
            prev = cur;
        }

        out << "Segment "
            << router.node_x(seg_start) << " "
            << router.node_y(seg_start) << " "
            << router.node_x(path.back()) << " "
            << router.node_y(path.back()) << "\n";
    }

    return 0;
}
