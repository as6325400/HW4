#include <bits/stdc++.h>
using namespace std;

const double BETA  = 5.0;
const double GAMMA = 0.1;
const double K1    = 5.0;
const double K2    = 1.5;
const double K3    = 3.0;

const double BIG_PENALTY = 1e6;

inline double via_cost_edge(bool has_bend, double base_cost) {
    if (!has_bend) return 0.0;
    return 0.0;
}

struct Net {
    string name;
    int sx, sy, tx, ty;
    vector<pair<int, int>> path;
};

struct Node {
    double dist;
    int id;
    bool operator>(const Node &other) const { return dist > other.dist; }
};

struct EdgeRef {
    int nid;
    bool horizontal;
    int edge_idx;
};

struct PathInfo {
    vector<pair<int, int>> pts;
    int wirelength = 0;
    int bends = 0;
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
    int cols = 0, rows = 0;
    int capH = 0, capV = 0;
    int numNets = 0;

    in >> token >> cols >> rows;
    in >> token >> capH >> capV;
    in >> token >> numNets;

    vector<Net> nets;
    nets.reserve(numNets);


    for (int i = 0; i < numNets; ++i) {
        Net net;
        int pins = 0;
        in >> token >> net.name >> pins;
        int x1, y1, x2, y2;
        string pinName;
        in >> token >> pinName >> x1 >> y1;
        in >> token >> pinName >> x2 >> y2;
        net.sx = x1;
        net.sy = y1;
        net.tx = x2;
        net.ty = y2;
        nets.push_back(net);
    }

    const int numNodes = rows * cols;
    const int hEdges = rows * (cols - 1);
    const int vEdges = (rows - 1) * cols;

    auto h_index = [cols](int x, int y) { return y * (cols - 1) + x; };
    auto v_index = [cols](int x, int y) { return y * cols + x; };


    vector<int> h_hist(hEdges, 1), v_hist(vEdges, 1);
    vector<int> h_demand(hEdges, 0), v_demand(vEdges, 0);

    vector<int> order(nets.size());
    iota(order.begin(), order.end(), 0);

    const int max_iter = 20;
    const int max_fix_round = 3;
    const int MAX_ITER = max_iter + max_fix_round + 5;
    const int MAX_H    = MAX_ITER + 5;

    vector<double> base_cost_tab(MAX_ITER + 1);
    vector<double> adj_tab(MAX_ITER + 1);
    vector<vector<double>> f_hi_tab(MAX_ITER + 1, vector<double>(MAX_H + 1));

    for (int i = 1; i <= MAX_ITER; ++i) {
        double di = (double)i;
        double v = 1.0 - exp(-BETA * exp(-GAMMA * di));
        base_cost_tab[i] = v;
        adj_tab[i] = K3 * v;

        double k2_plus_adj = K2 + adj_tab[i];
        for (int h = 1; h <= MAX_H; ++h) {
            double denom = di * k2_plus_adj - (double)(h - 1);
            double val;
            if (denom <= 0.0) {
                val = k2_plus_adj / 1e-3;
            } else {
                val = di * k2_plus_adj / denom;
            }
            double max_scale =
                k2_plus_adj / ( (k2_plus_adj) - 1.0 + 1e-3 );
            f_hi_tab[i][h] = min(val, max_scale);
        }
    }

    vector<int> node_x(numNodes), node_y(numNodes);
    for (int id = 0; id < numNodes; ++id) {
        node_x[id] = id % cols;
        node_y[id] = id / cols;
    }

    vector<array<EdgeRef, 4>> adj(numNodes);
    vector<int> adj_cnt(numNodes, 0);

    for (int y = 0; y < rows; ++y) {
        for (int x = 0; x < cols; ++x) {
            int id = y * cols + x;
            int &cnt = adj_cnt[id];

            auto add_edge = [&](int nx, int ny, bool hori) {
                if (nx < 0 || nx >= cols || ny < 0 || ny >= rows) return;
                int nid = ny * cols + nx;
                EdgeRef e;
                e.nid = nid;
                e.horizontal = hori;
                if (hori) {
                    int hx = min(x, nx);
                    e.edge_idx = h_index(hx, y);
                } else {
                    int vy = min(y, ny);
                    e.edge_idx = v_index(x, vy);
                }
                adj[id][cnt++] = e;
            };

            add_edge(x + 1, y, true);
            add_edge(x - 1, y, true);
            add_edge(x, y + 1, false);
            add_edge(x, y - 1, false);
        }
    }

    vector<double> dist(numNodes);
    vector<int> prev_node(numNodes);
    vector<int> dist_stamp(numNodes, 0);
    int dist_stamp_id = 0;
    vector<int> simplify_pos(numNodes, -1);
    vector<int> simplify_stamp(numNodes, 0);
    int simplify_stamp_id = 0;

    auto update_demand = [&](const vector<pair<int, int>> &path, int delta) {
        for (size_t i = 1; i < path.size(); ++i) {
            int x1 = path[i - 1].first;
            int y1 = path[i - 1].second;
            int x2 = path[i].first;
            int y2 = path[i].second;
            if (y1 == y2) {
                int hx = min(x1, x2);
                int hidx = h_index(hx, y1);
                h_demand[hidx] += delta;
            } else {
                int vy = min(y1, y2);
                int vidx = v_index(x1, vy);
                v_demand[vidx] += delta;
            }
        }
    };

    auto apply_path_delta = [&](const vector<pair<int, int>> &path, int delta, long long &overflow) {
        for (size_t i = 1; i < path.size(); ++i) {
            int x1 = path[i - 1].first;
            int y1 = path[i - 1].second;
            int x2 = path[i].first;
            int y2 = path[i].second;
            if (y1 == y2) {
                int hx = min(x1, x2);
                int hidx = h_index(hx, y1);
                int before = h_demand[hidx];
                int after = before + delta;
                int before_over = max(0, before - capH);
                int after_over = max(0, after - capH);
                overflow += (after_over - before_over);
                h_demand[hidx] = after;
            } else {
                int vy = min(y1, y2);
                int vidx = v_index(x1, vy);
                int before = v_demand[vidx];
                int after = before + delta;
                int before_over = max(0, before - capV);
                int after_over = max(0, after - capV);
                overflow += (after_over - before_over);
                v_demand[vidx] = after;
            }
        }
    };

    auto apply_path_segment_delta = [&](const vector<pair<int, int>> &path,
                                        int start_idx,
                                        int end_idx,
                                        int delta,
                                        long long &overflow) {
        for (int i = start_idx + 1; i <= end_idx; ++i) {
            int x1 = path[i - 1].first;
            int y1 = path[i - 1].second;
            int x2 = path[i].first;
            int y2 = path[i].second;
            if (y1 == y2) {
                int hx = min(x1, x2);
                int hidx = h_index(hx, y1);
                int before = h_demand[hidx];
                int after = before + delta;
                int before_over = max(0, before - capH);
                int after_over = max(0, after - capH);
                overflow += (after_over - before_over);
                h_demand[hidx] = after;
            } else {
                int vy = min(y1, y2);
                int vidx = v_index(x1, vy);
                int before = v_demand[vidx];
                int after = before + delta;
                int before_over = max(0, before - capV);
                int after_over = max(0, after - capV);
                overflow += (after_over - before_over);
                v_demand[vidx] = after;
            }
        }
    };

    auto path_wirelength = [&](const vector<pair<int, int>> &path) {
        return path.empty() ? 0 : (int)path.size() - 1;
    };

    auto path_bends = [&](const vector<pair<int, int>> &path) {
        if (path.size() < 3) return 0;
        int bends = 0;
        int dirx = path[1].first - path[0].first;
        int diry = path[1].second - path[0].second;
        for (size_t i = 2; i < path.size(); ++i) {
            int ndx = path[i].first - path[i - 1].first;
            int ndy = path[i].second - path[i - 1].second;
            if (ndx != dirx || ndy != diry) {
                bends++;
                dirx = ndx;
                diry = ndy;
            }
        }
        return bends;
    };

    auto simplify_path = [&](const vector<pair<int, int>> &path) {
        if (path.size() < 2) return path;
        simplify_stamp_id++;
        if (simplify_stamp_id == INT_MAX) {
            fill(simplify_stamp.begin(), simplify_stamp.end(), 0);
            simplify_stamp_id = 1;
        }

        vector<int> stack;
        stack.reserve(path.size());

        for (const auto &pt : path) {
            int id = pt.second * cols + pt.first;
            int p = (simplify_stamp[id] == simplify_stamp_id) ? simplify_pos[id] : -1;
            if (p == -1) {
                simplify_stamp[id] = simplify_stamp_id;
                simplify_pos[id] = (int)stack.size();
                stack.push_back(id);
                continue;
            }
            for (int k = (int)stack.size() - 1; k > p; --k) {
                simplify_pos[stack[k]] = -1;
            }
            stack.resize(p + 1);
        }

        vector<pair<int, int>> out;
        out.reserve(stack.size());
        for (int id : stack) {
            out.push_back({id % cols, id / cols});
        }
        return out;
    };

    auto route_path_cfg = [&](const Net &net,
                              int iter_index1based,
                              bool strict_overflow,
                              bool hard_cap,
                              int win_minx,
                              int win_maxx,
                              int win_miny,
                              int win_maxy,
                              double window_penalty,
                              double penalty_scale,
                              const vector<double> *h_jitter,
                              const vector<double> *v_jitter,
                              const vector<int> *h_ban,
                              const vector<int> *v_ban,
                              double ban_penalty) {
        int s = net.sy * cols + net.sx;
        int t = net.ty * cols + net.tx;

        const double INF = 1e100;
        dist_stamp_id++;
        if (dist_stamp_id == INT_MAX) {
            fill(dist_stamp.begin(), dist_stamp.end(), 0);
            dist_stamp_id = 1;
        }

        auto touch = [&](int id) {
            if (dist_stamp[id] != dist_stamp_id) {
                dist_stamp[id] = dist_stamp_id;
                dist[id] = INF;
                prev_node[id] = -1;
            }
        };

        priority_queue<Node, vector<Node>, greater<Node>> pq;
        touch(s);
        dist[s] = 0.0;
        pq.push({0.0, s});

        int it = iter_index1based;
        if (it < 1) it = 1;
        if (it > MAX_ITER) it = MAX_ITER;

        double b_cost = base_cost_tab[it];
        bool use_window = (window_penalty > 0.0 && win_minx <= win_maxx && win_miny <= win_maxy);

        while (!pq.empty()) {
            Node cur = pq.top();
            pq.pop();
            if (cur.dist != dist[cur.id]) continue;
            if (cur.id == t) break;

            int deg = adj_cnt[cur.id];
            for (int ei = 0; ei < deg; ++ei) {
                const EdgeRef &e = adj[cur.id][ei];
                int nid = e.nid;

                double cost = b_cost;

                if (e.horizontal) {
                    int idx = e.edge_idx;
                    int demand = h_demand[idx];

                    if (strict_overflow && demand >= capH) {
                        cost += BIG_PENALTY;
                    }
                    if (hard_cap && demand + 1 > capH) {
                        cost += BIG_PENALTY;
                    }

                    double usage = (double)(demand + 1) / (double)capH;

                    int h_val = h_hist[idx];
                    if (h_val < 1) h_val = 1;
                    if (h_val > MAX_H) h_val = MAX_H;
                    double f = f_hi_tab[it][h_val];

                    double u = usage * f;
                    double penalty = u * u * u * u * u;
                    cost += penalty_scale * (double)h_hist[idx] * penalty;
                    if (h_jitter) cost += (*h_jitter)[idx];
                    if (h_ban && (*h_ban)[idx]) cost += ban_penalty;
                } else {
                    int idx = e.edge_idx;
                    int demand = v_demand[idx];

                    if (strict_overflow && demand >= capV) {
                        cost += BIG_PENALTY;
                    }
                    if (hard_cap && demand + 1 > capV) {
                        cost += BIG_PENALTY;
                    }

                    double usage = (double)(demand + 1) / (double)capV;

                    int h_val = v_hist[idx];
                    if (h_val < 1) h_val = 1;
                    if (h_val > MAX_H) h_val = MAX_H;
                    double f = f_hi_tab[it][h_val];

                    double u = usage * f;
                    double penalty = u * u * u * u * u;
                    cost += penalty_scale * (double)v_hist[idx] * penalty;
                    if (v_jitter) cost += (*v_jitter)[idx];
                    if (v_ban && (*v_ban)[idx]) cost += ban_penalty;
                }
                if (use_window) {
                    int nx = node_x[nid];
                    int ny = node_y[nid];
                    if (nx < win_minx || nx > win_maxx || ny < win_miny || ny > win_maxy) {
                        cost += window_penalty;
                    }
                }

                touch(nid);
                double nd = cur.dist + cost;
                if (nd < dist[nid]) {
                    dist[nid] = nd;
                    prev_node[nid] = cur.id;
                    pq.push({nd, nid});
                }
            }
        }

        vector<pair<int, int>> path;
        bool reachable = (dist_stamp[t] == dist_stamp_id && dist[t] < 1e99);
        if (!reachable) {
            int x = net.sx, y = net.sy;
            path.push_back({x, y});
            while (x != net.tx) {
                x += (net.tx > x ? 1 : -1);
                path.push_back({x, y});
            }
            while (y != net.ty) {
                y += (net.ty > y ? 1 : -1);
                path.push_back({x, y});
            }
        } else {
            int cur = t;
            while (cur != -1) {
                int x = node_x[cur];
                int y = node_y[cur];
                path.emplace_back(x, y);
                cur = prev_node[cur];
            }
            reverse(path.begin(), path.end());
        }
        return path;
    };

    auto route_path = [&](const Net &net, int iter_index1based, bool strict_overflow) {
        return route_path_cfg(net,
                              iter_index1based,
                              strict_overflow,
                              false,
                              -1,
                              -1,
                              -1,
                              -1,
                              0.0,
                              1.0,
                              nullptr,
                              nullptr,
                              nullptr,
                              nullptr,
                              0.0);
    };

    long long total_overflow = 0;

    for (int iter = 0; iter < max_iter; ++iter) {
        int iter1 = iter + 1;

        sort(order.begin(), order.end(), [&](int a, int b) {
            int da = abs(nets[a].sx - nets[a].tx) + abs(nets[a].sy - nets[a].ty);
            int db = abs(nets[b].sx - nets[b].tx) + abs(nets[b].sy - nets[b].ty);
            return da > db;
        });

        for (int idx : order) {
            Net &net = nets[idx];
            if (iter > 0 && !net.path.empty()) {
                update_demand(net.path, -1);
            }
            net.path = route_path(net, iter1, false);
            update_demand(net.path, 1);
        }

        total_overflow = 0;
        for (int y = 0; y < rows; ++y) {
            for (int x = 0; x < cols - 1; ++x) {
                int idx = h_index(x, y);
                if (h_demand[idx] > capH) {
                    total_overflow += (h_demand[idx] - capH);
                    h_hist[idx] += 1;
                    if (h_hist[idx] > MAX_H) h_hist[idx] = MAX_H;
                }
            }
        }
        for (int y = 0; y < rows - 1; ++y) {
            for (int x = 0; x < cols; ++x) {
                int idx = v_index(x, y);
                if (v_demand[idx] > capV) {
                    total_overflow += (v_demand[idx] - capV);
                    v_hist[idx] += 1;
                    if (v_hist[idx] > MAX_H) v_hist[idx] = MAX_H;
                }
            }
        }

        if (total_overflow == 0) {
            break;
        }
    }

    if (total_overflow > 0) {
        vector<char> h_over(hEdges, 0), v_over(vEdges, 0);

        auto mark_overflow = [&]() {
            fill(h_over.begin(), h_over.end(), 0);
            fill(v_over.begin(), v_over.end(), 0);
            long long over = 0;
            for (int y = 0; y < rows; ++y) {
                for (int x = 0; x < cols - 1; ++x) {
                    int idx = h_index(x, y);
                    if (h_demand[idx] > capH) {
                        h_over[idx] = 1;
                        over += (h_demand[idx] - capH);
                    }
                }
            }
            for (int y = 0; y < rows - 1; ++y) {
                for (int x = 0; x < cols; ++x) {
                    int idx = v_index(x, y);
                    if (v_demand[idx] > capV) {
                        v_over[idx] = 1;
                        over += (v_demand[idx] - capV);
                    }
                }
            }
            return over;
        };

        auto uses_overflow = [&](const vector<pair<int, int>> &path) {
            for (size_t i = 1; i < path.size(); ++i) {
                int x1 = path[i - 1].first;
                int y1 = path[i - 1].second;
                int x2 = path[i].first;
                int y2 = path[i].second;
                if (y1 == y2) {
                    int hx = min(x1, x2);
                    int hidx = h_index(hx, y1);
                    if (h_over[hidx]) return true;
                } else {
                    int vy = min(y1, y2);
                    int vidx = v_index(x1, vy);
                    if (v_over[vidx]) return true;
                }
            }
            return false;
        };

        for (int round = 0; round < max_fix_round; ++round) {
            long long cur_over = mark_overflow();
            if (cur_over == 0) {
                total_overflow = 0;
                break;
            }

            vector<int> fix_order;
            fix_order.reserve(nets.size());
            for (int i = 0; i < (int)nets.size(); ++i) {
                if (uses_overflow(nets[i].path)) {
                    fix_order.push_back(i);
                }
            }
            if (fix_order.empty()) break;

            sort(fix_order.begin(), fix_order.end(), [&](int a, int b) {
                int da = abs(nets[a].sx - nets[a].tx) + abs(nets[a].sy - nets[a].ty);
                int db = abs(nets[b].sx - nets[b].tx) + abs(nets[b].sy - nets[b].ty);
                return da > db;
            });

            int iter_for_fix = max_iter + round + 1;

            for (int idx : fix_order) {
                update_demand(nets[idx].path, -1);
                nets[idx].path = route_path(nets[idx], iter_for_fix, true);
                update_demand(nets[idx].path, 1);
            }
        }
    }


    if (total_overflow == 0) {
        const double FAT_RATIO = 0.20;
        const int FAT_MIN = 50;
        const int FAT_MAX = 800;
        const int MAX_CANDS = 6;
        const int MAX_ATTEMPTS = 12;
        const int WIN_MIN = 2;
        const int WIN_MAX = 12;
        const double WINDOW_PENALTY = 3.0;
        const double BAN_PENALTY = 12.0;
        const double PENALTY_SCALE_DIRECT = 0.0;
        const double PENALTY_SCALE_SHORT = 0.3;
        const double PENALTY_SCALE_NORMAL = 1.0;
        const double JITTER_SMALL = 0.2;
        const double JITTER_BIG = 0.5;
        const int SA_MIN_STEPS = 5000;
        const int SA_MAX_STEPS = 40000;
        const double SA_T_START = 5.0;
        const double SA_T_END = 0.02;
        const double SA_LAMBDA = 80.0;
        const double SA_MU = 0.2;

        vector<pair<int, int>> net_rank;
        net_rank.reserve(nets.size());
        for (int i = 0; i < (int)nets.size(); ++i) {
            int curr_len = path_wirelength(nets[i].path);
            int manhattan = abs(nets[i].sx - nets[i].tx) + abs(nets[i].sy - nets[i].ty);
            int delta = curr_len - manhattan;
            if (delta > 0) {
                net_rank.emplace_back(delta, i);
            }
        }

        sort(net_rank.begin(), net_rank.end(), [&](const auto &a, const auto &b) {
            return a.first > b.first;
        });

        int target = (int)(nets.size() * FAT_RATIO);
        if (target < FAT_MIN) target = FAT_MIN;
        if (target > FAT_MAX) target = FAT_MAX;
        if (target > (int)net_rank.size()) target = (int)net_rank.size();

        if (target > 0) {
            vector<int> fat_indices;
            fat_indices.reserve(target);
            for (int i = 0; i < target; ++i) {
                fat_indices.push_back(net_rank[i].second);
            }

            vector<vector<PathInfo>> candidates;
            candidates.reserve(fat_indices.size());

            vector<double> h_jitter(hEdges, 0.0), v_jitter(vEdges, 0.0);
            vector<int> h_ban(hEdges, 0), v_ban(vEdges, 0);
            vector<int> h_touched, v_touched;
            h_touched.reserve(256);
            v_touched.reserve(256);

            auto clear_ban = [&]() {
                for (int idx : h_touched) h_ban[idx] = 0;
                for (int idx : v_touched) v_ban[idx] = 0;
                h_touched.clear();
                v_touched.clear();
            };

            auto ban_path_edges = [&](const vector<pair<int, int>> &path, int stride) {
                for (size_t i = 1; i < path.size(); i += (size_t)stride) {
                    int x1 = path[i - 1].first;
                    int y1 = path[i - 1].second;
                    int x2 = path[i].first;
                    int y2 = path[i].second;
                    if (y1 == y2) {
                        int hx = min(x1, x2);
                        int hidx = h_index(hx, y1);
                        if (!h_ban[hidx]) {
                            h_ban[hidx] = 1;
                            h_touched.push_back(hidx);
                        }
                    } else {
                        int vy = min(y1, y2);
                        int vidx = v_index(x1, vy);
                        if (!v_ban[vidx]) {
                            v_ban[vidx] = 1;
                            v_touched.push_back(vidx);
                        }
                    }
                }
            };

            auto same_path = [&](const vector<pair<int, int>> &a, const vector<pair<int, int>> &b) {
                if (a.size() != b.size()) return false;
                for (size_t i = 0; i < a.size(); ++i) {
                    if (a[i] != b[i]) return false;
                }
                return true;
            };

            std::mt19937 rng(1234567);

            for (int net_idx : fat_indices) {
                Net &net = nets[net_idx];
                PathInfo base;
                base.pts = net.path;
                base.wirelength = path_wirelength(net.path);
                base.bends = path_bends(net.path);

                update_demand(net.path, -1);

                vector<PathInfo> cand;
                cand.reserve(MAX_CANDS);
                cand.push_back(base);

                int manhattan = abs(net.sx - net.tx) + abs(net.sy - net.ty);
                int base_margin = manhattan / 4;
                if (base_margin < WIN_MIN) base_margin = WIN_MIN;
                if (base_margin > WIN_MAX) base_margin = WIN_MAX;

                auto build_manhattan = [&](bool horiz_first) {
                    vector<pair<int, int>> path;
                    int x = net.sx;
                    int y = net.sy;
                    path.push_back({x, y});
                    if (horiz_first) {
                        while (x != net.tx) {
                            x += (net.tx > x ? 1 : -1);
                            path.push_back({x, y});
                        }
                        while (y != net.ty) {
                            y += (net.ty > y ? 1 : -1);
                            path.push_back({x, y});
                        }
                    } else {
                        while (y != net.ty) {
                            y += (net.ty > y ? 1 : -1);
                            path.push_back({x, y});
                        }
                        while (x != net.tx) {
                            x += (net.tx > x ? 1 : -1);
                            path.push_back({x, y});
                        }
                    }
                    return path;
                };

                for (int mode = 0; mode < 2 && (int)cand.size() < MAX_CANDS; ++mode) {
                    auto mpath = build_manhattan(mode == 0);
                    bool dup = false;
                    for (const auto &p : cand) {
                        if (same_path(p.pts, mpath)) {
                            dup = true;
                            break;
                        }
                    }
                    if (!dup) {
                        PathInfo info;
                        info.pts = std::move(mpath);
                        info.wirelength = path_wirelength(info.pts);
                        info.bends = path_bends(info.pts);
                        cand.push_back(std::move(info));
                    }
                }

                std::uniform_real_distribution<double> uni(0.0, 1.0);

                for (int attempt = 0; attempt < MAX_ATTEMPTS && (int)cand.size() < MAX_CANDS; ++attempt) {
                    int margin = base_margin + (attempt % 3) - 1;
                    if (margin < WIN_MIN) margin = WIN_MIN;
                    if (margin > WIN_MAX) margin = WIN_MAX;

                    int minx = min(net.sx, net.tx) - margin;
                    int maxx = max(net.sx, net.tx) + margin;
                    int miny = min(net.sy, net.ty) - margin;
                    int maxy = max(net.sy, net.ty) + margin;
                    if (minx < 0) minx = 0;
                    if (miny < 0) miny = 0;
                    if (maxx >= cols) maxx = cols - 1;
                    if (maxy >= rows) maxy = rows - 1;

                    bool strict = (attempt % 2 == 0);
                    double penalty_scale = PENALTY_SCALE_NORMAL;
                    if (attempt == 0) {
                        penalty_scale = PENALTY_SCALE_DIRECT;
                    } else if (attempt % 3 == 0) {
                        penalty_scale = PENALTY_SCALE_SHORT;
                    }
                    double jitter_scale = (attempt % 2 == 0) ? JITTER_SMALL : JITTER_BIG;
                    bool use_ban = (attempt >= 2);

                    if (jitter_scale > 0.0) {
                        for (int i = 0; i < hEdges; ++i) h_jitter[i] = uni(rng) * jitter_scale;
                        for (int i = 0; i < vEdges; ++i) v_jitter[i] = uni(rng) * jitter_scale;
                    }

                    clear_ban();
                    if (use_ban) {
                        int stride = 4 + (attempt % 3);
                        ban_path_edges(net.path, stride);
                    }

                    int iter_for_cand = (attempt % 2 == 0) ? 1 : max_iter;

                    bool hard_cap = (attempt == 0);
                    auto new_path = route_path_cfg(net,
                                                   iter_for_cand,
                                                   strict,
                                                   hard_cap,
                                                   minx,
                                                   maxx,
                                                   miny,
                                                   maxy,
                                                   WINDOW_PENALTY,
                                                   penalty_scale,
                                                   (jitter_scale > 0.0) ? &h_jitter : nullptr,
                                                   (jitter_scale > 0.0) ? &v_jitter : nullptr,
                                                   use_ban ? &h_ban : nullptr,
                                                   use_ban ? &v_ban : nullptr,
                                                   BAN_PENALTY);

                    bool dup = false;
                    for (const auto &p : cand) {
                        if (same_path(p.pts, new_path)) {
                            dup = true;
                            break;
                        }
                    }
                    if (dup) continue;

                    PathInfo info;
                    info.pts = std::move(new_path);
                    info.wirelength = path_wirelength(info.pts);
                    info.bends = path_bends(info.pts);
                    cand.push_back(std::move(info));
                }

                update_demand(net.path, 1);
                candidates.push_back(std::move(cand));
            }

            vector<int> choice(fat_indices.size(), 0);
            vector<int> best_choice = choice;

            long long total_wirelength = 0;
            long long total_bends = 0;
            for (const auto &net : nets) {
                total_wirelength += path_wirelength(net.path);
                total_bends += path_bends(net.path);
            }

            long long best_wirelength = total_wirelength;

            for (size_t i = 0; i < fat_indices.size(); ++i) {
                auto &cand = candidates[i];
                if (cand.size() <= 1) continue;
                int cur = choice[i];
                int best = cur;
                double best_cost = 0.0;

                for (size_t j = 1; j < cand.size(); ++j) {
                    long long prev_over = total_overflow;
                    apply_path_delta(cand[cur].pts, -1, total_overflow);
                    apply_path_delta(cand[j].pts, 1, total_overflow);

                    double cost = 0.0;
                    if (total_overflow == 0) {
                        int delta_wl = cand[j].wirelength - cand[cur].wirelength;
                        int delta_bends = cand[j].bends - cand[cur].bends;
                        cost = (double)delta_wl + SA_MU * (double)delta_bends;
                    } else {
                        cost = 1e18;
                    }

                    apply_path_delta(cand[j].pts, -1, total_overflow);
                    apply_path_delta(cand[cur].pts, 1, total_overflow);
                    total_overflow = prev_over;

                    if (cost < best_cost) {
                        best_cost = cost;
                        best = (int)j;
                    }
                }

                if (best != cur) {
                    apply_path_delta(cand[cur].pts, -1, total_overflow);
                    apply_path_delta(cand[best].pts, 1, total_overflow);
                    choice[i] = best;
                    total_wirelength += (cand[best].wirelength - cand[cur].wirelength);
                    total_bends += (cand[best].bends - cand[cur].bends);
                }
            }

            best_choice = choice;
            best_wirelength = total_wirelength;

            int sa_steps = (int)fat_indices.size() * 60;
            if (sa_steps < SA_MIN_STEPS) sa_steps = SA_MIN_STEPS;
            if (sa_steps > SA_MAX_STEPS) sa_steps = SA_MAX_STEPS;

            std::uniform_real_distribution<double> prob(0.0, 1.0);

            double T = SA_T_START;
            double cooling = pow(SA_T_END / SA_T_START, 1.0 / (double)sa_steps);

            for (int step = 0; step < sa_steps; ++step) {
                int sel = (int)(rng() % fat_indices.size());
                auto &cand = candidates[sel];
                if (cand.size() <= 1) {
                    T *= cooling;
                    continue;
                }
                int cur = choice[sel];
                int next = (int)(rng() % cand.size());
                if (next == cur) {
                    next = (next + 1) % (int)cand.size();
                }

                const PathInfo &oldp = cand[cur];
                const PathInfo &newp = cand[next];

                long long prev_overflow = total_overflow;
                apply_path_delta(oldp.pts, -1, total_overflow);
                apply_path_delta(newp.pts, 1, total_overflow);

                int delta_wl = newp.wirelength - oldp.wirelength;
                int delta_bends = newp.bends - oldp.bends;
                long long delta_over = total_overflow - prev_overflow;
                double delta_cost = (double)delta_wl + SA_LAMBDA * (double)delta_over + SA_MU * (double)delta_bends;

                bool accept = false;
                if (delta_cost <= 0.0) {
                    accept = true;
                } else {
                    double p = exp(-delta_cost / T);
                    if (prob(rng) < p) accept = true;
                }

                if (accept) {
                    choice[sel] = next;
                    total_wirelength += delta_wl;
                    total_bends += delta_bends;
                    if (total_overflow == 0 && total_wirelength < best_wirelength) {
                        best_wirelength = total_wirelength;
                        best_choice = choice;
                    }
                } else {
                    apply_path_delta(newp.pts, -1, total_overflow);
                    apply_path_delta(oldp.pts, 1, total_overflow);
                    total_overflow = prev_overflow;
                }

                T *= cooling;
            }

            if (best_choice != choice) {
                choice = best_choice;
            }

            for (size_t i = 0; i < fat_indices.size(); ++i) {
                int net_idx = fat_indices[i];
                int sel = choice[i];
                nets[net_idx].path = candidates[i][sel].pts;
            }
        }
    }

    auto rebuild_demands = [&]() {
        fill(h_demand.begin(), h_demand.end(), 0);
        fill(v_demand.begin(), v_demand.end(), 0);
        for (const auto &net : nets) {
            update_demand(net.path, 1);
        }
        total_overflow = 0;
        for (int y = 0; y < rows; ++y) {
            for (int x = 0; x < cols - 1; ++x) {
                int idx = h_index(x, y);
                if (h_demand[idx] > capH) {
                    total_overflow += (h_demand[idx] - capH);
                }
            }
        }
        for (int y = 0; y < rows - 1; ++y) {
            for (int x = 0; x < cols; ++x) {
                int idx = v_index(x, y);
                if (v_demand[idx] > capV) {
                    total_overflow += (v_demand[idx] - capV);
                }
            }
        }
    };

    rebuild_demands();

    if (total_overflow == 0) {
        const int SHORTCUT_PASSES = 3;
        const int SEG_MIN = 6;
        const int SEG_MAX = 80;
        const int MIN_IMPROVE = 2;
        const int STRIDE = 4;
        const int MAX_TRIES_PER_NET = 6;
        const int WIN_PAD_MIN = 1;
        const int WIN_PAD_MAX = 10;
        const double SC_WINDOW_PENALTY = 4.0;
        const double SC_PENALTY_SCALE = 0.0;

        struct ShortcutCand {
            int detour;
            int i;
            int j;
        };

        vector<pair<int, int>> detour_order;
        detour_order.reserve(nets.size());
        for (int i = 0; i < (int)nets.size(); ++i) {
            int curr_len = path_wirelength(nets[i].path);
            int manhattan = abs(nets[i].sx - nets[i].tx) + abs(nets[i].sy - nets[i].ty);
            int delta = curr_len - manhattan;
            if (delta > 0) {
                detour_order.emplace_back(delta, i);
            }
        }

        sort(detour_order.begin(), detour_order.end(), [&](const auto &a, const auto &b) {
            return a.first > b.first;
        });

        for (int pass = 0; pass < SHORTCUT_PASSES; ++pass) {
            bool improved = false;
            for (const auto &entry : detour_order) {
                Net &net = nets[entry.second];
                auto &path = net.path;
                int plen = (int)path.size();
                if (plen < SEG_MIN + 1) continue;

                vector<ShortcutCand> cands;
                cands.reserve(32);

                vector<int> key_points;
                key_points.reserve(plen / 2 + 2);
                key_points.push_back(0);
                int dirx = path[1].first - path[0].first;
                int diry = path[1].second - path[0].second;
                for (int i = 2; i < plen; ++i) {
                    int ndx = path[i].first - path[i - 1].first;
                    int ndy = path[i].second - path[i - 1].second;
                    if (ndx != dirx || ndy != diry) {
                        key_points.push_back(i - 1);
                        dirx = ndx;
                        diry = ndy;
                    }
                }
                key_points.push_back(plen - 1);

                for (size_t a = 0; a < key_points.size(); ++a) {
                    int i = key_points[a];
                    for (size_t b = a + 1; b < key_points.size(); ++b) {
                        int j = key_points[b];
                        int seg_len = j - i;
                        if (seg_len < SEG_MIN) continue;
                        if (seg_len > SEG_MAX) break;
                        int dx = abs(path[i].first - path[j].first);
                        int dy = abs(path[i].second - path[j].second);
                        int det = seg_len - (dx + dy);
                        if (det >= MIN_IMPROVE) {
                            cands.push_back({det, i, j});
                        }
                    }
                }

                if (cands.empty()) {
                    for (int i = 0; i + SEG_MIN < plen; i += STRIDE) {
                        int j1 = i + SEG_MIN;
                        int j2 = min(plen - 1, i + SEG_MAX);
                        int dx1 = abs(path[i].first - path[j1].first);
                        int dy1 = abs(path[i].second - path[j1].second);
                        int det1 = (j1 - i) - (dx1 + dy1);
                        if (det1 >= MIN_IMPROVE) {
                            cands.push_back({det1, i, j1});
                        }
                        if (j2 != j1) {
                            int dx2 = abs(path[i].first - path[j2].first);
                            int dy2 = abs(path[i].second - path[j2].second);
                            int det2 = (j2 - i) - (dx2 + dy2);
                            if (det2 >= MIN_IMPROVE) {
                                cands.push_back({det2, i, j2});
                            }
                        }
                    }
                }

                if (cands.empty()) continue;

                sort(cands.begin(), cands.end(), [&](const ShortcutCand &a, const ShortcutCand &b) {
                    if (a.detour != b.detour) return a.detour > b.detour;
                    if (a.i != b.i) return a.i < b.i;
                    return a.j < b.j;
                });

                int attempts = 0;
                for (const auto &cand : cands) {
                    if (attempts >= MAX_TRIES_PER_NET) break;
                    attempts++;

                    int i = cand.i;
                    int j = cand.j;
                    int old_len = j - i;

                    long long prev_overflow = total_overflow;
                    apply_path_segment_delta(path, i, j, -1, total_overflow);

                    Net tmp;
                    tmp.sx = path[i].first;
                    tmp.sy = path[i].second;
                    tmp.tx = path[j].first;
                    tmp.ty = path[j].second;

                    int manhattan = abs(tmp.sx - tmp.tx) + abs(tmp.sy - tmp.ty);
                    int margin = cand.detour / 2;
                    if (margin < WIN_PAD_MIN) margin = WIN_PAD_MIN;
                    if (margin > WIN_PAD_MAX) margin = WIN_PAD_MAX;
                    if (margin > manhattan) margin = manhattan;

                    int minx = min(tmp.sx, tmp.tx) - margin;
                    int maxx = max(tmp.sx, tmp.tx) + margin;
                    int miny = min(tmp.sy, tmp.ty) - margin;
                    int maxy = max(tmp.sy, tmp.ty) + margin;
                    if (minx < 0) minx = 0;
                    if (miny < 0) miny = 0;
                    if (maxx >= cols) maxx = cols - 1;
                    if (maxy >= rows) maxy = rows - 1;

                    auto new_path = route_path_cfg(tmp,
                                                   max_iter,
                                                   false,
                                                   true,
                                                   minx,
                                                   maxx,
                                                   miny,
                                                   maxy,
                                                   SC_WINDOW_PENALTY,
                                                   SC_PENALTY_SCALE,
                                                   nullptr,
                                                   nullptr,
                                                   nullptr,
                                                   nullptr,
                                                   0.0);

                    int new_len = path_wirelength(new_path);
                    bool accept = (new_len + MIN_IMPROVE <= old_len);
                    apply_path_delta(new_path, 1, total_overflow);

                    if (!accept || total_overflow > 0) {
                        apply_path_delta(new_path, -1, total_overflow);
                        apply_path_segment_delta(path, i, j, 1, total_overflow);
                        total_overflow = prev_overflow;
                        continue;
                    }

                    vector<pair<int, int>> merged;
                    merged.reserve(plen - old_len + new_len);
                    merged.insert(merged.end(), path.begin(), path.begin() + i);
                    merged.insert(merged.end(), new_path.begin(), new_path.end());
                    if (j + 1 < plen) {
                        merged.insert(merged.end(), path.begin() + j + 1, path.end());
                    }

                    path = std::move(merged);
                    improved = true;
                    break;
                }
            }
            if (!improved) break;
        }
    }


    bool simplified_any = false;
    for (auto &net : nets) {
        auto simp = simplify_path(net.path);
        if (simp.size() != net.path.size()) {
            net.path = std::move(simp);
            simplified_any = true;
        }
    }
    if (simplified_any) {
        rebuild_demands();
    }

    long long total_wirelength = 0;
    for (const auto &net : nets) {
        if (!net.path.empty()) {
            total_wirelength += (long long)net.path.size() - 1;
        }
    }

    ofstream out(argv[2]);
    if (!out) {
        cerr << "Failed to open output file\n";
        return 1;
    }

    out << "Wirelength " << total_wirelength << "\n";
    for (const auto &net : nets) {
        out << "Net " << net.name << "\n";
        const auto &pts = net.path;
        if (pts.size() < 2) continue;

        int sx = pts[0].first;
        int sy = pts[0].second;
        int dirx = pts[1].first - pts[0].first;
        int diry = pts[1].second - pts[0].second;

        for (size_t i = 1; i < pts.size(); ++i) {
            int ndx = pts[i].first - pts[i - 1].first;
            int ndy = pts[i].second - pts[i - 1].second;
            if (ndx != dirx || ndy != diry) {
                out << "Segment " << sx << " " << sy << " "
                    << pts[i - 1].first << " " << pts[i - 1].second << "\n";
                sx = pts[i - 1].first;
                sy = pts[i - 1].second;
                dirx = ndx;
                diry = ndy;
            }
        }
        out << "Segment " << sx << " " << sy << " "
            << pts.back().first << " " << pts.back().second << "\n";
    }

    return 0;
}
