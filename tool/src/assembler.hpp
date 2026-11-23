#pragma once
#include "types.hpp"
#include "pairhmm.hpp"

#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <numeric>

namespace helix {

struct WindowRead {
    std::string seq;
    std::vector<uint8_t> qual;
    int32_t approx_offset = 0; // expected 0-based start inside window
    int32_t ref_beg = 0;       // 0-based genomic start covered by this slice
    int32_t ref_end = 0;       // 0-based genomic end (exclusive) covered by this slice
    uint8_t mapq = 60;
    uint8_t hp = 0;
    bool is_rev = false;
    bool spans_full = false;
    bool has_soft_clip = false;
    float weight = 1.0f;       // 0.5 for unstitched overlapping mate, 1.0 otherwise
    float mean_bq = 30.0f;
    int32_t read_cycle_mean = 75;
    int16_t as_minus_xs = 100;
};

// ============================================================================
// Local de Bruijn Graph Assembler (for Illumina soft-clip & indel rescue)
// ============================================================================
struct LocalDBGAssembler {
    struct PathCand {
        std::string seq;
        double score;
    };

    static bool has_repeated_kmer(const std::string& s, int k) {
        if (static_cast<int>(s.size()) < k) return true;
        std::unordered_set<std::string_view> seen;
        seen.reserve(s.size());
        for (size_t i = 0; i + k <= s.size(); ++i) {
            std::string_view sv(s.data() + i, k);
            if (!seen.insert(sv).second) return true;
        }
        return false;
    }

    static std::vector<std::string> assemble(
        const std::string& ref_slice,
        const std::vector<std::string>& read_seqs,
        const std::vector<std::vector<uint8_t>>& read_quals,
        int min_edge_weight,
        int max_paths = 8
    ) {
        std::vector<std::string> results;
        int R = static_cast<int>(ref_slice.size());
        if (R < 25) return results;

        // Try increasing k-mer sizes until reference has unique source/sink and minimal cycles
        static constexpr int KS[4] = {21, 31, 41, 55};
        int chosen_k = -1;
        for (int k : KS) {
            if (k + 4 >= R) break;
            if (!has_repeated_kmer(ref_slice, k)) {
                chosen_k = k;
                break;
            }
        }
        if (chosen_k < 0) {
            // Fall back to largest k that fits cleanly
            for (int i = 3; i >= 0; --i) {
                if (KS[i] + 4 < R) { chosen_k = KS[i]; break; }
            }
        }
        if (chosen_k < 0) return results;

        const int K = chosen_k;
        const int KM1 = K - 1;

        // Map (K-1)-mer string -> node id
        std::unordered_map<std::string, int> node_id;
        std::vector<std::string> node_str;
        // Adjacency list: edges[u] = array of 4 (A,C,G,T) target node ids (-1 if none) + weights
        struct OutEdges {
            int to[4] = {-1, -1, -1, -1};
            int wt[4] = {0, 0, 0, 0};
            bool is_ref[4] = {false, false, false, false};
        };
        std::vector<OutEdges> adj;

        auto get_node = [&](const std::string& s) -> int {
            auto it = node_id.find(s);
            if (it != node_id.end()) return it->second;
            int id = static_cast<int>(node_str.size());
            node_id.emplace(s, id);
            node_str.push_back(s);
            adj.emplace_back();
            return id;
        };

        auto add_seq = [&](const std::string& s, const std::vector<uint8_t>* q, bool is_ref) {
            if (static_cast<int>(s.size()) < K) return;
            // Walk valid A/C/G/T runs with good base quality
            int run_start = 0;
            int n = static_cast<int>(s.size());
            for (int i = 0; i <= n; ++i) {
                bool ok = (i < n) && (base_to_idx(s[i]) < 4) && (!q || (*q)[i] >= 15);
                if (!ok) {
                    if (i - run_start >= K) {
                        int u = get_node(s.substr(run_start, KM1));
                        for (int p = run_start + KM1; p < i; ++p) {
                            uint8_t b = base_to_idx(s[p]);
                            int v = get_node(s.substr(p - KM1 + 1, KM1));
                            adj[u].to[b] = v;
                            if (is_ref) {
                                adj[u].is_ref[b] = true;
                            } else {
                                adj[u].wt[b] += 1;
                            }
                            u = v;
                        }
                    }
                    run_start = i + 1;
                }
            }
        };

        add_seq(ref_slice, nullptr, true);
        for (size_t i = 0; i < read_seqs.size(); ++i) {
            add_seq(read_seqs[i], &read_quals[i], false);
        }

        auto it_src = node_id.find(ref_slice.substr(0, KM1));
        auto it_snk = node_id.find(ref_slice.substr(R - KM1, KM1));
        if (it_src == node_id.end() || it_snk == node_id.end()) return results;
        int src = it_src->second;
        int snk = it_snk->second;

        // Bounded DFS from src to snk following high-weight + reference edges
        int max_len = R + 65;
        int min_len = std::max(KM1, R - 65);
        std::vector<uint8_t> on_path(node_str.size(), 0);
        std::string cur = node_str[src];
        cur.reserve(max_len + 4);
        std::vector<PathCand> cands;
        int nodes_visited = 0;
        constexpr int MAX_DFS_VISITS = 8000;

        auto dfs = [&](auto& self, int u, double min_nonref_wt, double sum_wt, int nonref_steps) -> void {
            if (nodes_visited >= MAX_DFS_VISITS || static_cast<int>(cands.size()) >= max_paths * 3) return;
            ++nodes_visited;
            if (u == snk && static_cast<int>(cur.size()) >= min_len) {
                double sc = (nonref_steps > 0) ? (min_nonref_wt * 100.0 + sum_wt / std::max(1, static_cast<int>(cur.size()))) : 1e6;
                cands.push_back({cur, sc});
                return;
            }
            if (static_cast<int>(cur.size()) >= max_len) return;

            // Collect valid outgoing edges, sort by weight desc
            int order[4] = {0, 1, 2, 3};
            int n_out = 0;
            int valid[4];
            for (int b : order) {
                int v = adj[u].to[b];
                if (v < 0 || on_path[v]) continue;
                if (!adj[u].is_ref[b] && adj[u].wt[b] < min_edge_weight) continue;
                valid[n_out++] = b;
            }
            for (int a = 1; a < n_out; ++a) {
                int key = valid[a];
                int b = a - 1;
                while (b >= 0 && (adj[u].wt[valid[b]] < adj[u].wt[key] ||
                       (adj[u].wt[valid[b]] == adj[u].wt[key] && !adj[u].is_ref[valid[b]] && adj[u].is_ref[key]))) {
                    valid[b + 1] = valid[b];
                    --b;
                }
                valid[b + 1] = key;
            }

            for (int idx = 0; idx < n_out; ++idx) {
                int b = valid[idx];
                int v = adj[u].to[b];
                on_path[v] = 1;
                cur.push_back(idx_to_base(static_cast<uint8_t>(b)));
                double next_min = min_nonref_wt;
                int next_nr = nonref_steps;
                if (!adj[u].is_ref[b]) {
                    next_min = std::min(next_min, static_cast<double>(adj[u].wt[b]));
                    ++next_nr;
                }
                self(self, v, next_min, sum_wt + adj[u].wt[b], next_nr);
                cur.pop_back();
                on_path[v] = 0;
            }
        };

        on_path[src] = 1;
        dfs(dfs, src, 1e9, 0.0, 0);

        std::sort(cands.begin(), cands.end(), [](const PathCand& a, const PathCand& b) {
            return a.score > b.score;
        });
        std::unordered_set<std::string> uniq;
        for (const auto& c : cands) {
            if (c.seq == ref_slice) continue;
            if (uniq.insert(c.seq).second) {
                results.push_back(c.seq);
                if (static_cast<int>(results.size()) >= max_paths) break;
            }
        }
        return results;
    }
};

// ============================================================================
// Fast Partial Order Alignment (POA) Consensus (Lee 2002 Heaviest Bundle)
// Used for PacBio HiFi & ONT long-read haplotype-partitioned window consensus!
// ============================================================================
struct SimplePOA {
    struct Node {
        char base;
        int weight = 0;
        int aligned_to = -1; // ring of mismatch-aligned nodes (for consensus column grouping)
        std::vector<int> in_edges;
        std::vector<int> out_edges;
    };

    std::vector<Node> nodes;
    std::vector<int> topo;     // topological ordering of node ids
    std::vector<int> topo_pos; // inverse map: node_id -> position in topo
    bool topo_dirty = false;

    void init_from_seq(const std::string& seq, int init_wt) {
        nodes.clear();
        topo.clear();
        topo_pos.clear();
        topo_dirty = false;
        nodes.reserve(seq.size() * 2 + 32);
        for (size_t i = 0; i < seq.size(); ++i) {
            Node nd;
            nd.base = seq[i];
            nd.weight = init_wt;
            if (i > 0) nd.in_edges.push_back(static_cast<int>(i - 1));
            if (i + 1 < seq.size()) nd.out_edges.push_back(static_cast<int>(i + 1));
            nodes.push_back(std::move(nd));
            topo.push_back(static_cast<int>(i));
            topo_pos.push_back(static_cast<int>(i));
        }
    }

    void add_edge_unique(int u, int v) {
        if (u == v) return;
        for (int x : nodes[u].out_edges) if (x == v) return;
        nodes[u].out_edges.push_back(v);
        nodes[v].in_edges.push_back(u);
        if (u >= static_cast<int>(topo_pos.size()) || v >= static_cast<int>(topo_pos.size()) ||
            topo_pos[static_cast<size_t>(u)] < 0 || topo_pos[static_cast<size_t>(v)] < 0 ||
            topo_pos[static_cast<size_t>(u)] >= topo_pos[static_cast<size_t>(v)]) {
            topo_dirty = true;
        }
    }

    bool can_reach(int src, int dst) const {
        if (src == dst) return true;
        if (!topo_dirty &&
            src < static_cast<int>(topo_pos.size()) && dst < static_cast<int>(topo_pos.size()) &&
            topo_pos[static_cast<size_t>(src)] >= 0 && topo_pos[static_cast<size_t>(dst)] >= 0 &&
            topo_pos[static_cast<size_t>(src)] > topo_pos[static_cast<size_t>(dst)]) {
            return false;
        }
        int N = static_cast<int>(nodes.size());
        std::vector<uint8_t> vis(N, 0);
        std::vector<int> st;
        st.push_back(src);
        vis[src] = 1;
        while (!st.empty()) {
            int u = st.back();
            st.pop_back();
            for (int v : nodes[u].out_edges) {
                if (v == dst) return true;
                if (!vis[v]) {
                    vis[v] = 1;
                    st.push_back(v);
                }
            }
        }
        return false;
    }

    void recompute_topo() {
        int N = static_cast<int>(nodes.size());
        std::vector<int> indeg(N, 0);
        for (int u = 0; u < N; ++u) indeg[u] = static_cast<int>(nodes[u].in_edges.size());
        topo.clear();
        topo.reserve(N);
        std::vector<int> q;
        q.reserve(N);
        for (int u = 0; u < N; ++u) if (indeg[u] == 0) q.push_back(u);
        size_t head = 0;
        while (head < q.size()) {
            int u = q[head++];
            topo.push_back(u);
            for (int v : nodes[u].out_edges) {
                if (--indeg[v] == 0) q.push_back(v);
            }
        }
        topo_pos.assign(static_cast<size_t>(N), -1);
        for (int i = 0; i < static_cast<int>(topo.size()); ++i) {
            topo_pos[static_cast<size_t>(topo[static_cast<size_t>(i)])] = i;
        }
        topo_dirty = false;
    }

    // Align one read sequence globally to the POA DAG and fold it in.
    void add_sequence(const std::string& seq, int wt = 1) {
        int L = static_cast<int>(seq.size());
        int N = static_cast<int>(nodes.size());
        if (L == 0) return;
        if (N == 0) { init_from_seq(seq, wt); return; }

        // Global linear-gap POA DP (match +4, mismatch -4, gap -5)
        constexpr int MATCH = 4;
        constexpr int MISMATCH = -4;
        constexpr int GAP = -5;
        constexpr int NEG_INF = -100000000;

        int cols = L + 1;
        // Row 0 = virtual start before all nodes; row r (1..N) = topo[r-1]
        std::vector<int> node_to_row(N, 0);
        for (int r = 0; r < N; ++r) node_to_row[topo[r]] = r + 1;

        std::vector<int> dp((N + 1) * cols, NEG_INF);
        std::vector<int> bt_row((N + 1) * cols, -1); // prev row (0..N)
        std::vector<uint8_t> bt_op((N + 1) * cols, 0); // 0=diag(match/mm), 1=ins(seq), 2=del(dag)

        dp[0] = 0;
        for (int j = 1; j <= L; ++j) {
            dp[j] = j * GAP;
            bt_row[j] = 0;
            bt_op[j] = 1;
        }

        for (int r = 1; r <= N; ++r) {
            int u = topo[r - 1];
            char nb = nodes[u].base;
            int row_off = r * cols;

            // Column 0: deletion from predecessors
            if (nodes[u].in_edges.empty()) {
                dp[row_off] = GAP;
                bt_row[row_off] = 0;
                bt_op[row_off] = 2;
            } else {
                int best = NEG_INF, br = 0;
                for (int p : nodes[u].in_edges) {
                    int pr = node_to_row[p];
                    int v = dp[pr * cols] + GAP;
                    if (v > best) { best = v; br = pr; }
                }
                dp[row_off] = best;
                bt_row[row_off] = br;
                bt_op[row_off] = 2;
            }

            for (int j = 1; j <= L; ++j) {
                int sub = (nb == seq[j - 1]) ? MATCH : MISMATCH;
                int best = NEG_INF;
                int br = 0;
                uint8_t bop = 0;

                // Diagonal and Deletion from DAG predecessors
                if (nodes[u].in_edges.empty()) {
                    int d_sc = dp[j - 1] + sub;
                    if (d_sc > best) { best = d_sc; br = 0; bop = 0; }
                    int del_sc = dp[j] + GAP;
                    if (del_sc > best) { best = del_sc; br = 0; bop = 2; }
                } else {
                    for (int p : nodes[u].in_edges) {
                        int pr = node_to_row[p];
                        int d_sc = dp[pr * cols + (j - 1)] + sub;
                        if (d_sc > best) { best = d_sc; br = pr; bop = 0; }
                        int del_sc = dp[pr * cols + j] + GAP;
                        if (del_sc > best) { best = del_sc; br = pr; bop = 2; }
                    }
                }
                // Insertion in seq (same DAG row, j-1 -> j)
                int ins_sc = dp[row_off + (j - 1)] + GAP;
                if (ins_sc > best) { best = ins_sc; br = r; bop = 1; }

                dp[row_off + j] = best;
                bt_row[row_off + j] = br;
                bt_op[row_off + j] = bop;
            }
        }

        // Best end among sink nodes (out_edges.empty()) at column L
        int best_end = NEG_INF;
        int cur_r = N;
        for (int r = 1; r <= N; ++r) {
            int u = topo[r - 1];
            if (nodes[u].out_edges.empty() && dp[r * cols + L] > best_end) {
                best_end = dp[r * cols + L];
                cur_r = r;
            }
        }

        // Backtrace sequence positions 0..L-1 -> aligned node id (or -1 if insertion)
        std::vector<int> seq_to_node(L, -1);
        int j = L;
        while (cur_r > 0 || j > 0) {
            int idx = cur_r * cols + j;
            uint8_t op = bt_op[idx];
            int pr = bt_row[idx];
            if (op == 0) {
                seq_to_node[j - 1] = topo[cur_r - 1];
                cur_r = pr;
                --j;
            } else if (op == 1) {
                seq_to_node[j - 1] = -1;
                --j;
            } else {
                cur_r = pr;
            }
        }

        // Merge sequence into DAG
        int prev_node = -1;
        bool added_new = false;
        for (int k = 0; k < L; ++k) {
            char b = seq[k];
            int aligned = seq_to_node[k];
            int chosen = -1;
            if (aligned >= 0) {
                if (nodes[aligned].base == b) {
                    chosen = aligned;
                } else {
                    // Check mismatch ring for an existing node with base b
                    int ring = nodes[aligned].aligned_to;
                    while (ring >= 0 && ring != aligned) {
                        if (nodes[ring].base == b) { chosen = ring; break; }
                        ring = nodes[ring].aligned_to;
                    }
                    // Ensure reusing ring node cannot create a cycle
                    if (chosen >= 0 && prev_node >= 0 && can_reach(chosen, prev_node)) {
                        chosen = -1;
                    }
                    if (chosen < 0) {
                        chosen = static_cast<int>(nodes.size());
                        Node nd;
                        nd.base = b;
                        nd.weight = 0;
                        // Insert into mismatch ring
                        if (nodes[aligned].aligned_to < 0) {
                            nodes[aligned].aligned_to = chosen;
                            nd.aligned_to = aligned;
                        } else {
                            nd.aligned_to = nodes[aligned].aligned_to;
                            nodes[aligned].aligned_to = chosen;
                        }
                        nodes.push_back(std::move(nd));
                        added_new = true;
                    }
                }
            } else {
                chosen = static_cast<int>(nodes.size());
                Node nd;
                nd.base = b;
                nd.weight = 0;
                nodes.push_back(std::move(nd));
                added_new = true;
            }
            if (prev_node >= 0 && can_reach(chosen, prev_node)) {
                // Safety fallback to preserve DAG invariant
                chosen = static_cast<int>(nodes.size());
                Node nd;
                nd.base = b;
                nd.weight = 0;
                nodes.push_back(std::move(nd));
                added_new = true;
            }
            nodes[chosen].weight += wt;
            if (prev_node >= 0) {
                add_edge_unique(prev_node, chosen);
            }
            prev_node = chosen;
        }
        if (added_new || topo_dirty) recompute_topo();
    }

    // Extract consensus via heaviest-path DP using column coverage (u.weight + col_cov - total_reads)
    std::string consensus(int total_reads_hint = 1) const {
        int N = static_cast<int>(nodes.size());
        if (N == 0) return "";
        int max_w = total_reads_hint;
        for (const auto& nd : nodes) if (nd.weight > max_w) max_w = nd.weight;
        double total_reads = static_cast<double>(max_w);

        std::vector<double> best(N, -1e18);
        std::vector<int> prev(N, -1);

        for (int u : topo) {
            int col_cov = nodes[u].weight;
            int ring = nodes[u].aligned_to;
            while (ring >= 0 && ring != u) {
                col_cov += nodes[ring].weight;
                ring = nodes[ring].aligned_to;
            }
            double node_val = static_cast<double>(nodes[u].weight + col_cov) - total_reads;
            if (nodes[u].in_edges.empty()) {
                best[u] = node_val;
                prev[u] = -1;
            } else {
                double b = -1e18;
                int pbest = -1;
                for (int p : nodes[u].in_edges) {
                    if (best[p] > b) {
                        b = best[p];
                        pbest = p;
                    }
                }
                if (pbest >= 0) {
                    best[u] = b + node_val;
                    prev[u] = pbest;
                }
            }
        }

        double best_sink = -1e18;
        int cur = -1;
        for (int u : topo) {
            if (nodes[u].out_edges.empty() && best[u] > best_sink) {
                best_sink = best[u];
                cur = u;
            }
        }
        std::string out;
        while (cur >= 0) {
            out.push_back(nodes[cur].base);
            cur = prev[cur];
        }
        std::reverse(out.begin(), out.end());
        return out;
    }

    // Convenience helper: compute consensus from a list of read substrings (caps at 25 reads for speed)
    static std::string build_consensus(const std::vector<std::string>& seqs, const std::string& ref_fallback) {
        if (seqs.empty()) return ref_fallback;
        if (seqs.size() == 1) return seqs[0];

        // Fast path: check if an exact string has >= 45% majority
        std::unordered_map<std::string, int> counts;
        counts.reserve(seqs.size());
        int best_cnt = 0;
        std::string best_str;
        for (const auto& s : seqs) {
            int c = ++counts[s];
            if (c > best_cnt) { best_cnt = c; best_str = s; }
        }
        if (best_cnt * 2 >= static_cast<int>(seqs.size()) && best_cnt >= 2) {
            return best_str;
        }

        // Order sequences: start with median-length / most frequent string to give clean backbone
        std::vector<size_t> order(seqs.size());
        std::iota(order.begin(), order.end(), 0);
        std::vector<size_t> lens(seqs.size());
        for (size_t i = 0; i < seqs.size(); ++i) lens[i] = seqs[i].size();
        std::sort(lens.begin(), lens.end());
        size_t med_len = lens[lens.size() / 2];

        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            int ca = counts[seqs[a]], cb = counts[seqs[b]];
            if (ca != cb) return ca > cb;
            size_t da = (seqs[a].size() > med_len) ? (seqs[a].size() - med_len) : (med_len - seqs[a].size());
            size_t db = (seqs[b].size() > med_len) ? (seqs[b].size() - med_len) : (med_len - seqs[b].size());
            return da < db;
        });

        SimplePOA poa;
        size_t limit = std::min<size_t>(seqs.size(), 25);
        poa.init_from_seq(seqs[order[0]], 1);
        for (size_t i = 1; i < limit; ++i) {
            poa.add_sequence(seqs[order[i]], 1);
        }
        std::string cons = poa.consensus(static_cast<int>(limit));
        return cons.empty() ? best_str : cons;
    }
};

} // namespace helix
