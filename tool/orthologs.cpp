// Ortholog assignment from flat uncompressed tar proteomes.
//
// Pipeline (implemented from scratch):
//   1. Parse the tar archive and the .faa FASTA files inside it.
//   2. Generate candidate protein pairs with two complementary seeds:
//      at least two distinct shared 5-mers, or at least one shared
//      di-seed (two 3-mers at distance 4..8).
//   3. Score every candidate pair with a local affine-gap
//      Smith-Waterman alignment using a hand-designed substitution
//      matrix (no fitted / external matrix).
//   4. Cluster by a rank-and-threshold rule on the normalised score
//      score / min(len_i, len_j): keep an edge when it is among the
//      two best neighbours with norm >= 0.4, or among the three best
//      neighbours with norm >= 0.5. Connected components are the
//      orthogroups; proteins with no kept edge are singletons.
//
// Output is deterministic: candidates are sorted, alignment scores
// are stored per candidate index (parallel evaluation does not
// change results), neighbour ties break by protein index, and
// groups are emitted sorted by protein id.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct Protein {
    std::string id;
    std::string seq;
};

int aa_code(char c) {
    switch (c) {
        case 'A': return 0; case 'R': return 1; case 'N': return 2;
        case 'D': return 3; case 'C': return 4; case 'Q': return 5;
        case 'E': return 6; case 'G': return 7; case 'H': return 8;
        case 'I': return 9; case 'L': return 10; case 'K': return 11;
        case 'M': return 12; case 'F': return 13; case 'P': return 14;
        case 'S': return 15; case 'T': return 16; case 'W': return 17;
        case 'Y': return 18; case 'V': return 19;
        default: return 20;  // unknown / ambiguous residue
    }
}

// Hand-designed substitution matrix. Diagonal 4; close chemical
// analogues +1/+2; hydrophobic cross pairs 0; polar/charged cross
// pairs -1; most dissimilar pairs -2; unknown residues -2.
void build_substitution(int sub[21][21]) {
    for (int i = 0; i < 21; ++i)
        for (int j = 0; j < 21; ++j) sub[i][j] = -2;
    for (int i = 0; i < 21; ++i) sub[i][i] = 4;
    auto setpair = [&](int a, int b, int v) {
        sub[a][b] = v;
        sub[b][a] = v;
    };
    setpair(9, 10, 2); setpair(9, 19, 2); setpair(10, 19, 2);
    setpair(10, 12, 2); setpair(9, 12, 1); setpair(19, 12, 1);
    setpair(0, 19, 1); setpair(0, 9, 1); setpair(0, 10, 1);
    setpair(0, 12, 1);
    setpair(13, 18, 2); setpair(13, 17, 1); setpair(18, 17, 1);
    const int hyd[] = {0, 19, 9, 10, 12, 13, 17, 18};
    for (int a : hyd)
        for (int b : hyd)
            if (sub[a][b] == -2) sub[a][b] = 0;
    setpair(15, 16, 2); setpair(2, 5, 2);
    setpair(15, 2, 1); setpair(15, 5, 1);
    setpair(16, 2, 1); setpair(16, 5, 1);
    setpair(4, 15, 1); setpair(4, 16, 1); setpair(4, 0, 1);
    setpair(3, 6, 2); setpair(11, 1, 2);
    setpair(8, 11, 1); setpair(8, 1, 1);
    setpair(7, 0, 1); setpair(7, 15, 1);
    setpair(7, 14, 0); setpair(14, 0, 0);
    const int pol[] = {15, 16, 2, 5, 4};
    const int chg[] = {11, 1, 8, 3, 6};
    for (int a : pol)
        for (int b : chg)
            if (sub[a][b] == -2) sub[a][b] = -1;
    for (int a = 0; a < 20; ++a) {
        if (sub[7][a] == -2) sub[7][a] = -1;
        if (sub[14][a] == -2) sub[14][a] = -1;
    }
    for (int i = 0; i < 21; ++i) sub[i][20] = sub[20][i] = -2;
}

bool ends_with(const std::string &s, const std::string &suffix) {
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

std::string cstr_field(const char *p, std::size_t n) {
    std::size_t len = 0;
    while (len < n && p[len] != '\0') ++len;
    return std::string(p, len);
}

long long parse_octal(const char *p, std::size_t n) {
    long long value = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (p[i] == '\0' || p[i] == ' ') {
            if (p[i] == '\0') break;
            continue;
        }
        if (p[i] < '0' || p[i] > '7') break;
        value = value * 8 + (p[i] - '0');
    }
    return value;
}

void parse_fasta(const std::string &data, std::vector<Protein> &prots) {
    std::string id, seq;
    auto flush = [&]() {
        if (!id.empty()) prots.push_back({id, seq});
        id.clear();
        seq.clear();
    };
    std::size_t pos = 0;
    while (pos < data.size()) {
        std::size_t eol = data.find('\n', pos);
        if (eol == std::string::npos) eol = data.size();
        std::string line = data.substr(pos, eol - pos);
        pos = eol + 1;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            flush();
            std::string rest = line.substr(1);
            std::size_t sp = rest.find_first_of(" \t");
            id = (sp == std::string::npos) ? rest : rest.substr(0, sp);
        } else {
            for (char &ch : line)
                seq.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
        }
    }
    flush();
}

std::vector<Protein> read_tar(const std::string &path) {
    std::vector<Protein> prots;
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        std::cerr << "error: cannot open tar archive: " << path << "\n";
        std::exit(1);
    }
    std::string pending_longname;
    while (true) {
        char hdr[512];
        in.read(hdr, 512);
        if (in.gcount() < 512) break;
        if (hdr[0] == '\0') break;
        std::string name = cstr_field(hdr, 100);
        long long size = parse_octal(hdr + 124, 12);
        char typeflag = hdr[156];
        if (size < 0) size = 0;
        std::vector<char> data(static_cast<std::size_t>(size));
        if (size > 0) in.read(data.data(), size);
        long long pad = (512 - (size % 512)) % 512;
        if (pad > 0) in.seekg(pad, std::ios::cur);
        if (typeflag == 'L') {  // GNU long name for the next entry
            pending_longname.assign(data.data(), static_cast<std::size_t>(size));
            std::size_t nul = pending_longname.find('\0');
            if (nul != std::string::npos) pending_longname.resize(nul);
            continue;
        }
        if (!pending_longname.empty()) {
            name = pending_longname;
            pending_longname.clear();
        }
        if (typeflag != '0' && typeflag != '\0') continue;  // regular files only
        if (!ends_with(name, ".faa")) continue;
        parse_fasta(std::string(data.data(), static_cast<std::size_t>(size)), prots);
    }
    return prots;
}

// Local affine-gap Smith-Waterman (Gotoh). Returns the best score.
// Two-row DP: M (match/mismatch), Ix (gap in second sequence),
// Iy (gap in first sequence).
int sw_score(const std::vector<int> &A, const std::vector<int> &B,
             const int sub[21][21], int open_gap, int ext_gap) {
    const int n = static_cast<int>(A.size());
    const int m = static_cast<int>(B.size());
    if (n == 0 || m == 0) return 0;
    const int NEG = -1000000000;
    std::vector<int> M_prev(m + 1, 0), M_cur(m + 1, 0);
    std::vector<int> X_prev(m + 1, NEG), X_cur(m + 1, NEG);
    std::vector<int> Y_prev(m + 1, NEG), Y_cur(m + 1, NEG);
    int best = 0;
    for (int i = 1; i <= n; ++i) {
        M_cur[0] = 0;
        X_cur[0] = NEG;
        Y_cur[0] = NEG;
        const int ai = A[i - 1];
        for (int j = 1; j <= m; ++j) {
            int ix = std::max(M_prev[j] + open_gap, X_prev[j] + ext_gap);
            int iy = std::max(M_cur[j - 1] + open_gap, Y_cur[j - 1] + ext_gap);
            int v = M_prev[j - 1] + sub[ai][B[j - 1]];
            v = std::max(v, X_prev[j - 1] + sub[ai][B[j - 1]]);
            v = std::max(v, Y_prev[j - 1] + sub[ai][B[j - 1]]);
            if (v < 0) v = 0;
            X_cur[j] = ix;
            Y_cur[j] = iy;
            M_cur[j] = v;
            if (v > best) best = v;
        }
        M_prev.swap(M_cur);
        X_prev.swap(X_cur);
        Y_prev.swap(Y_cur);
    }
    return best;
}

struct DSU {
    std::vector<int> parent;
    explicit DSU(std::size_t n) : parent(n) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    int find(int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void unite(int a, int b) {
        int ra = find(a), rb = find(b);
        if (ra != rb) parent[rb] = ra;
    }
};

}  // namespace

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: orthologs <proteomes.tar> <out.tsv> <threads>\n";
        return 1;
    }
    const std::string tar_path = argv[1];
    const std::string out_path = argv[2];
    int threads = std::atoi(argv[3]);
    if (threads < 1) threads = 1;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif

    const int OPEN_GAP = -6;
    const int EXT_GAP = -1;
    int sub[21][21];
    build_substitution(sub);

    std::vector<Protein> prots = read_tar(tar_path);
    const int N = static_cast<int>(prots.size());
    if (N == 0) {
        std::ofstream out(out_path);
        return out.good() ? 0 : 1;
    }

    std::vector<std::vector<int>> enc(N);
    for (int i = 0; i < N; ++i) {
        enc[i].reserve(prots[i].seq.size());
        for (char c : prots[i].seq) enc[i].push_back(aa_code(c));
    }

    // ---- Candidate generation: distinct shared 5-mers (>= 2) ----
    std::vector<std::pair<int, int>> cand;
    {
        const int K = 5;
        std::vector<std::vector<int>> kmers(N);
        for (int i = 0; i < N; ++i) {
            std::unordered_set<int> seen;
            const std::string &s = prots[i].seq;
            for (std::size_t p = 0; p + K <= s.size(); ++p) {
                int code = 0;
                bool bad = false;
                for (int t = 0; t < K; ++t) {
                    int v = aa_code(s[p + t]);
                    if (v == 20) { bad = true; break; }
                    code = code * 20 + v;
                }
                if (!bad && seen.insert(code).second) kmers[i].push_back(code);
            }
        }
        std::unordered_map<int, std::vector<int>> index;
        index.reserve(400000);
        for (int i = 0; i < N; ++i)
            for (int code : kmers[i]) index[code].push_back(i);
        std::unordered_map<long long, int> pair_count;
        pair_count.reserve(200000);
        for (auto &kv : index) {
            const auto &v = kv.second;
            for (std::size_t a = 0; a < v.size(); ++a)
                for (std::size_t b = a + 1; b < v.size(); ++b)
                    ++pair_count[(static_cast<long long>(v[a]) << 32) |
                                 static_cast<unsigned int>(v[b])];
        }
        for (auto &kv : pair_count)
            if (kv.second >= 2)
                cand.emplace_back(static_cast<int>(kv.first >> 32),
                                  static_cast<int>(kv.first));
    }

    // ---- Di-seed candidates: two 3-mers at distance 4..8 ----
    {
        std::unordered_map<int, std::vector<int>> didx;
        didx.reserve(1000000);
        for (int i = 0; i < N; ++i) {
            const std::string &s = prots[i].seq;
            std::unordered_set<int> seen;
            for (std::size_t p = 0; p + 3 <= s.size(); ++p) {
                int c1 = 0;
                bool bad = false;
                for (int t = 0; t < 3; ++t) {
                    int v = aa_code(s[p + t]);
                    if (v == 20) { bad = true; break; }
                    c1 = c1 * 20 + v;
                }
                if (bad) continue;
                for (int d = 4; d <= 8; ++d) {
                    std::size_t q = p + static_cast<std::size_t>(d);
                    if (q + 3 > s.size()) break;
                    int c2 = 0;
                    bad = false;
                    for (int t = 0; t < 3; ++t) {
                        int v = aa_code(s[q + t]);
                        if (v == 20) { bad = true; break; }
                        c2 = c2 * 20 + v;
                    }
                    if (bad) continue;
                    int key = ((c1 * 8000 + c2) << 3) | (d - 4);
                    if (seen.insert(key).second) didx[key].push_back(i);
                }
            }
        }
        std::unordered_set<long long> cand_set;
        cand_set.reserve(cand.size() * 2 + 1024);
        for (auto &pr : cand)
            cand_set.insert((static_cast<long long>(pr.first) << 32) |
                            static_cast<unsigned int>(pr.second));
        for (auto &kv : didx) {
            const auto &v = kv.second;
            for (std::size_t a = 0; a < v.size(); ++a)
                for (std::size_t b = a + 1; b < v.size(); ++b) {
                    long long key = (static_cast<long long>(v[a]) << 32) |
                                    static_cast<unsigned int>(v[b]);
                    if (cand_set.insert(key).second)
                        cand.emplace_back(v[a], v[b]);
                }
        }
    }
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());

    // ---- Score candidates (parallel, per-index storage) ----
    std::vector<int> scores(cand.size(), 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (std::size_t idx = 0; idx < cand.size(); ++idx) {
        scores[idx] = sw_score(enc[cand[idx].first], enc[cand[idx].second],
                               sub, OPEN_GAP, EXT_GAP);
    }

    // ---- Rank-and-threshold clustering ----
    std::vector<std::vector<std::pair<double, int>>> adj(N);
    for (std::size_t idx = 0; idx < cand.size(); ++idx) {
        int i = cand[idx].first, j = cand[idx].second;
        double norm = static_cast<double>(scores[idx]) /
                      static_cast<double>(std::min(prots[i].seq.size(),
                                                   prots[j].seq.size()));
        adj[i].push_back({norm, j});
        adj[j].push_back({norm, i});
    }
    DSU dsu(N);
    for (int i = 0; i < N; ++i) {
        auto &neigh = adj[i];
        std::sort(neigh.begin(), neigh.end(),
                  [](const std::pair<double, int> &a,
                     const std::pair<double, int> &b) {
                      if (a.first != b.first) return a.first > b.first;
                      return a.second < b.second;
                  });
        for (std::size_t rank = 0; rank < neigh.size() && rank < 3; ++rank) {
            double norm = neigh[rank].first;
            if ((rank < 2 && norm >= 0.4) || (rank < 3 && norm >= 0.5))
                dsu.unite(i, neigh[rank].second);
        }
    }

    std::unordered_map<int, std::vector<int>> by_root;
    for (int i = 0; i < N; ++i) by_root[dsu.find(i)].push_back(i);
    std::vector<std::vector<int>> groups;
    groups.reserve(by_root.size());
    for (auto &kv : by_root) {
        auto &members = kv.second;
        std::sort(members.begin(), members.end(),
                  [&](int a, int b) { return prots[a].id < prots[b].id; });
        groups.push_back(std::move(members));
    }
    std::sort(groups.begin(), groups.end(),
              [&](const std::vector<int> &a, const std::vector<int> &b) {
                  return prots[a.front()].id < prots[b.front()].id;
              });

    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "error: cannot write output: " << out_path << "\n";
        return 1;
    }
    for (std::size_t g = 0; g < groups.size(); ++g)
        for (int idx : groups[g])
            out << 'G' << g << '\t' << prots[idx].id << '\n';
    return out.good() ? 0 : 1;
}
