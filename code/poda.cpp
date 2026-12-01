#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifndef PP
#define PP 11
#endif
constexpr int p = PP;
constexpr int KEEP = 128;
constexpr int KEY = 120;
constexpr int T0 = 11;
using Byte = std::uint8_t;

int inv(int a) { for (int b = 1; b < p; ++b) if (a * b % p == 1) return b; return 0; }

std::vector<int> bm(const Byte* s, int n) {
    std::vector<int> c(n + 1, 0), b(n + 1, 0), t;
    c[0] = b[0] = 1;
    int L = 0, m = 1, bb = 1;
    for (int i = 0; i < n; ++i) {
        int d = s[i];
        for (int j = 1; j <= L; ++j) d += c[j] * s[i - j];
        d %= p;
        if (!d) { ++m; continue; }
        int f = d * inv(bb) % p;
        if (2 * L <= i) {
            t = c;
            for (int j = m; j <= n; ++j) c[j] = ((c[j] - f * b[j - m]) % p + p) % p;
            L = i + 1 - L; b = t; bb = d; m = 1;
        } else {
            for (int j = m; j <= n; ++j) c[j] = ((c[j] - f * b[j - m]) % p + p) % p;
            ++m;
        }
    }
    c.resize(L + 1);
    return c;
}

std::vector<Byte> data;
std::size_t n;
const Byte* row(std::size_t i) { return data.data() + i * KEEP; }

std::vector<std::uint32_t> order_;
long find(const Byte* key) {
    std::size_t lo = 0, hi = n;
    while (lo < hi) {
        std::size_t mid = (lo + hi) / 2;
        int c = std::memcmp(row(order_[mid]), key, KEY);
        if (c < 0) lo = mid + 1; else hi = mid;
    }
    if (lo < n && std::memcmp(row(order_[lo]), key, KEY) == 0) return order_[lo];
    return -1;
}

void normalize(Byte* v, int len) {
    int a = inv(v[0]);
    for (int i = 0; i < len; ++i) v[i] = v[i] * a % p;
}

int main(int argc, char** argv) {
    for (int f = 1; f < argc; ++f) {
        std::FILE* in = std::fopen(argv[f], "rb");
        if (!in) { std::cerr << "cannot open " << argv[f] << "\n"; return 2; }
        std::fseek(in, 0, SEEK_END);
        long sz = std::ftell(in);
        std::fseek(in, 0, SEEK_SET);
        std::size_t old = data.size();
        data.resize(old + sz);
        if (std::fread(data.data() + old, 1, sz, in) != (std::size_t)sz) return 2;
        std::fclose(in);
    }
    n = data.size() / KEEP;
    std::cout << "candidates " << n << "\n";
    for (std::size_t i = 0; i < n; ++i) {
        if (row(i)[0] != 1) { std::cout << "u0 != 1 at " << i << "\n"; return 1; }
        for (int j = 0; j < KEEP; ++j) if (row(i)[j] == 0 || row(i)[j] >= p) { std::cout << "bad letter\n"; return 1; }
    }
    order_.resize(n);
    for (std::size_t i = 0; i < n; ++i) order_[i] = i;
    std::sort(order_.begin(), order_.end(), [](std::uint32_t a, std::uint32_t b) { return std::memcmp(row(a), row(b), KEY) < 0; });
    for (std::size_t i = 1; i < n; ++i)
        if (std::memcmp(row(order_[i - 1]), row(order_[i]), KEY) == 0) { std::cout << "duplicate key\n"; return 1; }
    std::cout << "keys distinct\n";

    std::vector<int> rec_len(n);
    std::vector<std::vector<int>> recs(n);
    int maxL = 0;
    for (std::size_t i = 0; i < n; ++i) {
        auto c = bm(row(i) + T0, KEEP - T0);
        int L = (int)c.size() - 1;
        if (L > 25 || c[L] == 0) { std::cout << "unexpected recurrence at " << i << " L " << L << "\n"; return 1; }
        maxL = std::max(maxL, L);
        recs[i] = std::move(c);
    }
    std::cout << "recurrences on [11,128): max order " << maxL << ", all invertible\n";

    std::vector<long> nxS(n), nxT(n);
    std::vector<Byte> tval(n);
    Byte buf[KEEP];
    long missS = 0, missT = 0, zeroT = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Byte* v = row(i);
        for (int j = 0; j < KEY; ++j) buf[j] = v[j + 1];
        normalize(buf, KEY);
        nxS[i] = find(buf);
        if (nxS[i] < 0) ++missS;
        for (int j = 0; j < KEY; ++j) buf[j] = (v[j + 1] - v[j] + p) % p;
        tval[i] = buf[0];
        if (buf[0] == 0) { nxT[i] = -1; ++zeroT; continue; }
        normalize(buf, KEY);
        nxT[i] = find(buf);
        if (nxT[i] < 0) ++missT;
    }
    std::cout << "initial: S missing " << missS << ", T missing " << missT << ", T zero " << zeroT << "\n";

    std::vector<char> alive(n, 1);
    std::size_t nalive = n;
    for (int it = 1;; ++it) {
        std::size_t killed = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (!alive[i]) continue;
            if (nxS[i] < 0 || nxT[i] < 0 || !alive[nxS[i]] || !alive[nxT[i]]) { alive[i] = 0; ++killed; }
        }
        nalive -= killed;
        std::cout << "iteration " << it << ": removed " << killed << ", remaining " << nalive << "\n";
        if (!killed) break;
    }
    std::cout << "|X_p with u0=1| = " << nalive << "   |X_p| = " << nalive * (p - 1) << "\n";

    std::vector<int> period(n, 0), pre(n, 0);
    std::map<int, long> per_hist, pre_hist;
    std::map<std::pair<int, int>, long> per_pre;
    std::vector<Byte> s;
    for (std::size_t i = 0; i < n; ++i) {
        if (!alive[i]) continue;
        const auto& c = recs[i];
        int L = (int)c.size() - 1;
        s.assign(row(i), row(i) + KEEP);
        int P = 0;
        for (int q = 1; q < 2000000; ++q) {
            while ((int)s.size() < T0 + q + L) {
                int m = s.size();
                int v = 0;
                for (int j = 1; j <= L; ++j) v += c[j] * s[m - j];
                s.push_back((Byte)((p - v % p) % p));
            }
            if (std::memcmp(s.data() + T0, s.data() + T0 + q, L) == 0) { P = q; break; }
        }
        if (!P) { std::cout << "period not found\n"; return 1; }
        while ((int)s.size() < T0 + P + KEEP) {
            int m = s.size(), v = 0;
            for (int j = 1; j <= L; ++j) v += c[j] * s[m - j];
            s.push_back((Byte)((p - v % p) % p));
        }
        for (int j = 0; j < KEEP - T0; ++j) if (s[T0 + j] != s[T0 + j + P]) { std::cout << "period check failed\n"; return 1; }
        int t = T0;
        while (t > 0 && s[t - 1] == s[t - 1 + P]) --t;
        period[i] = P; pre[i] = t;
        ++per_hist[P]; ++pre_hist[t]; ++per_pre[{P, t}];
    }
    std::cout << "minimal periods (u0=1 counts; multiply by p-1):\n";
    for (auto& [P, c] : per_hist) std::cout << "  period " << P << " " << c << "\n";
    std::cout << "preperiods:\n";
    for (auto& [t, c] : pre_hist) std::cout << "  preperiod " << t << " " << c << "\n";

    std::vector<int> color(n, 0), cyc(n, -1), pos(n, -1), cyclen_of(n, 0);
    int ncyc = 0;
    std::vector<long> stack;
    for (std::size_t i = 0; i < n; ++i) {
        if (!alive[i] || color[i]) continue;
        stack.clear();
        long x = i;
        while (alive[x] && color[x] == 0) { color[x] = 1; stack.push_back(x); x = nxS[x]; }
        if (color[x] == 1) {
            std::size_t k = std::find(stack.begin(), stack.end(), x) - stack.begin();
            int len = stack.size() - k;
            for (std::size_t r = k; r < stack.size(); ++r) { cyc[stack[r]] = ncyc; pos[stack[r]] = r - k; cyclen_of[stack[r]] = len; }
            ++ncyc;
        }
        for (long y : stack) color[y] = 2;
    }
    long pure = 0, pure_check = 0, shift = 0;
    std::map<int, long> pure_per, shift_per;
    std::map<std::tuple<int, int, int>, long> shift_cj;
    for (std::size_t i = 0; i < n; ++i) {
        if (!alive[i]) continue;
        if (pre[i] == 0) ++pure_check;
        if (cyc[i] < 0) continue;
        ++pure; ++pure_per[period[i]];
        if (pre[i] != 0) { std::cout << "cycle but not pure\n"; return 1; }
        long y = nxT[i];
        if (cyc[y] == cyc[i]) {
            ++shift; ++shift_per[period[i]];
            int m = cyclen_of[i];
            int j = ((pos[y] - pos[i]) % m + m) % m;
            const Byte* v = row(i);
            std::vector<Byte> sq(v, v + KEEP);
            while ((int)sq.size() <= j + 1) {
                const auto& c = recs[i];
                int L = c.size() - 1, mm = sq.size(), vv = 0;
                for (int q = 1; q <= L; ++q) vv += c[q] * sq[mm - q];
                sq.push_back((Byte)((p - vv % p) % p));
            }
            int cc = tval[i] * inv(sq[j]) % p;
            ++shift_cj[{period[i], cc, j}];
        }
    }
    std::cout << "purely periodic (on an S-cycle): " << pure << " (preperiod 0 count " << pure_check << ")\n";
    std::cout << "S-cycles: " << ncyc << "\n";
    std::cout << "pure by period / shift type:\n";
    for (auto& [P, c] : pure_per) std::cout << "  period " << P << " pure " << c << " shift " << shift_per[P] << "\n";
    std::cout << "shift type (period, c, minimal j): count\n";
    for (auto& [k, c] : shift_cj) std::cout << "  " << std::get<0>(k) << " " << std::get<1>(k) << " " << std::get<2>(k) << " " << c << "\n";

    std::map<int, std::map<std::vector<int>, long>> polys;
    for (std::size_t i = 0; i < n; ++i)
        if (alive[i] && pre[i] == 0) ++polys[period[i]][recs[i]];
    std::FILE* out = std::fopen("polinomios.txt", "w");
    for (auto& [P, mp] : polys) {
        std::vector<std::pair<long, std::vector<int>>> v;
        for (auto& [c, k] : mp) v.push_back({k, c});
        std::sort(v.rbegin(), v.rend());
        std::fprintf(out, "period %d distinct %zu\n", P, v.size());
        for (std::size_t r = 0; r < std::min<std::size_t>(4, v.size()); ++r) {
            std::fprintf(out, "  %ld :", v[r].first);
            for (int x : v[r].second) std::fprintf(out, " %d", x);
            std::fprintf(out, "\n");
        }
    }
    std::fclose(out);

    std::FILE* lst = std::fopen("X11.bin", "wb");
    for (std::size_t i = 0; i < n; ++i) if (alive[i]) std::fwrite(row(i), 1, KEEP, lst);
    std::fclose(lst);
    std::cout << "done\n";
}
