#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::FILE* dump = nullptr;
constexpr int KEEP = 128;
#ifndef PP
#define PP 11
#endif
constexpr int p = PP;
constexpr int max_n = 1200;
constexpr unsigned full_mask = (1u << p) - 1;
using Byte = std::uint8_t;
using Count = std::uint64_t;
using Row = std::array<Byte, max_n + 1>;
struct Recurrence {
    int length;
    std::vector<int> lag;
};
int residue(int x) { return (x % p + p) % p; }

Recurrence berlekamp_massey(const Byte* data, int length) {
    std::array<int, p> inv{};
    for (int a = 1; a < p; ++a) for (int b = 1; b < p; ++b) if (a*b % p == 1) inv[a] = b;
    std::vector<int> c(length+1), b(length+1);
    c[0] = b[0] = 1;
    int order = 0, distance = 1, previous = 1;
    for (int i = 0; i < length; ++i) {
        int error = data[i];
        for (int j = 1; j <= order; ++j) error += c[j]*data[i-j];
        error %= p;
        if (error == 0) { ++distance; continue; }
        bool grow = 2*order <= i;
        std::vector<int> saved;
        if (grow) saved = c;
        int factor = error*inv[previous] % p;
        for (int j = distance; j <= length; ++j)
            c[j] = residue(c[j]-factor*b[j-distance]);
        if (grow) {
            order = i+1-order;
            b.swap(saved);
            previous = error;
            distance = 1;
        } else ++distance;
    }
    c.resize(order+1);
    return {order, std::move(c)};
}

int recurrence_preperiod(const Row& word, int tau, int end, const Recurrence& rec) {
    int degree = rec.length;
    while (degree && !rec.lag[degree]) --degree;
    for (int i = end-1; i >= degree; --i) {
        int error = word[i];
        for (int j = 1; j <= degree; ++j) error += rec.lag[j]*word[i-j];
        if (error % p) {
            if (i >= tau+rec.length) throw std::logic_error("failed recurrence");
            return i-degree+1;
        }
    }
    return 0;
}

struct Search {
    int n, end, tau, split, modulus, id;
    Row word{};
    std::array<Row, max_n+1> diagonal{}, forbidden{};
    Count roots = 0, selected = 0, nodes = 0, leaves = 0, prefixes = 0;
    Count extending_prefixes = 0, next_leaves = 0, failed_bm = 0;
    Count noninvertible = 0, delayed = 0;
    int max_order = 0, max_preperiod = 0;
    std::array<Count, max_n+1> order_hist{}, preperiod_hist{};

    unsigned extensions(int size) {
        auto& f = forbidden[size];
        unsigned mask = 1;
        f[0] = 0;
        for (int step = 1; step <= size; step *= p) {
            const auto& old = diagonal[size-step];
            int last = std::min(p*step-1, size);
            for (int k = step; k <= last; ++k) {
                int v = f[k-step]+old[k-step];
                if (v >= p) v -= p;
                f[k] = static_cast<Byte>(v);
                mask |= 1u << v;
                if (mask == full_mask) return 0;
            }
        }
        return full_mask ^ mask;
    }

    void append(int size, unsigned x) {
        word[size] = static_cast<Byte>(x);
        auto& row = diagonal[size];
        const auto& f = forbidden[size];
        for (int k = 0; k <= size; ++k) {
            int v = static_cast<int>(x)-f[k];
            row[k] = static_cast<Byte>(v < 0 ? v+p : v);
        }
    }

    void walk(int size) {
        if (size == split && roots++ % modulus != static_cast<unsigned>(id)) return;
        if (size == split) ++selected;
        ++nodes;
        if (size == n) {
            ++leaves;
            next_leaves += std::popcount(extensions(size));
            return;
        }
        Count before = leaves, before_next = next_leaves;
        unsigned allowed = extensions(size);
        while (allowed) {
            unsigned x = std::countr_zero(allowed);
            allowed &= allowed-1;
            append(size, x);
            walk(size+1);
        }
        if (size == end && leaves != before) {
            ++prefixes;
            std::fwrite(word.data(), 1, KEEP, dump);
            if (next_leaves != before_next) ++extending_prefixes;
            auto rec = berlekamp_massey(word.data()+tau, end-tau);
            ++order_hist[rec.length];
            max_order = std::max(max_order, rec.length);
            if (2*rec.length >= end-tau) { ++failed_bm; return; }
            if (rec.lag.back() == 0) ++noninvertible;
            int t = recurrence_preperiod(word, tau, end, rec);
            max_preperiod = std::max(max_preperiod, t);
            ++preperiod_hist[t];
            if (t > tau) ++delayed;
        }
    }
};

int parameter(const char* x) {
    std::size_t end;
    int value = std::stoi(x, &end);
    if (x[end] != '\0') throw std::invalid_argument("invalid integer");
    return value;
}
}

int main(int argc, char** argv) {
    if (argc != 8) {
        std::cerr << "usage: extraer N E tau split modulus id out\n";
        return 2;
    }
    static Search s{};
    try {
        s.n = parameter(argv[1]); s.end = s.n-parameter(argv[2]); s.tau = parameter(argv[3]);
        s.split = parameter(argv[4]); s.modulus = parameter(argv[5]); s.id = parameter(argv[6]);
        if (s.n < 2 || s.n > max_n || s.tau < 0 || s.tau >= s.end || s.end >= s.n ||
            s.split < 1 || s.split > s.end || s.modulus < 1 || s.id < 0 || s.id >= s.modulus)
            throw std::invalid_argument("invalid parameter range");
        dump = std::fopen(argv[7], "wb");
        if (!dump) throw std::runtime_error("cannot open output");
        s.word[0] = s.diagonal[0][0] = 1;
        const auto start = std::chrono::steady_clock::now();
        s.walk(1);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout << "p " << p << " N " << s.n << " E " << s.n-s.end << " tau " << s.tau
                  << " split " << s.split << " modulus " << s.modulus << " id " << s.id
                  << "\nroots " << s.roots << " selected " << s.selected << " nodes " << s.nodes
                  << "\nleaves " << s.leaves << " next_leaves " << s.next_leaves
                  << "\nprefixes " << s.prefixes << " extending_prefixes " << s.extending_prefixes
                  << " missing " << s.prefixes-s.extending_prefixes
                  << "\nfailed_bm " << s.failed_bm << " max_order " << s.max_order
                  << " noninvertible " << s.noninvertible << " max_preperiod " << s.max_preperiod
                  << " preperiod_above_tau " << s.delayed << "\n";
        for (int i = 0; i <= s.n; ++i)
            if (s.order_hist[i]) std::cout << "LC " << i << " " << s.order_hist[i] << "\n";
        for (int i = 0; i <= s.n; ++i)
            if (s.preperiod_hist[i]) std::cout << "preperiod " << i << " " << s.preperiod_hist[i] << "\n";
        std::cout << "seconds " << seconds << "\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 2;
    }
}
