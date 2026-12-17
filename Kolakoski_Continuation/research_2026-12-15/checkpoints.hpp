#pragma once

// Sparse high-level cuts and a literal stream of their expanded digits.
// See long_scan.cpp for the writer of this CSV.
#include "stream.hpp"

#include <algorithm>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace kola {

struct Cut { u64 ordinal, position, phase; };

struct Index {
    int height = 0;
    std::vector<Cut> cuts;
    std::vector<u64> word;

    Index(const char* file, u64 end, bool driver_end = false, bool store_driver = true) {
        std::ifstream f(file);
        std::string header;
        if (!std::getline(f, header) || header != "height,ordinal,position,phase")
            throw std::runtime_error("missing or invalid cuts header");
        Cut c{};
        int h;
        char a, b, d;
        while (f >> h >> a >> c.ordinal >> b >> c.position >> d >> c.phase) {
            assert(a == ',' && b == ',' && d == ',' && 1 <= h && h <= 33);
            if (!height) {
                height = h;
                assert(c.ordinal == 0 && c.position == 0 && c.phase == (u64(2) << h) - 2);
            } else {
                assert(height == h && cuts.back().ordinal < c.ordinal && cuts.back().position < c.position);
            }
            assert(c.phase < (u64(2) << h) && !(c.phase & 1));
            cuts.push_back(c);
            if ((driver_end ? c.ordinal : c.position) >= end) break;
        }
        if (cuts.size() < 2 || (driver_end ? cuts.back().ordinal : cuts.back().position) < end)
            throw std::runtime_error("cut table does not yet reach the requested endpoint");
        // The checkpoints contain no word data. Regenerate the driver.
        if (!store_driver) return;
        word.reserve((cuts.back().ordinal+63)/64);
        ByteStream stream;
        for (u64 i = 0; i < cuts.back().ordinal; i += 64) word.push_back(stream.chunk(i));
    }
};

struct Macro {
    u32 first, width, next;
};

struct Macros {
    int depth;
    const u32 flip;
    std::vector<Macro> header;
    std::vector<u64> tape;

    explicit Macros(int h) : depth(h), flip(1u << h) {
        const Table table(h);
        header.resize(flip);
        tape.reserve(size_at(h) / 128 + flip);
        std::vector<std::uint8_t> word, next;
        for (u32 key = 0; key < flip; ++key) {
            word.assign(1, key & 1);
            for (int j = 1; j <= h; ++j) {
                next.clear();
                u32 color = (key >> j) & 1;
                for (auto digit : word) {
                    next.push_back(color);
                    if (digit) next.push_back(color);
                    color ^= 1;
                }
                word.swap(next);
            }
            const auto e = table.lookup(key);
            assert(e.length == word.size() && tape.size() < (u64(1) << 32));
            header[key] = {u32(tape.size()), e.length, e.next};
            for (u32 i = 0; i < word.size(); i += 64) {
                u64 bits = 0;
                const u32 last = std::min(u32(word.size()), i+64);
                for (u32 p = i; p < last; ++p) bits |= u64(word[p]) << (p - i);
                tape.push_back(bits);
            }
        }
    }
};

struct Source {
    const Index& index;
    const Macros& macro;
    u64 ordinal, mask = 0, bits = 0;
    u32 phase, offset = 0, remaining = 0, left = 0;

    Source(const Index& idx, const Macros& m, const Cut& c)
        : index(idx), macro(m), ordinal(c.ordinal), phase(c.phase & (m.flip * 2 - 2)) {}

    u32 read() {
        if (!left) {
            if (!remaining) {
                assert(ordinal < index.cuts.back().ordinal);
                const u32 digit = (index.word[ordinal / 64] >> (ordinal & 63)) & 1;
                ++ordinal;
                const u32 key = phase | digit;
                const auto h = macro.header[key & (macro.flip - 1)];
                mask = (key & macro.flip) ? ~u64(0) : 0;
                phase = macro.depth ? h.next ^ (key & macro.flip) : 0;
                offset = h.first;
                remaining = h.width;
            }
            left = std::min(remaining, 64u);
            remaining -= left;
            bits = macro.tape[offset++] ^ mask;
        }
        const u32 result = bits & 1;
        bits >>= 1;
        --left;
        return result;
    }
};

} // namespace kola
