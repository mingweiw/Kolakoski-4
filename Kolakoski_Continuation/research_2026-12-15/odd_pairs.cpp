// g++ -std=c++17 -O3 -march=native odd_pairs.cpp -o odd_pairs
// ./odd_pairs 20 8 > odd_pairs.csv
//
// Minimum fraction paired at odd distances in each seed-2 tile.
// Descend signed multiplicities so the lower addresses are all
// tested in one pass. Extrema and all comparisons use integers.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Compile with assertions enabled
#endif
using namespace kola;
namespace {
using Word=std::vector<std::uint8_t>;

Word expand(u32 key,int depth) {
    Word word{std::uint8_t(key&1)};
    for (int i=1;i<=depth;++i) {
        u32 b=(key>>i)&1;
        Word next;
        next.reserve(2*word.size());
        for (auto a:word) {
            next.push_back(b);
            if (a) next.push_back(b);
            b^=1;
        }
        word.swap(next);
    }
    return word;
}

struct Record {
    u64 mass=0, overlap=0, zero=0;
    u32 best=1, denominator=0, index=0;
    void add(u32 id,u32 length,u32 paired) {
        assert(paired<=length && !(paired&1));
        mass+=length;
        overlap+=paired;
        zero+=!paired;
        if (!denominator || u64(paired)*denominator<u64(best)*length ||
            (u64(paired)*denominator==u64(best)*length && id<index)) {
            best=paired;
            denominator=length;
            index=id;
        }
    }
    void output(int h,int k) const {
        assert(mass==size_at(h-1) && index<(1u<<(h+1)) && (index&1));
        std::printf("%d,%d,%lu,%lu,%lu,%u,%u,%u\n",h,k,mass,overlap,zero,
                    best,denominator,index);
    }
};

struct Item {
    u32 length, next;
    int sign;
};
struct Level {
    std::vector<Item> lookup;
    std::vector<int> counts;
    Record record;
    explicit Level(int k) : lookup(2u<<k),counts(2u<<k) {
        Table table(k);
        for (u32 i=0;i<lookup.size();++i) {
            auto e=table.lookup(i);
            lookup[i]={e.length,e.next,(e.length&1)?-1:1};
        }
    }
};

void measure(int h,int k) {
    const int upper=h-k;
    std::vector<Level> levels;
    for (int j=0;j<=k;++j) levels.emplace_back(j);
    Level& root=levels.back();
    // Only the last color is paired with its complement. Fix it to 1
    // in the top calculation, requiring k>=1.
    for (u32 first=1;first<(2u<<upper);first+=2) {
        const Word word=expand(first,upper);
        for (u32 phase=0;phase<(1u<<k);phase+=2) {
            const u32 initial=first|(phase<<upper);
            u32 next=phase,len=0;
            int orientation=1;
            for (u32 letter:word) {
                const u32 key=next|letter;
                const auto& step=root.lookup[key];
                root.counts[key]+=orientation;
                len+=step.length;
                orientation*=step.sign;
                next=step.next;
            }
            for (int j=k;j>=0;--j) {
                auto& v=levels[j];
                u32 lost=0;
                for (u32 i=0;i<v.lookup.size();++i) {
                    int a=v.counts[i];
                    if (!a) continue;
                    v.counts[i]=0;
                    lost+=u32(std::abs(a))*v.lookup[i].length;
                    if (j>0) {
                        auto& child=levels[j-1];
                        const u32 head=i>>1;
                        child.counts[head]+=a;
                        if (i&1) {
                            const auto part=child.lookup[head];
                            child.counts[part.next|(head&1)]+=part.sign*a;
                        }
                    }
                }
                assert(lost<=len);
                v.record.add(initial,len,len-lost);
            }
        }
    }
    for (int j=0;j<=k;++j) levels[j].record.output(h,j);
    std::fflush(stdout);
}
}

int main(int argc,char** argv) {
    if (argc<3 || argc>4) return 2;
    int high=std::stoi(argv[1]), local=std::stoi(argv[2]);
    int low=argc==4 ? std::stoi(argv[3]):1;
    if (low<1 || high<low || high>26 || local<1 || local>12) return 2;
    std::puts("h,k,half_seed2_mass,paired_mass,unpaired_types,min_paired,tile_length,key");
    for (int h=low;h<=high;++h) measure(h,std::min(local,h));
}
