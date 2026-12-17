// At every h <= N count distinct marked tiles in every aligned D_h-block.
// For K=1W replace one boundary site in each W block. Cost O(3^N) overall.
// ./harmonic N [first_h [last_h]] > harmonic.csv
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>

using namespace kola;
using Bins = std::array<u64,256>;

struct Total {
    Bins sites{};
    u64 minimum = ~u64(0), maximum = 0, argmin = 0, blocks = 0, half = 0;
    u64 sum = 0, double_credit = 0;
    void record(const Bins& counts, u32 peak, u64 width) {
        // counts[m] counts addresses with at least m copies.
        if (minimum > counts[1]) {
            minimum = counts[1];
            argmin = blocks;
        }
        maximum = std::max(maximum, counts[1]);
        half += 2*counts[1] < width;
        sum += counts[1];
        double_credit += counts[1]+counts[2];
        ++blocks;
        u64 n = 0;
        for (u32 m = 1; m <= peak; ++m) {
            assert(counts[m] >= counts[m+1]);
            const u64 mass = (counts[m]-counts[m+1])*m;
            sites[m] += mass;
            n += mass;
        }
        assert(n == width);
    }
    void print(char start, int N, int h) const {
        assert(blocks*size_at(h)==size_at(N));
        std::printf("%c,%d,%d,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,",start,N,h,
                    size_at(N),blocks,sum,double_credit,minimum,argmin,maximum,half);
        u32 last=254;
        while (!sites[last]) --last;
        for (u32 m=1; m<=last; ++m)
            std::printf("%s%lu",m==1?"":" ",sites[m]);
        std::puts("");
    }
};

static void sweep(int N, int h) {
    const u64 width = size_at(h), blocks = size_at(N)/width;
    const u32 types = 2u << h;
    std::vector<Entry> trans(types);
    {
        Table table(h);
        for (u32 j=0; j<types; ++j) trans[j]=table.lookup(j);
    }
    assert(trans[0].length==1 && trans[0].next==types-2);
    ByteStream word;
    std::vector<std::uint8_t> copies(types);
    Total W, K;
    u32 phase=types-2, previous=0, prevpos=0;
    u64 base=0, digits=word.chunk(0), position=0;
    int next=h;
    u64 stop=1;
    Bins counts{};
    for (u64 block=0; block<blocks; ++block) {
        const u64 begin=block*width, end=begin+width;
        std::fill(copies.begin(),copies.end(),0);
        u32 peak=0, first=types, left=0, last=types, right=0;
        u32 dropped=types, dropoff=0;
        for (;;) {
            const u32 key=phase | (digits&1u);
            const auto tile=trans[key];
            const u64 finish=position+tile.length;
            if (position<begin) {
                // An h-tile is shorter than the block, even at h=1.
                assert(finish>begin && finish<end);
                first=key;
                left=u32(finish-begin);
            } else if (finish>end) {
                last=key;
                right=u32(end-position);
                dropped=key;
                dropoff=right-1;
                break;
            } else {
                const u32 m=++copies[key];
                assert(m && m<=251);
                counts[m]+=tile.length;
                peak=std::max(m,peak);
            }
            position=finish;
            phase=tile.next;
            digits>>=1;
            if ((++base&63u)==0) digits=word.chunk(base);
            if (finish==end) {
                dropped=key;
                dropoff=tile.length-1;
                break;
            }
        }
        if (left) {
            const u32 m=copies[first]+1;
            counts[m]+=left;
            peak=std::max(peak,m);
        }
        if (right) {
            const u32 m=copies[last]+1;
            const u32 overlap=(first==last && left+right>trans[last].length)
                                  ? left+right-trans[last].length : 0;
            counts[m]+=right-overlap;
            counts[m+1]+=overlap;
            peak=std::max(peak,m+u32(overlap>0));
        }
        W.record(counts,peak,width);
        // The extra 1 at the front of K is the one-level seed 1 with
        // first color 1 at every level. After that one site, all cuts match W.
        auto multiplicity=[&](u32 key,u32 offset) -> u32 {
            assert(offset<trans[key].length);
            return copies[key] + (key==first && offset+left>=trans[key].length)
                               + (key==last && offset<right);
        };
        if (previous!=dropped || prevpos!=dropoff) {
            const u32 out=multiplicity(dropped,dropoff);
            const u32 in=multiplicity(previous,prevpos)+1;
            assert(out && out<=peak && in<=peak+1 && counts[out]);
            --counts[out];
            ++counts[in];
            peak=std::max(peak,in);
        }
        K.record(counts,peak,width);
        previous=dropped;
        prevpos=dropoff;
        std::fill(counts.begin()+1,counts.begin()+peak+1,0);
        if (block+1==stop) {
            W.print('W',next,h);
            K.print('K',next,h);
            ++next;
            stop*=3;
        }
    }
    assert(next==N+1);
    std::fflush(stdout);
    std::fprintf(stderr,"height %d, %lu sites per convention, CPU %.3f s\n",
                 h,size_at(N),double(std::clock())/CLOCKS_PER_SEC);
}
int main(int argc,char** argv) {
    if (argc<2 || argc>4) return 2;
    const int N=std::stoi(argv[1]), lo=argc>2?std::stoi(argv[2]):1;
    const int hi=argc>3?std::stoi(argv[3]):N;
    if (lo<1 || lo>hi || hi>N || N>26) return 2;
    std::puts("word,N,h,sites,blocks,distinct,cap2,min_distinct,argmin,max_distinct,"
              "below_half,site_histogram");
    for (int h=lo; h<=hi; ++h) sweep(N,h);
}
