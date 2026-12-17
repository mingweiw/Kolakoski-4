// ./raw_early 21 256 > literal21.csv
// ./raw_early 12 1024 --next 262144 > 12.csv.nearby
// ./raw_early --compare 307998676 9364630211 1079965 > matching.txt
// Direct check from the defining digit stream. For each driver position
// t, compute the whole column S^j(t) by summing the actual digits. There
// is no phase transition table or dictionary of iterated integrations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using Word=std::uint64_t;
using Digit=std::uint32_t;

struct Queue {
    Word bits=0;
    int size=0;
    void add(Word x,int n) {
        assert(n>0 && size+n<=64);
        bits|=x<<size;
        size+=n;
    }
    Word pop(int n) {
        assert(n<=size);
        const Word x=bits&((Word(1)<<n)-1);
        bits>>=n;
        size-=n;
        return x;
    }
};

struct Generator {
    std::array<Queue,1<<12> run;
    Queue lead, tail;
    Generator() {
        for (Digit b=0;b<run.size();++b)
            for (int i=0;i<12;++i) {
                int width=1+((b>>i)&1);
                run[b].add(i%2?0:(1u<<width)-1,width);
            }
        // Zero bit is 1, set bit is 2. Generate the first S(64)
        // letters by writing out each individual run, beginning at 1.
        std::vector<Digit> w{1,1};
        for (int i=1;i<64;++i) {
            const unsigned length=1+w.at(i);
            for (unsigned j=0;j<length;++j) w.push_back(1-i%2);
        }
        for (unsigned i=0;i<w.size();++i) (i<64?lead:tail).add(w[i],1);
        assert(tail.size>=12);
    }
};

struct Stream {
    const Generator& g;
    Queue first, cache;
    std::array<Queue,128> source;
    explicit Stream(const Generator& gen):g(gen),first(gen.lead) {
        source.fill(gen.tail);
    }
    // W[64:] consists of W[64:S(64)] and then the alternating
    // integration of W[64:] beginning with color 2.
    Word pop(int j,int n) {
        auto& q=source.at(j);
        while (q.size<n) {
            const auto& r=g.run[pop(j+1,12)];
            q.add(r.bits,r.size);
        }
        return q.pop(n);
    }
    Word half() { return first.size ? first.pop(32) : pop(0,32); }
    Digit count(Digit n) {
        Digit ones=0;
        if (cache.size) {
            const int use=std::min<Digit>(cache.size,n);
            ones+=__builtin_popcountll(cache.pop(use));
            n-=use;
        }
        while (n>=32) {
            ones+=__builtin_popcountll(half());
            n-=32;
        }
        if (n) {
            cache.add(half(),32);
            ones+=__builtin_popcountll(cache.pop(n));
        }
        return ones;
    }
};

// Read one interval from the defining stream, with no phase table.
std::string literal(const Generator& g,Word start,Word n) {
    Stream s(g);
    for (Word i=0;i<start/32;++i) s.half();
    if (start%32) s.count(start%32);
    std::string result;
    result.reserve(n);
    for (Word i=0;i<n;++i) result+='1'+s.count(1);
    return result;
}

int main(int argc,char** argv) {
    if (argc==5 && std::string(argv[1])=="--compare") {
        const Word a=std::stoull(argv[2]), b=std::stoull(argv[3]), n=std::stoull(argv[4]);
        if (!a || b<=a || !n || n>(Word(1)<<30) || b>(Word(1)<<50)) return 2;
        Generator g;
        const auto u=literal(g,a-1,n+2), v=literal(g,b-1,n+2);
        assert(u.front()!=v.front() && u.back()!=v.back() && !u.compare(1,n,v,1,n));
        std::fprintf(stderr,"Flanks %c,%c and %c,%c differ on each side.\n",
                     u.front(),u.back(),v.front(),v.back());
        if (std::fwrite(u.data()+1,1,n,stdout)!=n) return 1;
        return std::fflush(stdout)!=0;
    }
    if (argc!=3 && (argc!=5 || std::string(argv[3])!="--next")) return 2;
    const int h=std::stoi(argv[1]);
    const Word limit=std::stoull(argv[2]);
    // A single tile has at most 2^h letters, so 32-bit widths suffice
    // through h=31. Larger checks can be restricted with --next.
    if (h<1 || h>31 || !limit || limit>1000000) return 2;
    const Word stop=argc==5?std::stoull(argv[4]):0;
    if (argc==5 && (stop<=limit || stop>=(Word(1)<<32))) return 2;
    Generator g;
    std::vector<Stream> streams(h,Stream(g));
    std::vector<Word> cut(h+1);
    std::map<Word,Digit> copy;
    Word end=2;
    for (int j=0;j<h;++j) end*=3;
    Digit left=0;
    std::puts(stop?"height,key,ordinal,position,width":"height,ordinal,key,position,width,left,copy");
    for (Word p=0;stop?p<stop:cut[h]<end;++p) {
        const Word x=cut[h];
        Word k=0;
        Digit width=1;
        for (int j=0;j<h;++j) {
            if (!(cut[j]&1)) k|=Word(2)<<j;
            // The first width is 1, so its count gives the seed.
            const Digit twos=streams[j].count(width);
            if (!j) k|=twos;
            cut[j]+=width;
            width+=twos;
        }
        cut[h]+=width;
        if (stop) {
            if (p<limit) {
                copy.emplace(k,0);
                copy.emplace(k^1,0);
            }
            if (p<limit || copy.erase(k))
                std::printf("%d,%llu,%llu,%llu,%u\n",h,(unsigned long long)k,
                    (unsigned long long)p,(unsigned long long)x,width);
            continue;
        }
        if (p<limit) copy.emplace(k^1,0);
        if (p<limit || copy.count(k)) {
            auto& i=copy[k];
            std::printf("%d,%llu,%llu,%llu,%u,%u,%u\n",h,(unsigned long long)p,
                        (unsigned long long)k,(unsigned long long)x,width,left,++i);
        }
        left=1+(k&1);
    }
    if (stop) std::printf("%d,0,%llu,%llu,0\n",h,(unsigned long long)stop,
                          (unsigned long long)cut[h]);
}
