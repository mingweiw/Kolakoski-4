// Scan prefixes of W and K fixing *every* seven-bit list.
// For each hit, count the moved lists at height eight.
// Usage: prefix_motion TILE_HEIGHT LAST_N [--literal] [--quarter]
// With --quarter, retain all prefixes moving less than 1/4 at seven.
// Scan W through length 2*3^LAST_N, and K one letter farther.
// A fingerprint can cause extra checks. Only literal comparisons record hits.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>

#if defined(__AVX512VBMI__) && defined(__AVX512BW__) && !defined(KOLA_PORTABLE)
# include <immintrin.h>
# define MOTION_SIMD 1
#endif
#ifdef NDEBUG
#error Assertions must be enabled.
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
using Short=std::uint16_t;
bool quarter=false;

// Dependence of the toggle at each of the last two bits only involves
// the first six bits. Our arrays store the outputs at inputs 0,...,63.
struct alignas(64) P { Byte v[64]; };
P identity,gen[2],inv[2];

P mul(const P& a,const P& b) {
    P c;
#ifdef MOTION_SIMD
    const auto x=_mm512_load_si512(a.v);
    auto t=_mm512_permutexvar_epi8(x,_mm512_load_si512(b.v));
    const auto hi=_mm512_set1_epi8(-64);
    _mm512_store_si512(c.v,_mm512_xor_si512(t,_mm512_and_si512(x,hi)));
#else
    for (int i=0;i<64;++i) c.v[i]=b.v[a.v[i]&63]^(a.v[i]&192);
#endif
    return c;
}

P inverse(const P& a) {
    P b{};
    for (int i=0;i<64;++i) b.v[a.v[i]&63]=i^(a.v[i]&192);
    auto x=mul(a,b);
    assert(!std::memcmp(&x,&identity,64));
    return b;
}

int moved(const P& a,const P& b,int mask) {
#ifdef MOTION_SIMD
    auto x=_mm512_xor_si512(_mm512_load_si512(a.v),_mm512_load_si512(b.v));
    return 4*__builtin_popcountll(_mm512_test_epi8_mask(x,_mm512_set1_epi8(mask)));
#else
    int n=0;
    for (int i=0;i<64;++i) n+=!!((a.v[i]^b.v[i])&mask);
    return 4*n;
#endif
}

void generators() {
    for (int i=0;i<64;++i) identity.v[i]=i;
    Table t(8);
    for (int a=0;a<2;++a) {
        for (int j=0;j<256;++j) {
            int image=t.lookup(2*j+a).next>>1;
            if (j<64) gen[a].v[j]=image;
            else assert(image==(gen[a].v[j&63]^(j&192)));
        }
        inv[a]=inverse(gen[a]);
    }
}

// Only the first seven output bits may be used by the filter.
inline u32 hash7(const P& x) {
#ifdef MOTION_SIMD
    auto a=_mm_and_si128(_mm_load_si128(reinterpret_cast<const __m128i*>(x.v)),
                         _mm_set1_epi8(127));
    if (quarter) {
        // The low six bits must coincide. At bit six a possible
        // difference is unchanged by toggling bit three of the input.
        auto mask=_mm_and_si128(_mm_srli_si128(a,8),_mm_set1_epi8(64));
        a=_mm_xor_si128(a,_mm_unpacklo_epi64(mask,mask));
    }
    u64 u=_mm_cvtsi128_si64(a),v=_mm_extract_epi64(a,1);
    u32 z=_mm_crc32_u64(_mm_crc32_u64(0,u),v);
    return z*0x9e3779b1u^(z>>17);
#else
    u32 r=16777619;
    for (int i=0;i<16;++i) {
        unsigned correction=quarter?(x.v[(i&7)+8]&64u):0;
        r=(r^(x.v[i]&127u)^correction)*16777619;
    }
    return r;
#endif
}

struct alignas(64) Bin {
    Short keys[32]{};
    int add(Short v) {
        assert(v);
        for (int j=0;j<32;++j) {
            if (!quarter && keys[j]==v) return j;
            if (!keys[j]) {keys[j]=v;return j;}
        }
        return -1;
    }
    u32 matches(Short v) const {
#ifdef MOTION_SIMD
        return _mm512_cmpeq_epi16_mask(_mm512_load_si512(keys),_mm512_set1_epi16(v));
#else
        u32 mask=0;
        for (unsigned i=0;i<32;++i) mask|=u32(keys[i]==v)<<i;
        return mask;
#endif
    }
};

struct Stats {
    u64 count=0,first=0,last=0,checksum=0;
    std::array<u64,65> histogram{};
    void add(int w,u64 n,int d,int m7) {
        assert(d>=2*m7 && d<=256 && d%4==0 && (m7 || d%16==0));
        assert(n>last && !(n%2));
        if (!count) first=n;
        last=n;
        ++count;
        checksum+=n;
        ++histogram[d/4];
        if (quarter && d<64) std::fprintf(stderr,"candidate %c %llu %d %d\n",
                     w?'K':'W',(unsigned long long)n,m7,d);
        if (!quarter && d<32) std::fprintf(stderr,"rare %c %llu %d\n",
                     w?'K':'W',(unsigned long long)n,d);
    }
    void report(int w,int k,u64 n,int m7) const {
        std::printf("%c,%d,%llu,%llu,%llu,%llu,%llu",w?'K':'W',k,
                    (unsigned long long)(n+w),(unsigned long long)count,
                    (unsigned long long)first,(unsigned long long)last,
                    (unsigned long long)checksum);
        if (quarter) std::printf(",%d",m7);
        for (unsigned i=0;i<histogram.size();i+=(quarter?1:4))
            std::printf(",%llu",(unsigned long long)histogram[i]);
        std::puts("");
    }
};

// U is the inverse of the product of all completed W digits. A local
// prefix Q gives an identity exactly when Q=U (W) or Q=U*g1^-1 (K).
struct Census {
    P U=identity;
    u64 pos=0,limit=2;
    int n=0;
    Stats totals[2][2];
    explicit Census() {
        std::printf("word,N,length,hits,first,last,sum_mod64");
        if (quarter) std::printf(",moved7");
        for (int d=0;d<=256;d+=quarter?4:16) std::printf(",m%d",d);
        std::puts("");
    }
    void complete() {
        for (int j=0;j<=int(quarter);++j)
            for (int i=0;i<2;++i) totals[j][i].report(i,n,limit,16*j);
        std::fflush(stdout);
        ++n;
        limit*=3;
    }
    void hit(const P& q,const P& u,int w,u64 p) {
        int d=moved(q,u,127);
        if (!d || (quarter && d<64)) {
            assert(d==0 || d==32);
            assert(hash7(q)==hash7(u));
            totals[d/32][w].add(w,p+w,moved(q,u,255),d/2);
        }
    }
    void literal(u64 last) {
        Driver w;
        P x=identity;
        for (u64 i=0;i<last;++i) {
            x=mul(x,gen[w[i]]);
            hit(x,identity,0,i+1);
            hit(x,inv[0],1,i+1);
            if (i+1==limit) complete();
        }
    }
};

struct Entry8 {
    u32 length,phase;
    u64 at;
};

struct Scanner: Census {
    const int h;
    const u32 bins;
    std::vector<Bin> dict;
    std::vector<Entry8> index;
    std::vector<u32> next;
    std::vector<P> undo;
    std::vector<Byte> digits;
    // The coarser quarter filter passes many more tiles. Keep *every*
    // offset for each tag and save an exact prefix product every 64 sites.
    static constexpr u32 stride=64;
    std::vector<Short> offsets;
    std::vector<u32> start_block;
    std::vector<P> checkpoints;
    u64 count=0,rechecks=0;
    const std::clock_t start=std::clock();

    Bin* line(u32 key,u32 hash) {
        return &dict[(u64(key)*bins)+(hash&(bins-1))];
    }
    static Short fingerprint(u32 hash) {return Short((hash>>16)+!(hash>>16));}
    bool test(u32 k,u32 hash) {
        Short v=fingerprint(hash);
        for (u32 i=0;i<bins;++i) {
            auto block=line(k,hash+i);
            if (block->matches(v)) return true;
            if (!block->keys[31]) return false;
        }
        return false;
    }

    explicit Scanner(int H) : h(H),bins((h<10)?4u:(h<14)?16u:(h<16)?32u:(h<18)?64u:128u) {
        const u32 m=2u<<h;
        dict.resize(u64(m)*bins);
        if (quarter) {
            offsets.resize(dict.size()*32);
            start_block.resize(m);
            checkpoints.reserve(m+size_at(h)/stride);
        }
        index.resize(m);
        next.resize(m);
        undo.resize(m);
        digits.reserve(size_at(h));
        Table t(h);
        for (u32 k=0;k<m;++k) {
            const auto v=t.lookup(k);
            index[k]={v.length,v.next,digits.size()};
            next[k]=v.next;
            std::vector<Byte> word{Byte(k&1)},out;
            u32 phase=0;
            for (int j=1;j<=h;++j) {
                int color=(k>>j)&1;
                out.clear();
                out.reserve(word.size()*2);
                phase|=u32(color^(word.size()&1))<<j;
                for (int x:word) {
                    out.push_back(color);
                    if (x) out.push_back(color);
                    color^=1;
                }
                word.swap(out);
            }
            assert(word.size()==v.length && phase==v.next);
            digits.insert(digits.end(),word.begin(),word.end());
            if (quarter) {
                assert(word.size()<=65536 && word.size()<=bins*32);
                start_block[k]=checkpoints.size();
            }
            P q=identity;
            for (u32 offset=0;offset<word.size();++offset) {
                if (quarter && !(offset%stride)) checkpoints.push_back(q);
                q=mul(q,gen[word[offset]]);
                auto hash=hash7(q);
                u32 i=0;
                while (true) {
                    Bin* block=line(k,hash+i);
                    int slot=block->add(fingerprint(hash));
                    if (slot>=0) {
                        if (quarter) offsets[(block-dict.data())*32+slot]=Short(offset);
                        break;
                    }
                    ++i;
                    assert(i<bins);
                }
            }
            undo[k]=inverse(q);
        }
        assert(digits.size()==size_at(h));
        report();
    }
    void report() const {
        std::fprintf(stderr,"position %llu tiles %llu rechecks %llu CPU %.3f\n",
                     (unsigned long long)pos,(unsigned long long)count,
                     (unsigned long long)rechecks,double(std::clock()-start)/CLOCKS_PER_SEC);
    }

    // For a fixed target all genuine matches have its hash. Insertion
    // therefore visited those slots in the very same order used here.
    // Other tags, including those from different home bins, are harmless.
    [[gnu::noinline]] void candidates(u32 k,u32 hash,const P& target,int w) {
        Short v=fingerprint(hash);
        const Byte* tape=digits.data()+index[k].at;
        for (u32 i=0;i<bins;++i) {
            auto block=line(k,hash+i);
            for (u32 bits=block->matches(v);bits;bits&=bits-1) {
                ++rechecks;
                auto slot=(block-dict.data())*32+__builtin_ctz(bits);
                u32 end=offsets[slot];
                assert(end<index[k].length);
                auto q=checkpoints[start_block[k]+end/stride];
                for (u32 j=end-end%stride;j<=end;++j) q=mul(q,gen[tape[j]]);
                hit(q,target,w,pos+end+1);
            }
            if (!block->keys[31]) return;
        }
    }
    [[gnu::noinline]] void inspect(u32 k,u32 len,const P& other) {
        ++rechecks;
        P q=identity;
        const Byte* tape=digits.data()+index[k].at;
        for (u32 i=0;i<len;++i) {
            q=mul(q,gen[tape[i]]);
            hit(q,U,0,pos+i+1);
            hit(q,other,1,pos+i+1);
            if (pos+i+1==limit) complete();
        }
        if (len==index[k].length) {
            P x=mul(q,undo[k]);
            assert(!std::memcmp(&x,&identity,64));
        }
    }

    void scan(u64 last) {
        constexpr int batch=512;
        u32 keys[batch];
        u32 x[batch],y[batch];
        P states[batch+1];
        Driver driver;
        // Reading W at a higher level avoids storing the whole driver.
        const u32 mask=(2u<<h)-2;
        u64 source=0;
        u32 a=mask,b=(2u<<h)-2;
        int at=0,num=0;
        const Byte* tape=nullptr;
        while (pos<last) {
            for (int j=0;j<batch;++j) {
                if (at==num) {
                    u32 k=a|driver[source++];
                    auto& e=index[k];
                    a=e.phase; num=e.length; tape=digits.data()+e.at;
                    at=0;
                }
                u32 key=b|tape[at++];
                keys[j]=key;
                b=next[key];
                __builtin_prefetch(&undo[key],0,1);
                __builtin_prefetch(&index[key],0,1);
            }
            states[0]=U;
            for (int j=0;j<batch;++j) {
                u32 k=keys[j];
                x[j]=hash7(states[j]);
                y[j]=hash7(mul(states[j],inv[0]));
                __builtin_prefetch(line(k,x[j]),0,1);
                __builtin_prefetch(line(k,y[j]),0,1);
                states[j+1]=mul(undo[k],states[j]);
            }
            for (int j=0;j<batch;++j) {
                u32 k=keys[j];
                const u32 len=index[k].length;
                if (test(k,x[j]) || test(k,y[j]) || pos+len>=limit) {
                    U=states[j];
                    auto other=mul(U,inv[0]);
                    if (quarter && pos+len<limit) {
                        candidates(k,x[j],U,0);
                        candidates(k,y[j],other,1);
                    } else inspect(k,u32(std::min<u64>(len,last-pos)),other);
                    if (pos+len>=last) {pos=last;return;}
                }
                pos+=len;
                ++count;
            }
            U=states[batch];
            if (!(count%u64(1<<25))) report();
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc<3 || argc>5) return 2;
    const int h=std::stoi(argv[1]),n=std::stoi(argv[2]);
    assert(h>=1 && h<=18 && n>=0 && n<=36);
    bool literal=false;
    for (int arg=3;arg<argc;++arg) {
        std::string option(argv[arg]);
        if (option=="--literal") literal=true;
        else if (option=="--quarter") quarter=true;
        else return 2;
    }
    generators();
    if (literal) {
        Census test;
        test.literal(size_at(n));
    } else {
        Scanner s(h);
        s.scan(size_at(n));
        s.report();
        assert(s.n==n+1);
    }
}
