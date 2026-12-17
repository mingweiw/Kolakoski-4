// Re-evaluate specified prefix lengths through nine or ten levels.
// motion_follow TILE_HEIGHT {9|10} [--literal]
// Feed one "W length" or "K length" per line. Also accepts the
// "candidate K length m7 m8" records of prefix_motion --quarter.
// Products are composed in forward reading order.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>

#if defined(__AVX512BW__) && !defined(KOLA_PORTABLE)
#include <immintrin.h>
#define KOLA_WIDE_MOVEMENT 1
#endif
#ifdef NDEBUG
#error Verification needs assertions.
#endif

namespace {
using namespace kola;
using Digit = unsigned char;
using Letter = std::uint16_t;
struct Query {
    u64 stop;
    int k,m7,m8;
};

std::vector<Query> requests() {
    std::vector<Query> todo;
    for (std::string line;std::getline(std::cin,line);) {
        std::istringstream in(line);
        std::string first;
        in >> first;
        bool check=first=="candidate";
        if (check) in >> first;
        int k=(first=="K"),d=-1,e=-1;
        u64 n=0;
        in >> n;
        if (check) in >> d >> e;
        if (!in || (first!="W" && !k) || n==0 || n>size_at(36)+1)
            throw std::invalid_argument("invalid length or label");
        if (in >> first) throw std::invalid_argument("extra fields");
        todo.push_back({n-k,k,d,e});
    }
    std::sort(todo.begin(),todo.end(),[](auto a,auto b) {
        return std::make_pair(a.stop,a.k)<std::make_pair(b.stop,b.k);
    });
    return todo;
}

// The highest two inputs are simply carried through by exclusive-or.
// This identity is checked for both generators on all inputs.
template<int H>
struct alignas(64) Product {
    static constexpr int D=1<<(H-2);
    Letter x[D];

    static Product unit() {
        Product p;
        for (int j=0;j<D;++j) p.x[j]=j;
        return p;
    }
    static Product generator(int digit) {
        Table t(H);
        Product p=unit();
        for (int j=0;j<4*D;++j) {
            int out=t.lookup(2*j+digit).next>>1;
            if (j<D) p.x[j]=out;
            assert(out==(p.x[j&(D-1)]^(j&(3*D))));
        }
        return p;
    }
    int moved(int h) const {
        int m=0;
        for (int i=0;i<D;++i) if ((i^x[i])&((1<<h)-1)) ++m;
        assert(h<=H && (m<<h)%D==0);
        return (m<<h)/D;
    }
    friend Product operator*(const Product& a,const Product& b) {
        Product c;
#ifdef KOLA_WIDE_MOVEMENT
        for (int i=0;i<D;i+=32) {
            auto s=_mm512_load_si512(a.x+i);
            auto select=[&](int j) {
                return _mm512_permutex2var_epi16(_mm512_load_si512(b.x+j),
                                                s,_mm512_load_si512(b.x+j+32));
            };
            auto pick=_mm512_test_epi16_mask(s,_mm512_set1_epi16(64));
            auto y=_mm512_mask_blend_epi16(pick,select(0),select(64));
            if constexpr (H==10) {
                auto z=_mm512_mask_blend_epi16(pick,select(128),select(192));
                auto high=_mm512_test_epi16_mask(s,_mm512_set1_epi16(128));
                y=_mm512_mask_blend_epi16(high,y,z);
            }
            auto extra=_mm512_and_si512(s,_mm512_set1_epi16(3*D));
            _mm512_store_si512(c.x+i,_mm512_xor_si512(y,extra));
        }
#else
        for (int i=0;i<D;++i)
            c.x[i]=b.x[a.x[i]&(D-1)]^(a.x[i]&(3*D));
#endif
        return c;
    }
};

std::vector<Digit> expand(u32 k,int h) {
    std::vector<Digit> w{Digit(k&1)},out;
    for (int j=1;j<=h;++j) {
        int color=(k>>j)&1;
        out.clear();
        out.reserve(w.size()*2);
        for (auto x:w) {
            out.push_back(color);
            if (x) out.push_back(color);
            color^=1;
        }
        w.swap(out);
    }
    return w;
}

// Read W using a second run hierarchy so even the driver need not fit
// into memory. The fixed height here is independent of the testing depth.
struct Stream {
    static constexpr int H=13;
    Table t{H};
    Driver driver;
    u32 phase=(2u<<H)-2;
    u64 position=0;
    std::vector<std::vector<Digit>> word;
    const Digit *p=nullptr,*end=nullptr;
    Stream() {
        for (u32 k=0;k<(2u<<H);++k) {
            word.push_back(expand(k,H));
            assert(word.back().size()==t.lookup(k).length);
        }
    }
    u32 digit() {
        if (p==end) {
            u32 k=phase|driver[position++];
            phase=t.lookup(k).next;
            p=word[k].data();
            end=p+word[k].size();
        }
        return *p++;
    }
};

template<int H>
int solve(int height,bool literal) {
    using P=Product<H>;
    auto todo=requests();
    std::cout << "word,length,moved7,moved8,moved9";
    if constexpr (H==10) std::cout << ",moved10";
    std::cout << '\n';
    if (todo.empty()) return 0;
    P g[2]={P::generator(0),P::generator(1)},state=P::unit();
    u64 pos=0;
    size_t at=0;
    auto answer=[&](const P& w) {
        auto q=todo[at++];
        auto x=q.k?g[0]*w:w;
        int d=x.moved(7),e=x.moved(8);
        assert((q.m7<0 || d==q.m7) && (q.m8<0 || e==q.m8));
        std::cout << (q.k?'K':'W') << ',' << q.stop+q.k << ',' << d << ',' << e
                  << ',' << x.moved(9);
        if constexpr (H==10) std::cout << ',' << x.moved(10);
        std::cout << '\n';
    };
    if (literal) {
        Driver w;
        while (at<todo.size()) {
            if (pos==todo[at].stop) answer(state);
            else {state=state*g[w[pos]];++pos;}
        }
        return 0;
    }
    Table t(0);
    std::vector<P> product{g[0],g[1]};
    for (int j=0;j<height;++j) {
        std::vector<P> next(product.size()*2);
        for (u32 k=0;k<product.size();++k) {
            next[2*k]=product[k];
            u32 second=t.lookup(k).next|(k&1u);
            next[2*k+1]=product[k]*product[second];
        }
        product.swap(next);
        t.grow();
    }
    for (u32 k=0;k<product.size();k+=1u<<std::max(0,height-8)) {
        P q=P::unit();
        auto tape=expand(k,height);
        assert(tape.size()==t.lookup(k).length);
        for (Digit x:tape) q=q*g[x];
        assert(!std::memcmp(q.x,product[k].x,sizeof q.x));
    }
    u32 phase=(2u<<height)-2;
    Stream source;
    u64 count=0;
    constexpr int batch=256;
    u32 keys[batch],len[batch];
    auto start=std::clock();
    while (at<todo.size()) {
        for (int i=0;i<batch;++i) {
            auto k=phase|source.digit();
            auto e=t.lookup(k);
            keys[i]=k;
            len[i]=e.length;
            phase=e.next;
            for (unsigned j=0;j<P::D;j+=32)
                __builtin_prefetch(&product[k].x[j],0,1);
        }
        for (int i=0;i<batch;++i) {
            u32 k=keys[i];
            if (todo[at].stop<=pos+len[i]) {
                P partial=state;
                auto tape=expand(k,height);
                assert(tape.size()==len[i]);
                u64 cursor=pos;
                while (at<todo.size() && todo[at].stop<=pos+len[i]) {
                    assert(cursor<=todo[at].stop);
                    while (cursor<todo[at].stop) partial=partial*g[tape[cursor++-pos]];
                    answer(partial);
                }
                while (cursor<pos+len[i]) partial=partial*g[tape[cursor++-pos]];
                auto fast=state*product[k];
                assert(!std::memcmp(fast.x,partial.x,sizeof fast.x));
                if (at==todo.size()) return 0;
            }
            state=state*product[k];
            pos+=len[i];
        }
        count+=batch;
        if (!(count%u64(1<<27))) {
            std::cerr << "position " << pos << " answered " << at
                      << " CPU " << double(std::clock()-start)/CLOCKS_PER_SEC << '\n';
            std::cout.flush();
        }
    }
    return 0;
}
}

int main(int argc,char** argv) {
    if (argc!=3 && argc!=4) return 2;
    int height=std::stoi(argv[1]),h=std::stoi(argv[2]);
    bool literal=(argc==4 && std::string(argv[3])=="--literal");
    if (height<1 || height>22 || (argc==4 && !literal)) return 2;
    if (h==9) return solve<9>(height,literal);
    if (h==10) return solve<10>(height,literal);
    return 2;
}
