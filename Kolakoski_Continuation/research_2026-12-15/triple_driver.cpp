// All smooth drivers carrying a third copy of one seed and phase.
// Usage: triple_driver height first_lag last_lag audit.csv [--four] >cases.csv
// With --four require at least two interior returns and record both.
// Define KOLA_KEY_BASE=12 to keep longer trajectories in the initial pass.
// Retain the complete trajectory at height ten along the prefix tree.
// Higher bits are evaluated only after two returns have been detected.
// No lag list or return count is needed as input.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#if defined(__AVX512BW__) && !defined(KOLA_PORTABLE)
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace kola;

namespace {
#ifndef KOLA_KEY_BASE
#define KOLA_KEY_BASE 10
#endif
constexpr unsigned H=24, D=3076, B=6, K=KOLA_KEY_BASE, M=1<<(K-2), C=D/B+2;
static_assert(K>=10 && K<=13);
using U16=std::uint16_t;
using Byte=unsigned char;

bool smooth(std::string s) {
    while(s.size()>1) {
        std::string t;
        for(unsigned i=0;i<s.size();) {
            unsigned j=i++;
            while(i<s.size() && s[i]==s[j]) ++i;
            if(i-j>2) return false;
            if(i-j==2 || (j && i<s.size())) t.push_back(i-j-1);
        }
        s=t;
    }
    return true;
}

struct Index {
    unsigned which[128]{},len[32]{},bits[32]{},part[32][3]{};
    struct alignas(64) End { U16 value[M]; };
    End inverse[33]{};
    U16 step[32][1<<K]{};
    std::vector<u32> toggle[H+1];

    Index(unsigned height) {
        unsigned count=0;
        // 4, 10, 18 admissible words of lengths 2, 4, 6.
        for(unsigned k=2;k<=B;k+=2) for(unsigned i=0;i<(1u<<k);i++) {
            std::string s;
            for(unsigned j=0;j<k;j++) s.push_back((i>>j)&1);
            if(!smooth(s)) continue;
            assert(count<32);
            len[count]=k;
            bits[count]=i;
            for(unsigned j=2;j<k;j+=2) {
                unsigned id=which[(1u<<j)|(i% (1u<<j))];
                assert(id);
                part[count][j/2]=id-1;
            }
            which[(1u<<k)|i]=++count;
        }
        assert(count==32);
        Table tbl(K);
        for(unsigned i=0;i<M;i++) inverse[32].value[i]=i;
        for(unsigned id=0;id<32;id++) {
            std::array<bool,1<<K> seen{};
            for(unsigned i=0;i<(1<<K);i++) {
                u32 p=i<<1;
                for(unsigned j=0;j<len[id];j++)
                    p=tbl.lookup(p|((bits[id]>>j)&1)).next;
                p>>=1;
                assert(p<(1u<<K) && !seen[p]);
                seen[p]=true;
                step[id][i]=p;
                if(p<M) inverse[id].value[p]=i;
            }
        }
        // Top bit added at height h toggles by the parity of the
        // (h-1)-fold image, independent of the last two input colors.
        for(unsigned h=K+1;h<=height;h++) {
            assert(tbl.depth==int(h-1));
            toggle[h].resize(1u<<(h-2));
            for(u32 t=0;t<toggle[h].size();t++) {
                u32 mask=0;
                for(unsigned id=0;id<32;id++) {
                    u32 p=t<<1,a=0;
                    for(unsigned j=0;j<len[id];j++) {
                        auto e=tbl.lookup(p|((bits[id]>>j)&1));
                        a^=e.length;
                        p=e.next;
                    }
                    mask|=(a&1)<<id;
                }
                toggle[h][t]=mask;
            }
            if(h<height) tbl.grow();
        }
    }
};

struct Stats {
    u64 words=0,equal=0;
    u64 hits[H+1]{};
};

struct Engine {
    const unsigned h,first,last,required;
    Index index;
    unsigned n[H+2]{};
    Byte w[H+2][D+2]{};
    Index::End at[C];
    unsigned ids[C]{};
    struct Mark { U16 block,offset; };
    Mark positions[H+1][D/2+1]{};
    std::vector<Mark> earlier[M];
    u32 path[H+1][C]{};
    Stats stats[D+1];
    u64 leaves=0;
    Engine(unsigned h,unsigned a,unsigned b,bool four):h(h),first(a),last(b),required(four?2:1),index(h) {
        for(unsigned i=0;i<M;i++) at[0].value[i]=i;
        for(auto& row:earlier) row.reserve(32);
    }

    // Incremental trimmed derivatives. A digit is appended only if
    // all its consequences in the derivative chain are legal.
    int append(unsigned j,unsigned x) {
        assert(j<=H);
        unsigned a=n[j];
        int high=int(j);
        if(a && w[j][a-1]==x) {
            if(a>=2 && w[j][a-2]==x) return -1;
            high=append(j+1,1);
        } else if(a>=2 && w[j][a-2]!=w[j][a-1]) {
            high=append(j+1,0);
        }
        if(high>=0) w[j][n[j]++]=x;
        return high;
    }
    u64 mass() const {
        unsigned j=0;
        while(n[j]>1) ++j;
        assert(j<=H);
        return size_at(H-j)/(n[j]?2:1);
    }
    void emit(unsigned d,unsigned phase,unsigned m,const Mark* list) {
        assert(phase<(1u<<(h-2)) && m>=required);
        unsigned f=B*list->block+list->offset;
        std::string word(d+1,'1');
        for(unsigned i=0;i<=d;i++) word[i]+=w[0][i];
        std::cout<<d<<','<<1+w[0][0]<<','<<phase<<','<<m<<','<<f;
        if(required==2) std::cout<<','<<B*list[1].block+list[1].offset;
        std::cout<<','<<mass()<<','<<word<<'\n';
    }

    template<bool Initial>
    void lift(unsigned d,unsigned k,unsigned q,unsigned flip,unsigned m,const Mark* old) {
        // At height k-1 the path has high two bits zero at the
        // start. Choose its penultimate bit and test the new one.
        const unsigned mask=(1u<<(k-2))-1;
        const unsigned blocks=(d+B-1)/B;
        const auto table=index.toggle[k].data();
        const auto prev=path[k-1];
        auto next=path[k];
        u32 carry=0;
        for(unsigned j=0;j<blocks;j++) {
            u32 p=(Initial?at[j].value[q]:prev[j])^flip;
            next[j]=p|(carry<<(k-1));
            carry^=(table[p&mask]>>ids[j])&1;
        }
        if(carry) return;
        auto out=positions[k];
        unsigned used=0;
        for(unsigned i=0;i<m;i++) {
            const auto a=old[i];
            u32 p=next[a.block];
            u32 parity=p>>(k-1);
            if(a.offset) parity^=(table[p&mask]>>index.part[ids[a.block]][a.offset/2])&1;
            if(!parity) out[used++]=a;
        }
        if(used<required) return;
        stats[d].hits[k]++;
        if(k==h) emit(d,next[0],used,out);
        else {
            lift<false>(d,k+1,0,0,used,out);
            lift<false>(d,k+1,0,1u<<(k-2),used,out);
        }
    }

    using Matches=std::array<u64,M/64>;
    inline Matches fixed(unsigned b,unsigned id) const {
        Matches bits{};
        const U16* l=at[b].value;
        const U16* r=index.inverse[id].value;
        for(unsigned j=0;j<M;j+=64) {
#if defined(__AVX512BW__) && !defined(KOLA_PORTABLE)
            const u64 u=_mm512_cmpeq_epu16_mask(_mm512_load_si512(l+j),_mm512_load_si512(r+j));
            const u64 v=_mm512_cmpeq_epu16_mask(_mm512_load_si512(l+j+32),_mm512_load_si512(r+j+32));
            bits[j/64]=u|(v<<32);
#else
            for(unsigned i=0;i<64;i++) if(l[j+i]==r[j+i]) bits[j/64]|=u64(1)<<i;
#endif
        }
        return bits;
    }
    template<bool add>
    void markers(unsigned d,const Matches& list) {
        for(unsigned j=0;j<list.size();j++) for(u64 z=list[j];z;z&=z-1) {
            unsigned q=j*64+__builtin_ctzll(z);
            auto& a=earlier[q];
            if(add) {
                if(d>=first && a.size()>=required) {
                    stats[d].hits[K]++;
                    if(h==K) emit(d,q,a.size(),a.data());
                    else {
                        lift<true>(d,K+1,q,0,a.size(),a.data());
                        lift<true>(d,K+1,q,1u<<(K-2),a.size(),a.data());
                    }
                }
                a.push_back({U16(d/B),U16(d%B)});
            } else {
                assert(!a.empty() && a.back().block*B+a.back().offset==d);
                a.pop_back();
            }
        }
    }
    void explore(unsigned d,unsigned rem) {
        assert(n[0]==d && rem<(1u<<(d%B)));
        unsigned b=d/B,r=d%B;
        for(unsigned x=0;x<2;x++) {
            int top=append(0,x);
            if(top<0) continue;
            bool eligible=d && !(d&1) && x==w[0][0];
            Matches hits{};
            if(!(d&1) && d>=first) ++stats[d].words;
            if(eligible) {
                if(d>=first) ++stats[d].equal;
                unsigned end=32;
                if(r) {
                    unsigned v=index.which[(1u<<r)|rem];
                    assert(v);
                    ids[b]=end=v-1;
                }
                hits=fixed(b,end);
                markers<true>(d,hits);
            }
            if(d<last) {
                unsigned next=rem|(x<<r);
                if(r==B-1) {
                    unsigned v=index.which[(1u<<B)|next];
                    assert(v);
                    ids[b]=v-1;
                    const auto* move=index.step[v-1];
                    for(unsigned i=0;i<M;i++) at[b+1].value[i]=move[at[b].value[i]];
                    next=0;
                }
                explore(d+1,next);
            } else if(!(++leaves%131072)) {
                std::fprintf(stderr,"%llu leaves, CPU %.3f\n",
                             static_cast<unsigned long long>(leaves),
                             double(std::clock())/CLOCKS_PER_SEC);
                std::cout.flush();
            }
            if(eligible) markers<false>(d,hits);
            for(int j=0;j<=top;j++) --n[j];
        }
    }

    void run(std::ofstream& audit) {
        std::cout<<"lag,seed,phase,inside,first,";
        if(required==2) std::cout<<"second,";
        std::cout<<"mass,word\n";
        explore(0,0);
        audit<<"lag,words,equal_ends";
        for(unsigned k=K;k<=h;k++) audit<<(required==2?",quadruples":",triples")<<k;
        audit<<'\n';
        for(unsigned d=first;d<=last;d+=2) {
            const auto& z=stats[d];
            audit<<d<<','<<z.words<<','<<z.equal;
            for(unsigned k=K;k<=h;k++) audit<<','<<z.hits[k];
            audit<<'\n';
        }
        assert(leaves==stats[last].words);
        std::cerr<<leaves<<" leaves, CPU "<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
        assert(audit.flush() && std::cout.flush());
    }
};
}
int main(int argc,char** argv) {
    const bool four=argc==6 && std::string(argv[5])=="--four";
    if(argc!=5 && !four) return 2;
    unsigned h=std::stoul(argv[1]),a=std::stoul(argv[2]),b=std::stoul(argv[3]);
    if(h<K || h>H || a<2 || a>b || b>D || (a&1) || (b&1)) return 2;
    std::ofstream audit(argv[4]);
    if(!audit) return 2;
    Engine search(h,a,b,four);
    search.run(audit);
}
