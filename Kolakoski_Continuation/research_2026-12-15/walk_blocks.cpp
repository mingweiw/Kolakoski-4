// Reachable colors with the full eightfold symmetry at a fixed height.
// A group of 64 targets contains all eight orientations of the last
// three bits and a contiguous interval of eight earlier combinations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <memory>
#include <fstream>
#include <string>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

#include "walk_inverse.hpp"

// Store a list as the lexicographic index of its first h-3 bits
// followed by a three-bit orientation in the original order.
inline U flip(U x,int h) {
    x=((x&0x5555555555555555ull)<<1)|((x>>1)&0x5555555555555555ull);
    x=((x&0x3333333333333333ull)<<2)|((x>>2)&0x3333333333333333ull);
    x=((x&0x0f0f0f0f0f0f0f0full)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0full);
    return __builtin_bswap64(x)>>(64-h);
}
template<int cap,bool positive=false>
struct LexAction {
    static_assert(cap>=3 && cap<=31);
    std::array<std::vector<Row>,cap+1> table;
    LexAction() {
        PhaseMaps<3,positive> base;
        table[3]=base.table[3];
        for (int h=4;h<=cap;++h) {
            auto &v=table[h];
            const I half=I(1)<<(h-4);
            v.resize(2*half);
            for (I i=0;i<2*half;++i) {
                const I b=1-(i/half),c=positive ? 1-b : b, hi=(half*b)<<3;
                const I j=table[h-1][i&(half-1)][c];
                v[i]={hi+j,hi+I(use(j,c,h-1))};
            }
        }
    }
    inline U use(U z,unsigned a,int h) const {
        I x=table[h][z>>3][a];
        return x^I(z&7)^((z&1)&(x>>1)) * 4;
    }
    inline U original(U x,unsigned a,int h) const {
        assert(h<=cap);
        const U z=use(flip(x,h-3)<<3,a,h);
        return ((z&7)<<(h-3)) | flip(z>>3,h-3);
    }
};



// For long lists, integrate the digit through the initial h-cap
// colors. The resulting word acts on the cap remaining colors.
// Raster through nearby states so the word and its tables are reused.
template<int cap,bool positive=false>
struct Moves : LexAction<cap,positive> {
    static constexpr I mask=(1u<<cap)-1;
    static constexpr int extent=36;
    struct Code {
        U high;
        std::vector<const I*> actions;
    };
    std::array<std::vector<I>,6> table2;
    std::array<std::vector<std::array<Code,2>>,extent+1> words;
    Moves() {
        for (int r=0;r<6;++r) {
            auto& v=table2[r];
            v.resize(1u<<(cap-3));
            for (I i=0;i<v.size();++i) {
                const I x=this->table[cap][i][r<2 ? r : r&1];
                v[i]=r<2 ? x : this->use(x,(r-2)>>1,cap);
            }
        }
        for (int h=cap+1;h<=extent;++h) {
            auto& codes=words[h];
            codes.resize(I(1)<<(h-cap));
            for (I j=0;j<codes.size();++j) for (I a=0;a<2;++a) {
                auto& code=codes[j][a];
                std::vector<I> text{a};
                code.high=0;
                for (int bit=h-cap-1;bit>=0;--bit) {
                    I c=(j>>bit)&1;
                    std::vector<I> next;
                    for (I d:text) {
                        next.insert(next.end(),1+d,positive ? c : 1-c);
                        c=1-c;
                    }
                    code.high=code.high*2+c;
                    next.swap(text);
                }
                code.high<<=cap;
                for (I t=0;t<text.size();t+=2) {
                    I code2=text[t]+(t+1<text.size() ? 2+2*text[t+1] : 0);
                    code.actions.push_back(table2[code2].data());
                }
            }
        }
    }
    inline U move(U i,unsigned a,int h) const {
        if (h<=cap) return this->table[h][i][a];
        const auto& code=words[h][i>>(cap-3)][a];
        I x=(i<<3)&mask;
        for (const I* tab:code.actions) {
            const I y=tab[x>>3];
            x=y^(x&7)^(((x&1)&(y>>1))<<2);
        }
        return code.high+x;
    }
};

struct Counts {
    U bad=0,total=0,witness=0,worst=0;
    int most=0;
    inline void mark(U i,U m,int h) {
        if (!m) return;
        ++bad;
        int n=__builtin_popcountll(m);
        total+=n;
        if (n>=most) {
            i=flip(i,h-3);
            if (n==most && i>witness) return;
            most=n;
            witness=i;
            worst=m;
        }
    }
};


// Omit zero masks once most inputs already reach all targets.
// Values are appended in increasing order of the index. A bitmap
// locates the current index and rank counts older entries. For
// very sparse levels it is cheaper to keep the indices themselves.
struct Layer {
    U size;
    std::unique_ptr<U[]> masks;
    std::vector<U> bits, indices;
    std::vector<I> rank;
    Counts stats;
    int h;
    bool plain,thin;
    Layer(int height,U limit):size(U(1)<<(height-3)),h(height),
          plain(height<=28 && limit>=size/2),
          thin(!plain && (height>32 || limit<=size/512)) {
        assert(height<=36 && limit<=size);
        masks.reset(new U[plain ? size : limit]);
        if (plain) std::fill(masks.get(),masks.get()+size,U(0));
        if (thin) indices.reserve(limit);
        else if (!plain) bits.resize((size+63)/64);
    }
    inline void add(U i,U v) {
        if (plain) masks[i]=v;
        if (!v) return;
        if (!plain) {
            masks[stats.bad]=v;
            if (thin) indices.push_back(i);
            else bits[i>>6]|=U(1)<<(i&63);
        }
        stats.mark(i,v,h);
    }
    void finish() {
        if (bits.empty()) return;
        rank.resize(bits.size());
        I seen=0;
        for (U j=0;j<bits.size();++j) {
            rank[j]=seen;
            seen+=__builtin_popcountll(bits[j]);
        }
        assert(seen==stats.bad);
    }
    inline U get(U j) const {
        const U i=j>>3;
        if (plain) return permute(masks[i],j&7);
        if (thin) {
            auto p=std::lower_bound(indices.begin(),indices.end(),i);
            if (p==indices.end() || *p!=i) return 0;
            return permute(masks[p-indices.begin()],j&7);
        }
        const U word=bits[i>>6], flag=U(1)<<(i&63);
        if (!(word&flag)) return 0;
        return permute(masks[rank[i>>6]+__builtin_popcountll(word&(flag-1))],j&7);
    }
    template<class F>
    void visit(F f) const {
        if (plain) {
            for (U i=0;i<size;++i) if (masks[i]) f(i,masks[i]);
        } else if (thin) {
            for (U q=0;q<indices.size();++q) f(indices[q],masks[q]);
        } else {
            U q=0;
            for (U j=0;j<bits.size();++j) {
                for (U w=bits[j];w;w&=w-1)
                    f((j<<6)+__builtin_ctzll(w),masks[q++]);
            }
            assert(q==stats.bad);
        }
    }
};
template<int cap,bool three>
void search(const Moves<cap>& inv,const Moves<cap,true>* forward,int k,int offset,bool keys,
            int report, std::ofstream& out) {
    const I group=1u<<(k-3);
    Layer current(k,group);
    for (I i=0;i<group;++i) {
        U v=~U(0);
        auto reach=[&](I z) {
            int p=int(z&(group-1))-offset;
            if (0<=p && p<8) v&=~(U(1)<<(8*(z/group)+p));
        };
        const I r=flip(i,k-3);
        reach(r);
        if (keys) {
            I c=1-(r&1);
            reach(c+2*inv.original(r>>1,c,k-1));
        }
        current.add(i,v);
    }
    for (int h=k; ;++h) {
        assert(h==current.h);
        const U size=current.size;
        const Counts stats=current.stats;
        unsigned q=stats.worst ? __builtin_ctzll(stats.worst) : 0;
        unsigned target=stats.worst ? offset+(q&7)+group*(q>>3) : 0;
        std::printf("%d,%d,%d,%d,%llu,%llu,%llu,%d,%llu,%u\n",offset,8,k,h-k+int(keys),
            (unsigned long long)size*8,(unsigned long long)stats.bad*8,
            (unsigned long long)stats.total*8,64-stats.most,(unsigned long long)stats.witness,target);
        std::fflush(stdout);
        if (h>=23) std::fprintf(stderr,"group %d h %d active %llu CPU %.2f s\n",
            offset,h,(unsigned long long)stats.bad,double(std::clock())/CLOCKS_PER_SEC);
        if (h-k+int(keys)==report) {
            U total=0;
            current.visit([&](U i,U m) {
                const U rep=flip(i,h-3);
                while (m) {
                    const unsigned bit=__builtin_ctzll(m);
                    const unsigned target=offset+(bit&7)+group*(bit>>3);
                    out<<k<<','<<report<<','<<rep<<','<<target<<'\n';
                    m&=m-1;
                    ++total;
                }
            });
            assert(total==stats.total && out);
        }
        if (!stats.bad) break;
        Layer next(h+1,2*stats.bad);
        for (unsigned c=0;c<2;++c) current.visit([&](U i,U m) {
            m&=current.get(inv.move(i,1-c,h));
            if (three && m) m&=current.get(forward->move(i,c,h));
            next.add(i+size*c,m);
        });
        next.finish();
        current=std::move(next);
    }
}

int main(int argc,char** argv) {
    if (argc!=5 && argc!=7) return 2;
    const int k=std::stoi(argv[1]), lo=std::stoi(argv[3]), hi=std::stoi(argv[4]);
    const std::string mode=argv[2];
    if (k<6 || k>11 || (k==11 && mode!="padded") ||
        lo<0 || lo%8 || hi%8 || lo>=hi || hi>(1<<(k-3))) return 2;
    const bool keys=mode=="keys";
    if (!keys && mode!="colors" && mode!="padded") return 2;
    std::ofstream out;
    int report=-1;
    if (argc==7) {
        report=std::stoi(argv[5]);
        if (report<int(keys)) return 2;
        out.open(argv[6]);
        if (!out) return 2;
        out<<"k,steps,representative,target\n";
    }
    std::puts("low,count,k,steps,inputs,failed_inputs,missing_pairs,min_reached,first_input,first_missing");
    constexpr int cap=24;
    const Moves<cap> inv;
    if (mode=="padded") {
        const Moves<cap,true> forward;
        for (int start=lo;start<hi;start+=8) search<cap,true>(inv,&forward,k,start,true,report,out);
    } else {
        for (int start=lo;start<hi;start+=8) search<cap,false>(inv,nullptr,k,start,keys,report,out);
    }
    if (argc==7) {
        out.close();
        if (!out) return 3;
    }
}
