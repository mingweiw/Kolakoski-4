// Exact record scores over every finite smooth word at every prefix.
// ./factor_scores k H [dense]    X=2^k, stop if a code repeats at H.
// A second independent traversal is available with --forward.
// See word_parity.md, completion.md and class_counts.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Keep assertions on
#endif

namespace {
using u32=std::uint32_t;
using u64=std::uint64_t;
using i64=std::int64_t;
using wide=__uint128_t;

constexpr u64 umax=std::numeric_limits<u64>::max();
constexpr wide wmax=~wide(0);

int width(u64 x) { return x?64-__builtin_clzll(x):0; }
wide square(u64 x) { return wide(x)*x; }

// a/b compared to c/d. Continued fractions avoid any 256-bit product.
int compare(wide a,wide b,wide c,wide d) {
    if ((a|b|c|d)<=umax) return int(a*d>c*b)-int(a*d<c*b);
    for (;;) {
        wide x=a/b,y=c/d;
        if (x!=y) return x>y?1:-1;
        a%=b; c%=d;
        if (!a||!c) return int(a!=0)-int(c!=0);
        std::swap(a,d); std::swap(b,c);
    }
}

struct Record {
    wide a=1,b=1,cap=wmax;
    u64 floor=1,n=0,key=0,den=1;
    i64 value=0;
    int height=0,seed=0,offset=0;
    void offer(wide x,wide y,u64 pos,int h,u64 c,int t,int shift,u64 d,i64 v) {
        if (y>cap||x<floor*y) return;
        const int cmp=compare(x,y,a,b);
        if (cmp<0||(!cmp&&pos>=n)) return;
        assert(y&&x/y<=umax);
        a=x; b=y; floor=u64(x/y); cap=wmax/floor;
        n=pos; height=h; key=c; seed=t; offset=shift; den=d; value=v;
    }
};

enum {Parity,Excess,Deficit};
struct Results {
    u64 X;
    std::vector<std::array<Record,6>> band;
    explicit Results(int k):X(u64(1)<<k),band(k+1) {}
    void positive(int K,u64 n,int h,u64 c,int t,u64 d,u64 g,i64 s) {
        if (n>X||g<2) return;
        auto* r=band[width(n-1)].data()+3*K;
        if (s>1||s< -1) {
            wide p=square(s>0?s:-s);
            assert(p<=umax||d<=u64(1)<<50);
            r[Parity].offer(p*d,n+d,n,h,c,t,0,d,s);
        }
        const wide u=wide(g)*d;
        if (u<=n) return;
        assert(u<=umax);
        r[Excess].offer(square(u64(u)-n),wide(d)*(n+d),n,h,c,t,0,d,i64(g));
    }
    void negative(int K,u64 n,int h,u64 c,int t,int shift,u64 d,u64 g) {
        if (n<=d||n>X||wide(g)*d>=n) return;
        auto& r=band[width(n-1)][3*K+Deficit];
        r.offer(square(n-g*d),wide(d)*(n+d),n,h,c,t,shift,d,i64(g));
    }
    // A count g persists from lo until just before the next start, hi.
    // No deficit can beat the baseline 1 at n<=d.
    void interval(int K,u64 lo,u64 hi,int h,u64 c,int t,int shift,u64 d,u64 g) {
        hi=std::min(hi,X);
        if (hi<=d||hi<lo||wide(g)*d>=hi) return;
        negative(K,hi,h,c,t,shift,d,g);
        for (u64 z=u64(1)<<width(std::max(lo-1,d));z<hi;z*=2)
            negative(K,z,h,c,t,shift,d,g);
    }
    void write() {
        std::puts("word,score,k,n,h,code,seed,shift,d,value");
        const char* names[]={"parity","excess","deficit"};
        for (unsigned k=0;k<band.size();++k) for (int i=0;i<6;i++) {
            auto& r=band[k][i];
            if (k) {
                auto& prev=band[k-1][i];
                if (compare(r.a,r.b,prev.a,prev.b)<=0) r=prev;
            }
            std::printf("%c,%s,%u,%lu,%d,%lu,%d,%d,%lu,%ld\n",
                    i<3?'W':'K',names[i%3],k,r.n,r.height,r.key,r.seed,r.offset,r.den,r.value);
        }
    }
};

// Backward scan uses ends of runs. Forward scan instead stores the letters.
struct Bits {
    std::vector<u64> data,base;
#ifdef KOLA_FACTOR_COMPACT
    // One absolute count per 65536 positions, then 16-bit word deltas.
    std::vector<std::uint16_t> relative;
#endif
    void set(u64 j) { data[j>>6]|=u64(1)<<(j&63); }
    int get(u64 j) const { return (data[j>>6]>>(j&63))&1; }
    u64 rank(u64 j) const {
#ifdef KOLA_FACTOR_COMPACT
        const u64 prefix=base[j>>16]+relative[j>>6];
#else
        const u64 prefix=base[j>>6];
#endif
        return prefix+__builtin_popcountll(data[j>>6]&((u64(1)<<(j&63))-1));
    }
    Bits(u64 X,bool forward):data((X>>6)+1) {
#ifdef KOLA_FACTOR_COMPACT
        base.resize((X>>16)+1);
        relative.resize(data.size());
#else
        base.resize(data.size());
#endif
        if (forward) {
            set(0);set(1);
            for (u64 i=1,j=2;j<X;++i) {
                int x=get(i);
                if (!(i&1)) {set(j); if (x) set(j+1);}
                j+=1+x;
            }
        } else {
            int flip=0;
            for (u64 i=0,j=0;j<X;++i) {
                j+=2-flip;set(j-1);
                flip^=get(i);
            }
        }
#ifdef KOLA_FACTOR_COMPACT
        u64 sum=0;
        for (u64 i=0;i<data.size();i++) {
            if (!(i&1023)) base[i>>10]=sum;
            const u64 delta=sum-base[i>>10];
            assert(delta<65536);
            relative[i]=static_cast<std::uint16_t>(delta);
            sum+=__builtin_popcountll(data[i]);
        }
#else
        for (u64 i=1;i<data.size();i++) base[i]=base[i-1]+__builtin_popcountll(data[i-1]);
#endif
    }
};

// A letter x at incoming color b emits b and, if x=2, its opposite.
// This places the extra singleton on the left and removes the last site.
// Lengths on one digit give R+1 for the two singleton seed classes.
struct Step {u32 length,next;};
using Row=std::array<Step,2>;
using Shift=std::array<u32,3>;
struct Margins {
    std::vector<std::vector<Shift>> table;
    std::vector<u64> special;
    explicit Margins(int depth):table(depth+1),special(depth+1) {
        std::vector<Row> prior(1,Row{{{1,0},{1,0}}});
        table[0].resize(1);
        for (int h=1;h<=depth;h++) {
            const u32 size=1u<<h;
            auto& R=table[h]; R.resize(size);
            std::vector<Row> after(size);
            for (u32 c=0;c<size;c++) {
                const u32 b=c&1,z=c>>1;
                auto u=prior[z][b],v=prior[u.next][b^1];
                after[c][0]={u.length,2*u.next+(b^1)};
                after[c][1]={u.length+v.length,2*v.next+(b^1)};
                R[c]={u.length-1,u.length-1,u.length+v.length-1};
            }
            const u64 last=special[h-1];
            special[h]=last+(u64(table[h-1][last][2]&1)<<(h-1));
            assert(R[special[h]][2]>=u32(std::min(h,2)));
            prior.swap(after);
        }
    }
    int shift(int K,int h,u64 c,int t) const {
        const int r=table[h][c][t];
        if (t!=2||!h||c!=special[h]) return r;
        if (K&&h==1) return r;
        return r-1-K;
    }
};

// K has one extra occurrence at its origin for the bispecial words
// 1, 12 and 1221. All other right-special prefixes come from W.
bool initial(int h,u64 c,int t) {
    return h==0?t==1:h==1&&!c&&(t==0||t==2);
}

struct Totals { u64 g=0; i64 s=0; };
struct Cell { Totals a[2]; };
struct Seen { u64 last[2]={0,0}; };
struct Level {
    std::vector<Cell> dense;
    std::vector<Seen> seen;
    std::unordered_map<u64,Cell> sparse;
    u64 d=1,events=0,prefix=1;
    i64 alternate=1;
};

#ifdef KOLA_FACTOR_SKIP
// A sufficient integer test for all six scores to be at most three.
// The six strictly better witnesses at the earlier cutoff are checked
// in this very scan before printing. All earlier cutoffs are unfiltered.
struct Guard {
    static constexpr u64 first=u64(1)<<20;
    struct Limit {u64 parity,error;};
    Limit bins[17][2][37]{};
    static u64 root(wide v) {
        u64 x=0;
        for (u64 y=u64(1)<<35;y;y>>=1) if (square(x+y)<=v) x+=y;
        assert(square(x)<=v&&square(x+1)>v);
        return x;
    }
    Guard() {
        u64 p=1;
        for (int h=0;h<=16;h++,p*=3) for (int t=0;t<=1;t++) {
            const u64 d=p*(1+t);
            for (int b=20;b<=36;b++) {
                const u64 y=u64(1)<<b;
                const u64 cost=d+(u64(1)<<h)+1;
                const u64 a=root(wide(9)*(d+y)/d);
                const u64 z=root(wide(9)*d*(d+y));
                assert(a>1 && z>cost);
                bins[h][t][b]={a-1,z-cost};
            }
        }
    }
    bool skip(u64 j,int h,int t,u64 d,Totals x) const {
        if (j<=first||h>16) return false;
        const auto& m=bins[h][t!=0][width(j)-1];
        // d <= 2*3^16, g <= 2^36, and |s| <= g. Unsigned wrap
        // in the two interval tests checks the lower endpoints too.
        return u64(x.s)+m.parity<=2*m.parity && x.g*d-j+m.error<=2*m.error;
    }
    void certify(const Results& result) const {
        if (result.X<=first) return;
        for (int i=0;i<6;i++) {
            bool found=false;
            for (int b=0;b<=20;b++) {
                const auto& r=result.band[b][i];
                if (compare(r.a,r.b,9,1)>0) found=true;
            }
            assert(found);
        }
    }
};
#endif

struct Search {
#ifdef KOLA_FACTOR_SKIP
    Guard guard;
#endif
    int H,D;
    u64 X;
    Margins margins;
    Results best;
    std::vector<Level> rows;
    Search(int k,int height,int depth):H(height),D(depth),X(u64(1)<<k),
            margins(D),best(k),rows(H+1) {
        for (int h=0;h<=H;h++) {
            auto& x=rows[h];
            if (h) x.d=3*rows[h-1].d;
            if (h<=D) {
                x.dense.resize(u64(1)<<h);
                if (x.d<X) x.seen.resize(u64(1)<<h);
            } else assert(x.d>=X);
        }
    }
    void visit(u64 j,int h,u64 c,int t,u64 d,Totals x,u64 previous) {
#ifdef KOLA_FACTOR_SKIP
        if (guard.skip(j,h,t,d,x) && (d>Guard::first || previous>Guard::first)) return;
#endif
        const bool e=initial(h,c,t);
        best.positive(0,j+1,h,c,t,d,x.g,x.s);
        best.positive(1,j+2,h,c,t,d,x.g+e,e-x.s);
        if (d>=X) return;
        for (int K=0;K<2;K++) {
            const int shift=margins.shift(K,h,c,t);
            const u64 lower=previous?previous+K+shift:d+1;
            best.interval(K,lower,j+K+shift,h,c,t,shift,d,x.g-1+K*e);
        }
    }
    void hit(u64 j,int h,u64 c,int f) {
        auto& l=rows[h];
        Cell& v=h<=D?l.dense[c]:l.sparse[c];
        if (h==H) assert(v.a[0].g==0&&v.a[1].g==0);
        auto& x=v.a[f];
        x.g++; x.s+=1-2*int(j&1);
        u64 last=0,other=0;
        if (l.d<X) {
            auto& u=l.seen[c];
            last=u.last[f]; other=u.last[f^1];
            assert(last<=j&&(!h||other<=j));
            u.last[f]=j+1;
        }
        visit(j,h,c,f+1,2*l.d,x,last);
        if (h) {
            const auto& y=v.a[f^1];
            visit(j,h,c,0,l.d,Totals{x.g+y.g,x.s+y.s},std::max(last,other));
        }
        l.events++;
    }
    void marked(u64 j,int h) {
        assert(h<H);
        auto& v=rows[h];
        v.prefix++; v.alternate+=1-2*int(j&1);
        for (int K=0;K<2;K++) best.positive(K,j+1,h,0,3,2*v.d,v.prefix,v.alternate);
    }
    void finish() {
        for (int h=0;h<=H;h++) {
            auto& v=rows[h];
            std::fprintf(stderr,"h %d visits %lu prefix %lu groups %lu\n",
                h,v.events,v.prefix,h<=D?v.dense.size():v.sparse.size());
            if (v.d>=X) continue;
            for (u64 c=0;c<v.dense.size();c++) {
                const auto& u=v.dense[c];
                const auto& s=v.seen[c];
                for (int t=!h;t<=2;t++) {
                    const u64 d=t?2*v.d:v.d;
                    if (d>=X) continue;
                    const u64 g=t?u.a[t-1].g:u.a[0].g+u.a[1].g;
                    const u64 last=t?s.last[t-1]:std::max(s.last[0],s.last[1]);
                    for (int K=0;K<2;K++) {
                        const int shift=margins.shift(K,h,c,t);
                        best.interval(K,last?last+K+shift:d+1,X,h,c,t,shift,d,
                                      g+K*initial(h,c,t));
                    }
                }
            }
        }
#ifdef KOLA_FACTOR_SKIP
        guard.certify(best);
#endif
        best.write();
    }
    void progress(u64 j) {
        if (!(j&(j-1))||!(j%u64(1<<27)))
            std::fprintf(stderr,"root %lu CPU %.3f\n",j,double(std::clock())/CLOCKS_PER_SEC);
    }
    void backward(const Bits& E) {
        for (u64 j=0,rj=0;j<X;j++) {
            const int f=1-(rj&1);
            hit(j,0,0,f);
            if (E.get(j)) {
                u64 i=rj+1,c=0;
                for (int h=1;h<=H;h++) {
                    const u64 q=E.rank(i);
                    c=2*c+(i&1);
                    hit(j,h,c,1-(q&1));
                    if (!E.get(i)) break;
                    i=q+1;
                }
                ++rj;
            }
            if (f&&j) {
                u64 i=j;
                for (int h=1;h<=H&&E.get(i-1);h++) {
                    i=E.rank(i);
                    if ((i&1)||(E.rank(i)&1)) break;
                    marked(j,h);
                }
            }
            progress(j+1);
        }
    }
    void forward(const Bits& W) {
        for (u64 i=0;i<X;i++) {
            const int f=W.get(i);
            hit(i,0,0,f);
            if (!i) continue;
            u64 j=i,c=0;
            for (int h=1;h<=H;h++) {
                c|=(j&1)<<(h-1);
                j+=W.rank(j)-1;
                if (j>=X) break;
                hit(j,h,c,f);
            }
            j=i;
            for (int h=1;f&&h<=H&&!(j&1);h++) {
                j+=W.rank(j);
                if (j>=X) break;
                marked(j,h);
            }
            progress(i+1);
        }
    }
};
}

int main(int argc,char** argv) {
    bool forward=argc>1&&std::string(argv[argc-1])=="--forward";
    if (forward) --argc;
    if (argc!=3&&argc!=4) return 2;
    const int k=std::stoi(argv[1]),h=std::stoi(argv[2]);
    if (k<2||k>36||h<3||h>38) return 2;
    int dense=0;
    for (u64 d=3;d<(u64(1)<<k);d*=3) ++dense;
    if (argc==4) dense=std::stoi(argv[3]);
    if (dense<0||dense>=h||dense>24) return 2;
    Bits bits(u64(1)<<k,forward);
    Search scan(k,h,dense);
    if (forward) scan.forward(bits);
    else scan.backward(bits);
    scan.finish();
}
