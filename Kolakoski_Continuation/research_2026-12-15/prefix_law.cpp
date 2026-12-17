// ./prefix_law N h cap interior.bin edges.csv levels.csv > law.csv
// Optionally add thresholds.txt short.csv to enumerate the short codes
// needed for the simultaneous appearance function. An optional final
// filename receives the four quadratic sums, independently of thresholds.
//
// Exact all-word comparison against the canonical law, for both W and K.
// The binary file is the byte array written by coverage --counts.
// See prefix_law.md. Keep assertions in production.
#include "coverage.hpp"
#include "two_flips.hpp"

#include <array>
#include <fstream>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <type_traits>

#ifdef NDEBUG
#error Assertions are part of the computation.
#endif

namespace {
using namespace kola;
using i64=std::int64_t;
using i128=__int128_t;
using Byte=std::uint8_t;

void decimal(std::ostream& out,i128 number) {
    assert(number>=0);
    char buf[48];
    int k=48;
    do {
        buf[--k]=char('0'+number%10);
        number/=10;
    } while (number);
    out<<',';
    out.write(buf+k,48-k);
}

// For the given cut, the lengths added on the right under the
// minimum rule (exposed 1 or 2) and the maximum rule respectively.
struct Flank { u32 one,two,all; };

struct Fringes {
    LargeTable<u64> values{0};
    u32 mask=0;
    Dictionary dict{0}; // one height shorter
    static constexpr u32 low=(1u<<21)-1;

    static u64 pack(Flank f) {
        assert(f.one<=f.all && f.two<=f.all && f.all<=low);
        return f.one|(u64(f.two)<<21)|(u64(f.all)<<42);
    }
    static Flank unpack(u64 r) {
        return {u32(r)&low,u32(r>>21)&low,u32(r>>42)};
    }
    Flank at(u32 x) const { return unpack(values[x&mask]); }

    // x is phase divided by two. The next (right) guard, if used,
    // is the digit given by x's low bit. Otherwise the newly exposed
    // digit is the opposite color.
    explicit Fringes(int h) {
        for (int j=1;j<=h;++j) {
            if (j==2) dict=Dictionary(1);
            else if (j>2) dict.grow();
            const u32 count=1u<<(j-1);
            LargeTable<u64> next(count);
            assert(dict.depth==j-1);
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) if(count>=(1u<<19))
            #endif
            for (u32 x=0; x<count; ++x) {
                const auto step=dict.get(x);
                const auto a=at(x>>1);
                const auto b=at(step.next>>1);
                const auto with=step.length+((x&1) ? b.two : b.one);
                const auto without=(x&1) ? a.one : a.two;
                next[x]=pack({with,without,step.length+b.all});
            }
            mask=count-1;
            values.swap(next);
            if (j>=26) std::fprintf(stderr,"fringes %d, CPU %.1fs\n",j,
                                     double(std::clock())/CLOCKS_PER_SEC);
        }
    }
};

// One contribution for a word. The first three fields are independent
// checks after summing. The last pair checks the missing rectangles.
struct alignas(64) Totals {
    i64 words, target, actual, shortage, below, missing, missing_mass, pad;
    i128 raw, mixed, predicted, weighted;

    static Totals single(i64 c, i64 e, i64 inverse) {
        // The fixed multiple bounds every signed accumulator, even
        // during range updates. See prefix_law.md.
        assert(c>=0 && e>=1 && c<=16*e && inverse>0);
        return {1,e,c,std::max(e-c,i64(0)),c<e?e:0,c==0,c==0?e:0,0,
                i128(c)*c,i128(c)*e,i128(e)*e,i128(c)*c*inverse};
    }
    Totals& operator+=(const Totals& b) {
        words+=b.words; target+=b.target; actual+=b.actual; shortage+=b.shortage;
        below+=b.below; missing+=b.missing; missing_mass+=b.missing_mass;
        raw+=b.raw; mixed+=b.mixed; predicted+=b.predicted; weighted+=b.weighted;
        return *this;
    }
    Totals& operator-=(const Totals& b) {
        words-=b.words; target-=b.target; actual-=b.actual; shortage-=b.shortage;
        below-=b.below; missing-=b.missing; missing_mass-=b.missing_mass;
        raw-=b.raw; mixed-=b.mixed; predicted-=b.predicted; weighted-=b.weighted;
        return *this;
    }
};
Totals operator+(Totals a,const Totals& b) { return a+=b; }

// Only a small number of word classes touch either end. Keep the
// differences for these corrections sparse even at very large caps.
template<bool sparse>
struct Tents {
    u32 cap;
    std::conditional_t<sparse,std::map<u32,Totals>,std::vector<Totals>> diff;
    Totals rise{}, total{};
    explicit Tents(u32 n):cap(n) {
        if constexpr (!sparse) diff.resize(n+2);
    }

    inline void box(u32 first,u32 dx,u32 dy,const Totals& t) {
        if (first>cap) return;
        diff[first]+=t;
        if (first+dx<cap) diff[first+dx+1]-=t;
        if (first+dy<cap) diff[first+dy+1]-=t;
        if (first+dx+dy+2<=cap) diff[first+dx+dy+2]+=t;
    }
    Totals read(u32 n) {
        if constexpr (sparse) {
            auto it=diff.find(n);
            if (it!=diff.end()) rise+=it->second;
        } else rise+=diff[n];
        total+=rise;
        return total;
    }
};

struct Tile { u64 pos; u32 key,width; };
struct Border {
    std::vector<Tile> head, tail;
    u64 sites;
    u64 span() const { return tail.back().pos+tail.back().width; }
    explicit Border(u64 size):sites(size) {}

    template<typename C>
    void load(const char* name,LargeTable<C>& counts) {
        std::ifstream src(name);
        std::string line;
        if (!std::getline(src,line) || line!="ordinal,position,key,width,interior")
            throw std::runtime_error("invalid edge list");
        Tile t;
        u64 ordinal=0,prev=0;
        int interior;
        char a,b,c,d;
        while (src>>ordinal>>a>>t.pos>>b>>t.key>>c>>t.width>>d>>interior) {
            assert(a==',' && b==',' && c==',' && d==',' && t.key<counts.size());
            assert((counts[t.key]!=0)==bool(interior));
            if (ordinal<3) {
                assert(ordinal==head.size());
                head.push_back(t);
            } else {
                if (!tail.empty()) assert(ordinal==prev+1);
                tail.push_back(t);
            }
            prev=ordinal;
        }
        assert(src.eof() && head.size()==3 && tail.size()==8);
        u64 sum=0;
        for (C x:counts) sum+=x;
        assert(sum+11==ordinal+1);
        for (auto range:{&head,&tail}) for (auto x:*range) {
            assert(counts[x.key]<std::numeric_limits<C>::max());
            ++counts[x.key];
        }
        trim(counts);
    }

    template<typename C>
    void trim(LargeTable<C>& counts) {
        while (!tail.empty() && tail.back().pos>sites) {
            const auto key=tail.back().key;
            assert(counts[key]>0);
            --counts[key];
            tail.pop_back();
        }
        assert(head.size()>=3 && tail.size()>=4 && head.front().pos==0 && span()>sites);
        head.resize(3);
        tail.erase(tail.begin(),tail.end()-4);
        assert(head.back().pos+head.back().width<=tail.front().pos);
    }

    // The same seven potentially clipped driver positions suffice at
    // every height. After expanding the last four there are at least five.
    void expand(const Dictionary& dict) {
        for (auto list:{&head,&tail}) {
            std::vector<Tile> lower;
            for (auto t:*list) {
                const u32 key=t.key>>1;
                const auto a=dict.get(key);
                lower.push_back({t.pos,key,a.length});
                if (t.key&1) {
                    const u32 k=a.next|(key&1);
                    const auto b=dict.get(k);
                    lower.push_back({t.pos+a.length,k,b.length});
                    assert(a.length+b.length==t.width);
                } else assert(a.length==t.width);
            }
            list->swap(lower);
        }
    }
};

struct Limit {
    u64 lo=~u64(0),hi=0,missing=0,least_inside=~u64(0);
    void see(u64 c) {
        lo=std::min(lo,c); hi=std::max(hi,c); missing+=c==0;
    }
};

// For an address each tile contributes one visit at every offset.
// The last tile can be incomplete, so only its final offsets lose one visit.
struct Address {
    i64 expect;
    i128 deficit=0, squares=0, distinct=0;
    void add(i64 n,i64 width) {
        assert(n>=0 && n<=16*expect);
        deficit+=i128(width)*std::max(i64(0),expect-n);
        squares+=i128(width)*n*n;
        if (n) distinct+=width;
    }
    void cut(i64 n,i64 excess) {
        assert(n>0 && excess>0);
        add(n,-excess);
        add(n-1,excess);
    }
    void write(std::ostream& out,i64 sites) const {
        assert(deficit>=0 && deficit<sites && squares>=i128(sites)*expect);
        assert(distinct>0 && distinct*expect<=sites);
        decimal(out,deficit);
        decimal(out,squares);
        decimal(out,distinct);
    }
};

struct Profile {
    int n,h;
    u32 cap;
    u64 sites;
    Border border;
    Tents<false> base;
    Tents<true> w, k;
    std::ofstream levels;
    std::ofstream shorts;
    std::ofstream pairs;
    std::array<u32,32> threshold{};
    Pile check;

    Profile(int N,int H,u32 bound,const char* path):
        n(N),h(H),cap(bound),sites(size_at(n)),border(sites),
        base(cap),w(cap),k(cap),levels(path),check(h,17) {
        levels.exceptions(std::ios::failbit|std::ios::badbit);
        levels<<"N,height,sites,cover,driver,expect,min1,max1,inside1,absent1,"
               "min2,max2,inside2,absent2,min0,max0,inside0,absent0,"
               "full_deficit,full_square,full_distinct,trit_deficit,trit_square,trit_distinct\n";
    }

    void select(const char* input,const char* output) {
        std::ifstream src(input);
        int j;
        u32 first;
        while (src>>j>>first) {
            assert(j>=1 && j<=h && !threshold[j]);
            threshold[j]=first;
        }
        assert(src.eof() && threshold[h]>0);
        shorts.open(output);
        shorts.exceptions(std::ios::failbit|std::ios::badbit);
        shorts<<"height,phase,seed,minimum,left,right\n";
    }

    // The common table charges C visits for every point. In each of
    // the two prefix conventions replace this by the visits fitting
    // in the prefix, on each cell of the endpoint partition.
    void correct(Tents<true>& out,int shift,const std::vector<u64>& pos,
                 Range r,u32 margin,i64 c,i64 e) const {
        std::vector<std::pair<i64,i64>> boxes;
        std::vector<u32> x{0,r.left+1},y{0,r.right+1};
        for (auto z:pos) {
            const i64 start=i64(z)-margin+shift;
            const i64 a=start, b=i64(sites)-start-r.minimum;
            if (a>=0 && a<r.left) x.push_back(a+1);
            if (b>=0 && b<r.right) y.push_back(b+1);
            boxes.emplace_back(a,b);
        }
        for (auto v:{&x,&y}) {
            std::sort(v->begin(),v->end());
            v->erase(std::unique(v->begin(),v->end()),v->end());
        }
        for (size_t i=1;i<x.size();++i) for (size_t j=1;j<y.size();++j) {
            const auto a=x[i-1],b=y[j-1];
            i64 number=c;
            for (auto [left,right]:boxes) number-=(a>left || b>right);
            if (number==c) continue;
            auto delta=Totals::single(number,e,sites/e);
            delta-=Totals::single(c,e,sites/e);
            out.box(r.minimum+a+b,x[i]-a-1,y[j]-b-1,delta);
        }
    }

    template<typename C>
    void corrections(int j,const LargeTable<C>& counts,const Fringes& f,
                     Limit stats[3],u64 e) {
        std::map<std::pair<u32,int>,std::vector<u64>> cells;
        for (auto list:{&border.head,&border.tail}) for (auto t:*list) {
            const auto p=t.key&~1u;
            cells[{p,0}].push_back(t.pos);
            cells[{p,1+int(t.key&1)}].push_back(t.pos);
            assert(check.step(j,t.key).length==t.width);
        }
        for (const auto& entry:cells) {
            const auto [phase,s]=entry.first;
            const auto& list=entry.second;
            const u64 count=s? u64(counts[phase|(s-1)]) :
                               u64(counts[phase])+counts[phase+1];
            assert(count>=list.size());
            stats[s].least_inside=std::min(stats[s].least_inside,count-list.size());
            const auto r=check.get(j,phase,s);
            const u32 a=check.flank(j,phase,s==2,true,false);
            const Flank test=f.at(~(phase>>1));
            assert(a==(s==2?test.two:test.one) && a+r.left==test.all);
            correct(w,0,list,r,a,count,s?e:2*e);
            correct(k,1,list,r,a,count,s?e:2*e);
        }
    }

    template<typename C>
    void measure(int j,const Fringes& f,const LargeTable<C>& count) {
        const u32 half=1u<<j;
        const i64 e=sites/size_at(j);
        const i64 inv=size_at(j);
        Address full{e}, paired{2*e};
        u64 driver=0,cover=0;
        Limit stats[3];
        // Opposite bottom colors have exactly the same four lengths.
        for (u32 z=0; z<half/2; ++z) {
            const auto bit=z&1;
            const auto first=f.dict.get(z);
            const auto last=f.dict.get(first.next|bit);
            const u32 x=2*z;
            const i64 a=count[x], b=count[x+1], c=count[x+half], d=count[x+half+1];
            const i64 l=a+c, r=b+d;
            driver+=l+r;
            cover+=(l+r)*first.length+r*last.length;
            full.add(a,first.length);
            full.add(c,first.length);
            full.add(b,first.length+last.length);
            full.add(d,first.length+last.length);
            paired.add(l,first.length);
            paired.add(r,first.length+last.length);
            stats[1].see(a); stats[1].see(c);
            stats[2].see(b); stats[2].see(d);
            stats[0].see(a+b); stats[0].see(c+d);
            const auto left=f.at(~z);
            const auto empty=f.at(z);
            const auto right1=f.at(first.next|(1-bit));
            const auto right2=f.at(last.next|(1-bit));
            auto add=[&](int s,u32 size,Flank right,i64 q,i64 v,i64 expect) {
                const auto L=s==2 ? left.two : left.one;
                const auto R=s==2 ? right.two : right.one;
                const auto m=size+L+R;
                // D_N times a cylinder is the integer expect. Throughout
                // this rectangle the offset in that expected count when
                // restricting to whole windows is strictly less than one.
                assert(u64(size+left.all+right.all-1)*expect<sites);
                if (m<threshold[j]) {
                    for (const auto phase:{x,x+half})
                        shorts<<j<<','<<phase<<','<<s<<','<<m<<','
                              <<left.all-L<<','<<right.all-R<<'\n';
                }
                if (m>cap) return;
                const i64 scale=s ? inv : inv/2;
                base.box(m,left.all-L,right.all-R,
                         Totals::single(q,expect,scale)+Totals::single(v,expect,scale));
            };
            add(0,0,empty,a+b,c+d,2*e);
            add(1,first.length,right1,a,c,e);
            add(2,first.length+last.length,right2,b,d,e);
            if (z && !(z&((1u<<27)-1))) {
                std::fprintf(stderr,"measured height %d %u/%u, CPU %.1fs\n",j,z,
                             half/2,double(std::clock())/CLOCKS_PER_SEC);
            }
        }
        assert(cover==border.span());
        const auto key=border.tail.back().key;
        full.cut(count[key],cover-sites);
        paired.cut(i64(count[key])+count[key^half],cover-sites);
        corrections(j,count,f,stats,e);
        levels<<n<<','<<j<<','<<sites<<','<<cover<<','<<driver<<','<<e;
        for (int s:{1,2,0}) {
            auto& p=stats[s];
            p.least_inside=std::min(p.lo,p.least_inside);
            levels<<','<<p.lo<<','<<p.hi<<','<<p.least_inside<<','<<p.missing;
        }
        full.write(levels,sites);
        paired.write(levels,sites);
        levels<<std::endl;
        if (shorts.is_open()) shorts.flush();
        std::fprintf(stderr,"height %d complete, %lu driver sites, CPU %.1fs\n",
                     j,driver,double(std::clock())/CLOCKS_PER_SEC);
    }

    // Each lower key is the first child of both parents with the
    // prescribed high bits. A second child has exactly one parent.
    template<typename C,typename Next>
    LargeTable<Next> project(int j,const Dictionary& table,const LargeTable<C>& input) {
        const u64 size=u64(1)<<j;
        const u32 flip=u32(size-2);
        LargeTable<Next> out(size);
        assert(input.size()==size*2);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(size>=(1u<<20))
        #endif
        for (u64 z=0;z<size;++z) {
            const u32 step=table.get(u32(z)^flip).next^flip;
            const u32 previous=(step|(z&1));
            const u64 sum=u64(input[2*z])+input[2*z+1]+input[2*previous+1];
            assert(sum<=std::numeric_limits<Next>::max());
            out[z]=sum;
        }
        border.expand(table);
        border.trim(out);
        return out;
    }

    template<typename C>
    void singleton(const LargeTable<C>& counts) {
        assert(counts.size()==2 && counts[0]+counts[1]==sites+1);
        const auto& t=border.tail;
        assert(t.back().pos==sites && t[t.size()-2].pos==sites-1);
        for (int seed=0; seed<=1; ++seed) {
            const i64 c=counts[seed]-(t.back().key==u32(seed));
            const i64 d=c-(t[t.size()-2].key==u32(seed))+(seed==0);
            w.box(1,0,0,Totals::single(c,sites/2,2));
            k.box(1,0,0,Totals::single(d,sites/2,2));
        }
    }

    template<typename C>
    void process(int j,Fringes& f,LargeTable<C>& counts) {
        measure(j,f,counts);
        LargeTable<u64>().swap(f.values);
        if (j==1) {
            auto raw=project<C,u64>(j,f.dict,counts);
            singleton(raw);
            return;
        }
        if (j>=26) descend<C,std::uint16_t>(j,f,counts);
        else if (j>=17) descend<C,u32>(j,f,counts);
        else descend<C,u64>(j,f,counts);
    }

    template<typename C,typename Next>
    void descend(int j,Fringes& f,LargeTable<C>& counts) {
        auto child=project<C,Next>(j,f.dict,counts);
        LargeTable<C>().swap(counts);
        LargeTable<u64>().swap(f.dict.raw);
        Fringes smaller(j-1);
        process(j-1,smaller,child);
    }

    void run(const char* path,const char* edges) {
        Fringes f(h);
        LargeTable<Byte> counts(u64(2)<<h);
        {
            std::ifstream src(path,std::ios::binary);
            src.exceptions(std::ios::failbit|std::ios::badbit);
            src.read(reinterpret_cast<char*>(counts.data()),counts.size());
            assert(src.peek()==EOF);
        }
        border.load(edges,counts);
        process(h,f,counts);
        levels.close();
        if (shorts.is_open()) shorts.close();
        if (pairs.is_open()) pairs<<"length,predicted,raw_W,mixed_W,weighted_W,raw_K,mixed_K,weighted_K\n";
        std::puts("length,smooth,missing_W,missing_mass_W,shortage_W,below_W,"
                  "missing_K,missing_mass_K,shortage_K,below_K");
        for (u32 i=1;i<=cap;++i) {
            const auto common=base.read(i);
            const auto W=common+w.read(i), K=common+k.read(i);
            assert(W.words==K.words && W.words>0);
            assert(W.predicted==K.predicted && W.predicted>0);
            if (pairs.is_open()) {
                pairs<<i;
                decimal(pairs,W.predicted);
            }
            std::printf("%u,%ld",i,W.words);
            for (const auto& t:{W,K}) {
                assert(t.actual==i64(sites-i+1) && t.target==i64(sites));
                assert(0<=t.missing && t.missing<t.words);
                assert(t.raw>=t.actual && t.raw<=i128(t.actual)*t.actual);
                assert(t.weighted>=i128(t.actual)*t.actual && t.mixed>0);
                if (pairs.is_open()) {
                    decimal(pairs,t.raw);
                    decimal(pairs,t.mixed);
                    decimal(pairs,t.weighted);
                }
                assert(0<=t.missing_mass && t.missing_mass<=t.shortage);
                assert(t.shortage<=t.below && t.below<t.target);
                std::printf(",%ld,%ld,%ld,%ld",t.missing,t.missing_mass,
                            t.shortage,t.below);
            }
            std::putchar('\n');
            if (pairs.is_open()) pairs<<'\n';
        }
        if (pairs.is_open()) pairs.close();
    }
};
} // namespace

int main(int argc,char** argv) {
    if (argc<7 || argc>10) return 2;
    const int n=std::stoi(argv[1]), h=std::stoi(argv[2]), cap=std::stoi(argv[3]);
    if (n<5 || n>33 || h<2 || h>31 || h>n || n-h>2 ||
        cap<1 || cap>1001871 || u64(cap)>size_at(n)) return 2;
    Profile p(n,h,cap,argv[6]);
    if (argc>=9) p.select(argv[7],argv[8]);
    if (!(argc&1)) {
        p.pairs.exceptions(std::ios::failbit|std::ios::badbit);
        p.pairs.open(argv[argc-1]);
    }
    p.run(argv[4],argv[5]);
}
