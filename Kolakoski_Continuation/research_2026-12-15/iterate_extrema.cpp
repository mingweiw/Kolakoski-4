// Scan the full ranges of 2^t S^t(n) - 3^t n for all t up to a tile height.
// Usage: iterate_extrema HEIGHT LOG2_DRIVER [GROUP [data/word_index.bin [SNAPSHOT_PREFIX]]]
// In the fourth-argument mode, directory phases are hints only. Every
// phase used to start a lane must equal the phase just computed by its
// predecessor. A single serial lane needs no directory.
#include "stream.hpp"
#include "table_memory.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using namespace kola;
using Z=__int128_t;
constexpr int MAXH=25, LANES=32;
using Lengths=std::array<u64,MAXH+1>;
using Sums=std::array<u32,MAXH+1>;
using Bounds=std::array<Z,MAXH+1>;

std::string decimal(Z a) {
    if (a<0) return "-"+decimal(-a);
    if (!a) return "0";
    std::string s;
    while (a) { s+=char('0'+a%10); a/=10; }
    std::reverse(s.begin(),s.end());
    return s;
}

struct Item {
    std::uint16_t l[MAXH+1]{};  // lengths including height zero
    u32 exit=0, spare[2]{};
};
static_assert(sizeof(Item)==64);
struct Record {
    u64 n,y,xlo,xhi;
    Z error,lo,hi;
};
struct Range {
    Z lo=0,hi=0;
    u64 xlo=0,xhi=0,two=1,three=2,checks=0,base=0;
    std::vector<Record> rows;
    u64 next() const { return std::min(two,three); }
    void visit(u64 x,u64 y,Z error) {
        ++base;
        if (error<lo) { lo=error; xlo=x; }
        if (error>hi) { hi=error; xhi=x; }
        assert(x<=next());
        if (x==next()) {
            save(x,y,error);
            if (two==x) two*=2;
            if (three==x) three*=3;
        }
    }
    void save(u64 x,u64 y,Z error) {
        assert(lo<=error && error<=hi && xlo<=x && xhi<=x);
        if (rows.empty() || x>rows.back().n)
            rows.push_back({x,y,xlo,xhi,error,lo,hi});
        else assert(rows.back().n==x && rows.back().y==y && rows.back().error==error);
    }
    bool needed(u64 end,Z initial,Z margin) const {
        return next()<=end || initial-margin<lo || initial+margin>hi;
    }
};

struct Group {
    Sums widths{};
    u32 phase=0;
};
struct Span { int low=0,high=0; };
struct Search {
    static constexpr int SHORT=17;
    // Exact inclusive ranges for each sufficiently short tail of a descent.
    std::array<LargeTable<Span>,SHORT+1> spans;
    int h;
    u32 block,mask;
    LargeTable<Item> table;
    std::array<Range,MAXH+1> rec;
    std::array<Bounds,MAXH+1> one{};
    Bounds many{},p3{};
    Lengths x{};
    std::array<int,MAXH+1> peak{},margin{};
    ByteStream generator;
    u32 phase;
    u64 groups=0,replayed=0;
    Search(int h_,u32 b):h(h_),block(b),mask((1u<<h)-1),phase(2*mask) {
        assert(h>=1 && h<=MAXH && b>=64 && b<=1024 && !(b&(b-1)));
        table.resize(1);
        table[0].exit=0;
        table[0].l[0]=1;
        p3[0]=1;
        for (int i=1;i<=h;++i) {
            p3[i]=p3[i-1]*3;
            LargeTable<Item> out(1u<<i);
            int largest=0;
            u64 total=0;
            const u32 tag=1u<<(i-1);
            for (u32 q=0;q<tag;++q) {
                // Each input key is (q<<1) with a seed bit appended.
                const Item& a=table[q];
                const u32 second=a.exit|(q&1);
                const Item& c=table[second&(tag-1)];
                Item& f=out[2*q];
                Item& g=out[2*q+1];
                f.l[0]=g.l[0]=1;
                for (int j=0;j<i;++j) {
                    const u32 width=a.l[j]+c.l[j];
                    assert(width<=65535);
                    f.l[j+1]=a.l[j]; g.l[j+1]=width;
                }
                const u32 flip=(1-(q&1))<<1;
                f.exit=(a.exit<<1)|flip;
                g.exit=((c.exit^(second&tag))<<1)|flip;
                for (const Item* e:{&f,&g}) {
                    assert(e->exit<(2u<<i) && !(e->exit&1));
                    largest=std::max(largest,std::abs(2*int(e->l[i])-3*int(e->l[i-1])));
                    total+=e->l[i];
                }
            }
            assert(Z(total)==p3[i]);
            table.swap(out);
            peak[i-1]=largest;
        }
        margin[0]=1;
        for (int i=1;i<h;++i) margin[i]=margin[i-1]+peak[i-1];
        for (int j=0;j<h;++j) {
            Z a=0,c=0;
            for (int i=j;i<h;++i) {
                a=3*a+(Z(margin[i])<<(i-j));
                c=3*c+(Z((block-1)*peak[i]+margin[i])<<(i-j));
                one[j][i+1-j]=a;
                if (i==h-1) many[j]=c;
            }
        }
        for (int u=1;u<=std::min(h,SHORT);++u) {
            const u32 half=1u<<(u-1);
            spans[u].resize(u*(half<<1));
            for (u32 key=0;key<2*half;++key) {
                const u32 first=key>>1;
                const u32 second=(next(first)|(first&1))&(half-1);
                const auto& f=table[first];
                for (int t=1;t<=u;++t) {
                    int j=u-t;
                    Z end=err(t,table[key].l[j],table[key].l[u]);
                    Z low=std::min(Z(0),end),high=std::max(Z(0),end);
                    if (j) {
                        const auto& left=spans[u-1][first*(u-1)+t-1];
                        low=left.low;
                        high=left.high;
                        if (key&1) {
                            const auto& right=spans[u-1][second*(u-1)+t-1];
                            Z d=err(t,f.l[j-1],f.l[u-1]);
                            low=std::min(low,d+right.low);
                            high=std::max(high,d+right.high);
                        }
                    }
                    assert(low<=end && high>=end && low>=-one[j][t] && high<=one[j][t]);
                    assert(low>-(Z(1)<<31) && high<(Z(1)<<31));
                    spans[u][key*u+t-1]={int(low),int(high)};
                }
            }
        }
    }
    u32 next(u32 key) const {
        return table[key&mask].exit^(key&(mask+1));
    }
    Z err(int t,u64 n,u64 y) const { return (Z(y)<<t)-p3[t]*n; }
    // A word expanded j times, and then a further t times to its output.
    void descend(int j,int t,u32 key,u64 n,u64 y) {
        Range& r=rec[t];
        int u=j+t;
        key&=(1u<<u)-1;
        const Item& root=table[key&mask];
        Z d=err(t,n,y);
        if (!r.needed(n+root.l[j],d,one[j][t])) return;
        if (u<=SHORT && r.next()>n+root.l[j]) {
            const auto& span=spans[u][key*u+t-1];
            if (d+span.low>=r.lo && d+span.high<=r.hi) return;
        }
        ++r.checks;
        if (!j) {
            r.visit(n+1,y+root.l[t],err(t,n+1,y+root.l[t]));
            return;
        }
        const u32 first=key>>1;
        descend(j-1,t,first,n,y);
        if (key&1) {
            const auto& a=table[first&mask];
            const u32 second=next(first)|(first&1);
            descend(j-1,t,second,n+a.l[j-1],y+a.l[j+t-1]);
        }
    }
    // Replay only the input heights whose scores can change or cross a clock.
    void observe(const Group& g,const u64* bits) {
        assert(g.phase==phase && g.widths[0]==block);
        ++groups;
        u32 need=0;
        for (int j=0;j<h;++j) {
            const int t=h-j;
            if (rec[t].needed(x[j]+g.widths[j],err(t,x[j],x[h]),many[j]))
                need|=1u<<j;
        }
        if (need) {
            ++replayed;
            Lengths p=x;
            u32 v=phase;
            for (u32 i=0;i<block;++i) {
                const u32 key=v|((bits[i>>6]>>(i&63))&1);
                const auto& z=table[key&mask];
                for (u32 jobs=need;jobs;jobs&=jobs-1) {
                    const int j=__builtin_ctz(jobs);
                    descend(j,h-j,key,p[j],p[h]);
                    p[j]+=z.l[j];
                }
                p[h]+=z.l[h];
                v=next(key);
            }
            assert(p[h]==x[h]+g.widths[h]);
            for (int j=0;j<h;++j) if (need>>j&1) assert(p[j]==x[j]+g.widths[j]);
        }
        for (int j=0;j<=h;++j) x[j]+=g.widths[j];
        for (int j=0;j<h;++j) assert(x[j]<=x[j+1] && x[j+1]<=2*x[j]);
    }
    static u64 read(std::ifstream& f,int n) {
        unsigned char a[8];
        f.read(reinterpret_cast<char*>(a),n);
        assert(f);
        u64 y=0;
        while (n) y=y*256+a[--n];
        return y;
    }
    void report() {
        std::fprintf(stderr,"height %d driver %lu bottom %lu groups %lu replays %lu CPU %.3f\n",
                     h,x[0],x[h],groups,replayed,double(std::clock())/CLOCKS_PER_SEC);
    }
    void run(u64 count,const char* path,const char* snapshots) {
        u64 stride=std::min(count,u64(131072));
        std::vector<u32> hints;
        if (path) {
            std::ifstream f(path,std::ios::binary);
            char tag[8];
            f.read(tag,8);
            assert(f && std::string(tag,8)=="KOLWIDX1");
            auto depth=read(f,4);
            stride=read(f,4);
            auto top=read(f,8);
            assert(depth>=u64(h) && count<=top && stride>=block && stride<=(1u<<20));
            for (u64 p=0;p<count;p+=stride) {
                read(f,8);
                hints.push_back(read(f,4)&(2*mask));
            }
        }
        assert(count%stride==0 && stride%block==0);
        const int lanes=path ? std::min(u64(LANES),count/stride) : 1;
        assert(count%(stride*lanes)==0);
        const u64 gs=stride/block;
        std::vector<u64> raw(lanes*(stride/64));
        std::vector<Group> batch(gs*lanes);
        std::array<u32,LANES> v{};
        for (u64 base=0;base<count;base+=stride*lanes) {
            for (u64 i=0;i<raw.size();++i) raw[i]=generator.chunk(base+64*i);
            for (int k=0;k<lanes;++k) v[k]=path?hints[base/stride+k]:phase;
            for (u64 q=0;q<gs;++q) {
                Group* g=batch.data()+q*lanes;
                for (int k=0;k<lanes;++k) {
                    g[k].widths.fill(0);
                    g[k].phase=v[k];
                }
                for (u32 j=0;j<block;j+=64) {
                    std::array<u64,LANES> bits{};
                    for (int k=0;k<lanes;++k) bits[k]=raw[(k*stride+q*block+j)/64];
                    for (int a=0;a<64;++a) {
                        for (int k=0;k<lanes;++k) {
                            const u32 key=v[k]|((bits[k]>>a)&1);
                            const auto& item=table[key&mask];
                            v[k]=item.exit^(key&(mask+1));
                            // All unused widths are zero-initialized.
                            for (int i=0;i<=MAXH;++i) g[k].widths[i]+=item.l[i];
                        }
                    }
                }
            }
            for (int k=0;k<lanes;++k) {
                for (u64 q=0;q<gs;++q) {
                    Group& g=batch[q*lanes+k];
                    observe(g,raw.data()+(k*stride+q*block)/64);
                    phase=(q+1<gs ? batch[(q+1)*lanes+k].phase : v[k]);
                    for (int i=0;i<h;++i) assert(((phase>>(i+1))&1)==1-(x[i]&1));
                }
            }
            if (x[0]==count || (x[0] && !(x[0]&(x[0]-1))) || x[0]%(1ull<<31)==0) report();
            if (snapshots && !(x[0]&(x[0]-1)) && x[0]<count) {
                std::ofstream output(std::string(snapshots)+std::to_string(x[0])+".csv");
                emit(output,false);
                output.close();
                assert(output);
            }
        }
        assert(x[0]==count);
        emit(std::cout,true);
    }
    void emit(std::ostream& out,bool last) const {
        out<<"height,driver_limit,t,n,image,error,minimum,first_min,maximum,first_max\n";
        for (int t=1;t<=h;++t) {
            auto r=rec[t];
            const u64 n=x[h-t],y=x[h];
            r.save(n,y,err(t,n,y));
            for (const auto& u:r.rows) {
                out<<h<<','<<x[0]<<','<<t<<','<<u.n<<','<<u.y<<','<<decimal(u.error)<<','
                         <<decimal(u.lo)<<','<<u.xlo<<','<<decimal(u.hi)<<','<<u.xhi<<'\n';
            }
            if (last) std::fprintf(stderr,"t %d descents %lu endpoint checks %lu\n",t,r.checks,r.base);
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc<3 || argc>6) return 2;
    const int h=std::stoi(argv[1]),d=std::stoi(argv[2]);
    const u32 b=argc>=4?std::stoul(argv[3]):128;
    if (h<1 || h>MAXH || d<6 || d>36 || b<64 || b>1024 || (b&(b-1)) || (1ull<<d)<b) return 2;
    Search(h,b).run(1ull<<d,argc>=5?argv[4]:nullptr,argc==6?argv[5]:nullptr);
}
