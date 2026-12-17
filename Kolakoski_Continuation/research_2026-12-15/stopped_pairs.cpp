// Exact block energies for the stopped strings C_b in W.
// A block of level k has size D_k=2*3^k.  For each b, report every k
// and every prefix D_N with b,k<=N<=limit, using one pass at height b.
#include "stream.hpp"
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <string>
#include <utility>
#ifdef NDEBUG
#error Assertions are required
#endif

namespace {
using namespace kola;
using Wide=__uint128_t;
using Signed=std::int64_t;

std::string decimal(Wide v) {
    std::string s;
    do { s+=char('0'+v%10);v/=10; } while(v);
    std::reverse(s.begin(),s.end());
    return s;
}

// P(i) = S(i)-1. A shifted tile begins with the opposite color.
// Build both final orientations. Start p=1 has zero phase. The
// address of site zero is the last offset of the incoming seed 2.
struct Tiles {
    std::vector<Entry> row{{1,0},{1,0}};
    u32 head=0;
    explicit Tiles(int b) {
        for(int h=0;h<b;h++) {
            u32 s=row.size();
            std::vector<Entry> v(2*s);
            for(u32 i=0;i<s;i++) {
                u32 c=i&1,flip=(1-c)<<1;
                auto a=row[i^1],d=row[a.next|c];
                v[2*i]={a.length,(a.next<<1)|flip};
                v[2*i+1]={a.length+d.length,(d.next<<1)|flip};
            }
            row.swap(v);
        }
        u64 total=0,maxlen=0;
        for(u32 i=0;i<row.size();i++) {
            total+=row[i].length;
            maxlen=std::max(maxlen,u64(row[i].length));
            if((i&1)&&!row[i].next) { assert(!head);head=i; }
        }
        assert(head && total==size_at(b) && maxlen<total);
    }
};

struct Digits {
    ByteStream w;
    u64 bits=w.chunk(0)>>1,pos=1;
    u32 next() {
        if(!(pos&63)) bits=w.chunk(pos);
        u32 d=bits&1;
        ++pos;
        bits>>=1;
        return d;
    }
};

struct Edge { u32 key=0,tail=0; };
struct Hit { Signed pos; u32 prev; };
struct Record { u32 last=0,count=0; };
struct Group {
    std::vector<u64> counts;
    Edge in;
    int parts=0;
    explicit Group(size_t n):counts(n) {}
};

// Given tile-start counts, restore the suffix from the incoming tile and
// remove the one belonging to the next block. They can have the same key.
template<class T>
Wide adjusted(Wide value,const T& c,Edge in,Edge out) {
    if(in.tail) value+=(Wide(2)*c(in.key)+1)*in.tail;
    if(out.tail) {
        assert(c(out.key));
        value-=(Wide(2)*c(out.key)-1)*out.tail;
        if(in.key==out.key) value-=2*std::min(in.tail,out.tail);
    }
    return value;
}

void scan(int b,int limit) {
    Tiles tiles(b);
    Digits digits;
    u64 D[32]{};
    Wide sums[32]{},fine[32]{};
    for(int i=0;i<=limit;i++) D[i]=size_at(i);
    const u32 keys=tiles.row.size();
    const Signed width=D[b];
    std::vector<Record> records(keys);
    std::vector<Hit> hits;
    hits.reserve(keys+1);
    std::vector<Group> group;
    for(int j=b+1;j<=limit;j++) group.emplace_back(keys);
    u32 phase=0;
    Edge out{tiles.head,1};
    int N=b;
    for(u64 end=D[b];end<=D[limit];end+=D[b]) {
        Edge in=out;
        Signed start=in.tail;
        hits.clear();
        hits.push_back({0,0}); // index zero is the end of a list
        if(in.tail) {
            hits.push_back({Signed(in.tail)-tiles.row[in.key].length,0});
            records[in.key].last=1;
        }
        while(start<width) {
            u32 key=phase|digits.next();
            auto e=tiles.row[key];
            Record& rec=records[key];
            const Signed hi=std::min<Signed>(e.length,width-start);
            for(u32 z=rec.last;z;z=hits[z].prev) {
                auto x=hits[z].pos;
                Signed gap=start-x;
                assert(gap>=e.length);
                Signed lo=std::max<Signed>(-x,0);
                if(hi<=lo) continue;
                // Shared offsets [lo,hi). At smaller block size d retain
                // just the residues < d-gap at the earlier start.
                Signed len=hi-lo;
                fine[b]+=2*len;
                for(int k=b-1;k>=0 && gap<Signed(D[k]);--k) {
                    Signed d=D[k],r=(x+lo)%d;
                    Signed same=std::clamp(d-gap-r,Signed(0),len)
                               +std::clamp(r+len-d,Signed(0),d-gap);
                    assert(same>=0 && same<=len);
                    fine[k]+=2*same;
                }
            }
            assert(hits.size()<UINT32_MAX);
            hits.push_back({start,rec.last});
            rec.last=hits.size()-1;
            ++rec.count;
            phase=e.next;
            start+=e.length;
            out.key=key;
        }
        out.tail=start-width;
        Wide total=0;
        if(b<limit && !group[0].parts) group[0].in=in;
        for(u32 key=0;key<keys;key++) {
            u64 c=records[key].count;
            total+=Wide(c*c)*tiles.row[key].length;
            if(b<limit) group[0].counts[key]+=c;
        }
        sums[b]+=adjusted(total,[&](u32 i){return records[i].count;},in,out);
        std::fill(records.begin(),records.end(),Record{});
        for(int j=b+1;j<=limit;++j) {
            Group& g=group[j-b-1];
            if(++g.parts!=3) break;
            if(j<limit && !group[j-b].parts) group[j-b].in=g.in;
            total=0;
            for(u32 key=0;key<keys;key++) {
                u64 c=g.counts[key];
                total+=Wide(c)*c*tiles.row[key].length;
                if(j<limit) group[j-b].counts[key]+=c;
            }
            sums[j]+=adjusted(total,[&](u32 i){return g.counts[i];},g.in,out);
            g.parts=0;
            std::fill(g.counts.begin(),g.counts.end(),0);
        }
        if(end==D[N]) {
            assert(sums[b]==fine[b]+end);
            for(int j=0;j<=N;j++) {
                Wide pairs=j<b?fine[j]+end:sums[j];
                assert(pairs>=end && pairs<=Wide(end)*D[j]);
                std::printf("%d,%d,%d,%s\n",N,b,j,decimal(pairs).c_str());
            }
            ++N;
        }
    }
    assert(N==limit+1);
    std::fflush(stdout);
    std::fprintf(stderr,"height %d through %d, CPU %.3f\n",b,limit,
                 double(std::clock())/CLOCKS_PER_SEC);
}
}
int main(int argc,char** argv) {
    if(argc!=2 && argc!=4) return 2;
    int n=std::stoi(argv[1]),lo=0,hi=n;
    if(argc==4) {lo=std::stoi(argv[2]);hi=std::stoi(argv[3]);}
    if(n>29 || lo<0 || hi<lo || hi>n) return 2;
    std::puts("N,height,block,pairs");
    for(int b=lo;b<=hi;b++) scan(b,n);
    return std::fflush(stdout)?1:0;
}
