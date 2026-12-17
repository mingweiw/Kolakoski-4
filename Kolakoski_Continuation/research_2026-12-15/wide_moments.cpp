// Complete paired counts and length moments at every height of a single
// prefix, using the compressed oriented counts from wide_counts.cpp.
// OMP_NUM_THREADS=1 ./wide_moments all33.nib 25 extra33
// Compare with paired.cpp and phase_certificate.cpp, which use 32-bit
// keys and store intermediate counts on disk.
#include "packed.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>

#ifdef NDEBUG
#error Keep all range and mass checks enabled
#endif

namespace {
using Byte=std::uint8_t;
using Short=std::uint16_t;
using Wide=__uint128_t;

std::string dec(Wide x) {
    std::string t;
    do { t.push_back('0'+x%10); x/=10; } while (x);
    std::reverse(t.begin(),t.end());
    return t;
}

constexpr u64 stripe=1u<<18;
struct Source {
    int n;
    u64 last,mass,tail;
    std::ifstream a,b;
    std::vector<Byte> x,y;
    explicit Source(const std::string& filename) {
        a.exceptions(std::ios::badbit|std::ios::failbit);
        b.exceptions(std::ios::badbit|std::ios::failbit);
        a.open(filename,std::ios::binary);
        b.open(filename,std::ios::binary);
        a>>n>>last>>tail;
        const int nl=a.get();
        assert(nl=='\n' && 2<=n && n<=33 && last<(u64(2)<<n) && tail<size_at(n));
        mass=size_at(n)-tail;
        b.seekg(a.tellg()+std::streamoff(u64(1)<<(n-1)));
        x.resize(std::min(stripe,u64(1)<<n)/2);
        y.resize(x.size());
    }
    void load() {
        a.read(reinterpret_cast<char*>(x.data()),x.size());
        b.read(reinterpret_cast<char*>(y.data()),y.size());
    }
    void finish() {
        assert(b.peek()==EOF);
        a.close();
        b.close();
    }
};

// The two parents 2j and 2j+1 both contribute a first child at j.
// The second child of 2j+1 goes to the state after the first child.
// Use an independent check on *every* addition to the narrow arrays.
struct Counts {
    std::vector<Byte> small;
    std::vector<Short> medium;
    std::vector<u64> large;
    Counts()=default;
    Counts(int n,int h) {
        if (!h) return;
        u64 len=u64(1)<<h;
        if (n-h<=2) small.resize(len);
        else if (n-h<=7) medium.resize(len);
        else large.resize(len);
    }
    u64 operator[](u64 k) const {
        if (!small.empty()) return small[k];
        if (!medium.empty()) return medium[k];
        return large[k];
    }
    void add(u64 j,u64 v) {
        if (!v) return;
        if (!small.empty()) {
            v+=small[j];
            assert(v<=std::numeric_limits<Byte>::max());
            small[j]=Byte(v);
        } else if (!medium.empty()) {
            v+=medium[j];
            assert(v<=std::numeric_limits<Short>::max());
            medium[j]=Short(v);
        } else large[j]+=v;
    }
};

struct Row {
    u64 tiles=0,below=0,sites=0,missing=0,lo=~u64(0),ilo=0,hi=0,ihi=0;
    u64 fair=0,peak=0,maximum=0,minimum2=~u64(0);
    Wide second=0,paired=0,canonical=0,pair_squares=0;
    std::vector<u64> hist,energy;
    void add(u64 k,u64 c,u64 l,int sign,bool top) {
        assert(l && std::abs(sign)<=i64(l) && (int(l)-sign)%2==0);
        const u64 m=c*l;
        tiles+=c;
        below+=c*(1+(k&1));
        sites+=m;
        missing+=c==0;
        if (c<lo || (c==lo && k<ilo)) {lo=c; ilo=k;}
        if (c>hi || (c==hi && k<ihi)) {hi=c; ihi=k;}
        fair+=l;
        maximum=std::max(maximum,l);
        peak=std::max(peak,u64(std::abs(sign)));
        if (k&1) minimum2=std::min(minimum2,l);
        second+=Wide(m)*l;
        paired+=Wide(c)*m;
        canonical+=Wide(l)*l;
        pair_squares+=Wide(m)*m;
        if (top) {
            if (l>=hist.size()) {hist.resize(2*l); energy.resize(2*l);}
            hist[l]+=c;
            const u64 s=u64(i64(sign)*sign);
            assert(s<=~u64(0)-energy[l]);
            energy[l]+=s;
        }
    }
    void lengths(int n,std::ostream& out,std::ostream& certificate) const {
        Wide overlap=0,rounded=0;
        u64 small=0,big=0;
        for (u64 l=1;l<=maximum;++l) {
            const u64 m=l*hist[l];
            overlap+=Wide(hist[l])*std::min(l*tiles,sites);
            small+=2*l*tiles<sites?m:0;
            big+=l*tiles>2*sites?m:0;
            rounded+=((Wide(energy[l])<<30)+l-1)/l;
        }
        out<<n<<','<<sites<<','<<tiles<<','<<maximum<<','<<peak<<','<<dec(second)
           <<','<<dec(overlap)<<','<<small<<','<<big<<'\n';
        certificate<<n<<','<<(u64(1)<<n)<<','<<fair<<','<<(1u<<30)<<','
                   <<dec(rounded)<<','<<minimum2<<','<<maximum<<'\n';
    }
};

struct Node {
    u32 parent=0,digit=0,child[2]={},key=~0u,leave=0;
};

// Process d upper integrations literally, with bit 0 the seed. On an
// even key the first integration produces just one digit. Dropping that
// step leaves the incoming and outgoing upper bits of the first child.
std::vector<Node> trie(int d) {
    std::vector<Node> t(1);
    for (u32 z=0;z<(2u<<d);++z) {
        u32 next=0;
        std::vector<Byte> w{Byte(z&1)};
        for (int j=1;j<=d;++j) {
            Byte c=(z>>j)&1;
            std::vector<Byte> u;
            for (auto b:w) {
                u.push_back(c);
                if (b) u.push_back(c);
                c^=1;
            }
            if (j==1) next=(z>>1)&1;
            else next|=u32(c)<<(j-1);
            w.swap(u);
        }
        u32 p=0;
        for (Byte b:w) {
            if (!t[p].child[b]) {
                t[p].child[b]=t.size();
                t.push_back({p,b});
            }
            p=t[p].child[b];
        }
        assert(t[p].key==~0u);
        t[p].key=z;
        t[p].leave=next;
    }
    return t;
}

struct Visit {
    Source& src;
    const Counts& counts;
    Counts& children;
    Row& row;
    int h;
    u64 mask;
    void keypair(u64 k,u64 second,u64 l,int sign,u64 m,int change) {
        assert(!(k&1) && k<2*(mask+1) && second<=mask);
        u64 first_count,second_count;
        if (h==src.n) {
            if ((src.last&((mask<<1)|1))==k) assert(src.tail<l);
            if ((src.last&((mask<<1)|1))==k+1) assert(src.tail<m);
            const u32 i=(k&(stripe-1))>>1;
            const Byte a=src.x[i],b=src.y[i];
            first_count=(a&15)+(b&15);
            second_count=(a>>4)+(b>>4);
        } else {
            first_count=counts[k];
            second_count=counts[k+1];
        }
        row.add(k,first_count,l,sign,h==src.n);
        row.add(k+1,second_count,m,change,h==src.n);
        if (h>1) {
            children.add(k>>1,first_count+second_count);
            children.add(second,second_count);
        }
    }
    void small(const Packed& p) {
        assert(p.h==h-1);
        for (u32 i=0;i<=mask;++i) {
            const u64 k=u64(2)*i;
            if (h==src.n && !(k&(stripe-1))) src.load();
            const auto a=p.get(i),b=p.get(a.next|(i&1));
            keypair(k,(a.next&mask)|(i&1),a.length,a.sum,a.length+b.length,a.sum+b.sum);
        }
    }
    void large(const Packed& p) {
        const int d=h-p.h;
        assert(1<=d && d<=9);
        const auto t=trie(d);
        const u32 lanes=16;
        struct State {u32 color[lanes]={},len[lanes]={}; int sign[lanes]={};};
        const u32 width=2u<<d;
        const u32 rows=1u<<(p.h-1),batch=std::min(rows,lanes);
        assert(stripe%(batch*width)==0);
        std::vector<State> v(t.size());
        std::vector<u32> leaves(width);
        for (u32 i=1;i<t.size();++i) if (t[i].key!=~0u) leaves[t[i].key]=i;
        for (u32 r=0;r<rows;r+=batch) {
            if (h==src.n && !((u64(r)*width)&(stripe-1))) src.load();
            for (u32 j=0;j<batch;++j) v[0].color[j]=(r+j)<<1;
            for (u32 i=1;i<t.size();++i) {
                State& out=v[i];
                const auto& start=v[t[i].parent];
                for (u32 j=0;j<batch;++j) {
                    const auto a=p.get(start.color[j]|t[i].digit);
                    out.color[j]=a.next;
                    out.len[j]=start.len[j]+a.length;
                    out.sign[j]=start.sign[j]+a.sum;
                }
            }
            for (u32 z=0;z<width;z+=2) {
                const auto& a=v[leaves[z]];
                const auto& b=v[leaves[z+1]];
                const u64 low=t[leaves[z]].leave;
                for (u32 j=0;j<batch;++j) {
                    const u64 k=u64(r+j)*width+z;
                    const u64 second=((u64(a.color[j])<<(d-1))&mask)|low;
                    keypair(k,second,a.len[j],a.sign[j],b.len[j],b.sign[j]);
                }
            }
        }
    }
};

void compute(Source& src,int cut,const std::string& stem) {
    const int n=src.n;
    std::ofstream pairs,moments,lens,cert;
    for (auto f:{&pairs,&moments,&lens,&cert}) f->exceptions(std::ios::badbit|std::ios::failbit);
    pairs.open(stem+".paired.csv");
    moments.open(stem+".moments.csv");
    lens.open(stem+".lengths.csv");
    cert.open(stem+".phase.csv");
    pairs<<"N,sites,h,tiles,missing,min_count,min_key,max_count,max_key\n";
    moments<<"N,h,sites,tiles,min_count,max_count,sum_squares,paired_collisions,canonical_squares,pair_squares\n";
    lens<<"N,sites,tiles,max_length,max_excess,sum_squares,overlap_numerator,mass_under_half,mass_over_twice\n";
    cert<<"m,half_types,half_mass,scale,rounded,minimum_seed2,maximum_length\n";
    Packed p;
    while (p.h<std::min(n-1,cut)) p.grow();
    std::vector<Row> result(n+1);
    Counts current;
    for (int h=n;h>0;--h) {
        if (p.h>=h) {
            p=Packed();
            while (p.h<h-1) p.grow();
        }
        Counts children(n,h-1);
        Row& r=result[h];
        Visit visit{src,current,children,r,h,(u64(1)<<(h-1))-1};
        if (p.h==h-1) visit.small(p);
        else visit.large(p);
        if (h==n) {
            src.finish();
            r.lengths(n,lens,cert);
            lens.close();
            cert.close();
        }
        assert(r.sites==src.mass && r.fair*2==size_at(h));
        if (h<n) assert(r.tiles==result[h+1].below);
        if (h==1) assert(r.below==src.mass);
        pairs<<n<<','<<r.sites<<','<<h<<','<<r.tiles<<','<<r.missing<<','<<r.lo
             <<','<<r.ilo<<','<<r.hi<<','<<r.ihi<<std::endl;
        std::cerr<<"h="<<h<<" tiles="<<r.tiles<<" max="<<r.hi<<'\n';
        current=std::move(children);
    }
    for (int h=1;h<=n;++h) {
        const auto& r=result[h];
        moments<<n<<','<<h<<','<<r.sites<<','<<r.tiles<<','<<r.lo<<','<<r.hi<<','
               <<dec(r.second)<<','<<dec(r.paired)<<','<<dec(r.canonical)
               <<','<<dec(r.pair_squares)<<'\n';
    }
    pairs.close();
    moments.close();
}
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    Source input(argv[1]);
    const int cut=std::stoi(argv[2]);
    if (cut<1 || cut>28 || input.n>cut+9) return 2;
    compute(input,cut,argv[3]);
}
