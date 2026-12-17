// Separate periodic decoding histories. Each primitive trit word has a
// marked origin. Distinct rotations are retained. See key_cycles.md.
#include "sum_index.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <string>
#ifdef NDEBUG
#error Assertions are required.
#endif

namespace {
using namespace kola;
constexpr int max_period=18;

struct Record {
    u64 key;
    u32 label;
    bool operator<(const Record& r) const {
        return key<r.key || (key==r.key && label<r.label);
    }
};

struct Search {
    const int period, until, step;
    const bool check;
    const Decoder dec;
    std::array<u32,max_period+1> pow3{};
    std::vector<Record> items;
    size_t total=0;
    Search(int p,int h,int d,int delta,bool verify)
        :period(p),until(h),step(delta),check(verify),dec(d) {
        pow3[0]=1;
        for (int i=1; i<=period;++i) pow3[i]=3*pow3[i-1];
    }
    bool primitive(int n,u32 z) const {
        for (int d=1;d<=n/2;++d) if (n%d==0 && z%pow3[n-d]==z/pow3[d]) return false;
        return true;
    }
    // z has ordinary base-3 digits read from left to right. The extra
    // leading 1 on the label encodes period including all leading zeros.
    u64 decode(u32 label,int h) const {
        int n=1;
        while (n<period && label>=pow3[n+1]) ++n;
        u32 z=label-pow3[n];
        int a[max_period];
        for (int j=n-1;j>=0;--j) { a[j]=z%3; z/=3; }
        assert(z==0);
        int pos=(h-1)%n;
        u64 v=(a[pos]!=0);
        for (int t=1;t<h;++t) {
            if (--pos<0) pos=n-1;
            const int s=a[pos];
            if (s==2) {
                // v is the second child. To find the first one, undo
                // transport across its seed by conjugating with reversal
                // of every color bit. The seed bit is kept unchanged.
                const u64 mask=(u64(1)<<t)-2;
                u64 w=(dec.step(t-1,v^mask).second^mask)|(v&1);
                if (check) assert((dec.step(t-1,w).second|(v&1))==v);
                v=w;
            }
            v=2*v+(s!=0);
        }
        assert(pos==0 && v<(u64(1)<<h));
        if (check) {
            // Starting at the key, follow the selected child at each level.
            u64 x=v;
            for (int i=0;i<h;++i) {
                int c=a[i%n];
                assert((x&1)==u64(c!=0));
                x>>=1;
                if (c==2 && i+1<h) x=dec.step(h-i-2,x).second|(x&1);
                if (i+1==n) assert(x==(v&((u64(1)<<(h-n))-1)));
            }
            assert(!x);
        }
        return v;
    }
    void prepare() {
        items.reserve((3ull*pow3[period]-3)/2);
        for (int n=1;n<=period;++n)
            for (u32 z=0;z<pow3[n];++z)
                if (primitive(n,z)) items.push_back({0,pow3[n]+z});
        total=items.size();
    }
    void layer(int prev,int h) {
        size_t count=items.size();
        for (auto& v:items) {
            u64 a=decode(v.label,h);
            assert((a&((u64(1)<<prev)-1))==v.key);
            v.key=a;
        }
        std::sort(items.begin(),items.end());
        u64 pairs=0,width=1,example=0,left=0,right=0,groups=0,n=0;
        u64 hash=0;
        for (size_t l=0;l<count;) {
            size_t r=l+1;
            while (r<count && items[r].key==items[l].key) ++r;
            const u64 z=r-l;
            for (size_t i=l;i<r;++i) {
                hash=hash*1000000007+items[i].key;
                hash=hash*1000000007+items[i].label;
            }
            if (z>=2) {
                ++groups;
                pairs+=z*(z-1)/2;
                if (z>width) {
                    width=z;
                    example=items[l].key;
                    left=items[l].label;
                    right=items[l+1].label;
                }
                for (size_t i=l;i<r;++i) items[n++]=items[i];
            }
            l=r;
        }
        items.resize(n);
        std::cout<<period<<','<<h<<','<<total<<','<<count<<','<<groups<<','<<n<<','
                 <<pairs<<','<<width<<','<<example<<','<<left<<','<<right<<','<<hash<<std::endl;
        std::fprintf(stderr,"period %d depth %d, left %zu, CPU %.3f\n",period,h,items.size(),
                     double(std::clock())/CLOCKS_PER_SEC);
    }
    void run(int start) {
        prepare();
        int prev=0;
        std::cout<<"period,depth,total,checked,groups,left,pairs,width,key,left_id,right_id,hash\n";
        for (int h=start;;h=std::min(h+step,until)) {
            layer(prev,h);
            if (items.empty() || h==until) break;
            prev=h;
        }
        if (!items.empty()) {
            for (size_t i=0;i<std::min(items.size(),size_t(40));++i)
                std::cerr<<items[i].key<<' '<<items[i].label<<'\n';
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc!=6 && argc!=7) {
        std::fprintf(stderr,"usage: periodic_paths MAX_PERIOD START_BITS END_BITS TABLE_DEPTH STEP [check]\n");
        return 2;
    }
    int m=std::stoi(argv[1]),start=std::stoi(argv[2]),last=std::stoi(argv[3]);
    int d=std::stoi(argv[4]),step=std::stoi(argv[5]);
    if (m<1 || m>max_period || start<m || start>last || last>63 ||
        d<1 || d>25 || step<=0 || step>63 || (argc==7 && std::string(argv[6])!="check")) return 2;
    Search(m,last,d,step,argc==7).run(start);
}
