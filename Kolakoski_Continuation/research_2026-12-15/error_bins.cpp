// Bound the collision probability of the unit error bins for every line.
// Input: error_bins LAST_B REFERENCE.csv [reverse]. Stdout: sweep ledger.
// Scan W[P+1:2P] in prefix *lengths* with both endpoints included.
#include "tile.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using U=std::uint64_t;
using I=std::int64_t;
using Size=std::uint32_t;
struct Bin { I count=0,lo=0,hi=0; };
struct Event {
    int num,den;
    I change;
    bool operator<(const Event& b) const {
        return I(num)*b.den<I(b.num)*den;
    }
};
int bin(int x) { return (x-(x<0))/2; }

void test(int b,const std::vector<int>& D,bool reverse,std::ostream& ref) {
    const int n=1<<b, K=1<<std::min(10,b-1), gap=n/K;
    assert(int(D.size())==n && !(gap&1));
    const U scale=U(n)<<12;
    int low=*std::min_element(D.begin(),D.end()), high=*std::max_element(D.begin(),D.end());
    assert(high-low<=100000);
    std::vector<Bin> bins(bin(high)-bin(low)+1);
    std::vector<uint16_t> w(n);
    I lo=0,hi=0,diag=0;
    for (int i=0;i<n;++i) {
        const int t=n+i+1;
        I a=scale/t,c=(scale+t-1)/t;
        assert(2048<=a && a<=c && c<=4096);
        lo+=a; hi+=c; diag+=c*c;
        w[i]=uint16_t(c);
        auto& r=bins[bin(D[i])-bin(low)];
        ++r.count; r.lo+=a; r.hi+=c;
    }
    for (int k=bin(low);k<=bin(high);++k) {
        const auto& z=bins[k-bin(low)];
        if (z.count) ref<<b<<','<<k<<','<<z.count<<','<<z.lo<<','<<z.hi<<'\n';
    }
    const int R=(high-low)/2;
    std::vector<I> hist(2*R+5);
    std::vector<Event> events;
    I free=0;
    U fingerprint=14695981039346656037ull;
    for (int t=1;t<K;++t) {
        std::fill(hist.begin(),hist.end(),0);
        const int m=t*gap;
        for (int j=0;j<n-m;++j) {
            int i=reverse?n-1-m-j:j;
            int y=D[i+m]-D[i];
            assert(y%2==0);
            hist[R+2+y/2]+=Size(w[i])*w[i+m];
        }
        I best=0;
        for (int k=-R-1;k<=R+1;++k) {
            const int a=R+2+k;
            fingerprint=(fingerprint^U(hist[a]))*1099511628211ull;
            best=std::max(best,hist[a]+hist[a+1]);
            I change=hist[a+1]-hist[a-1];
            if (change) events.push_back({k,t,change});
        }
        free+=best;
    }
    std::sort(events.begin(),events.end());
    I cur=0,peak=0;
    int ax=0,ay=1;
    for (size_t i=0;i<events.size();) {
        size_t j=i;
        int y=events[i].den,x=events[i].num;
        do {
            cur+=events[j].change;
            if (events[j].den<y) {y=events[j].den;x=events[j].num;}
            ++j;
        } while (j<events.size() && !(events[i]<events[j]));
        assert(0<=cur && cur<=free);
        if (cur>peak) {peak=cur; ax=x; ay=y;}
        i=j;
    }
    assert(!cur && peak<=free);
    std::cout<<b<<','<<n<<','<<K<<','<<gap<<','<<scale<<','<<low<<','<<high<<','
             <<lo<<','<<hi<<','<<diag<<','<<peak<<','<<free<<','<<ax<<','<<ay<<','
             <<fingerprint<<'\n'<<std::flush;
    ref.flush();
    assert(std::cout && ref);
    std::cerr<<"b "<<b<<" peak "<<peak<<" events "<<events.size()
             <<" CPU "<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
}
}

int main(int argc,char** argv) {
    const bool reverse=argc==4 && std::string(argv[3])=="reverse";
    if (argc!=3 && !reverse) {
        std::cerr<<"error_bins LAST_B REFERENCE.csv [reverse]\n";
        return 2;
    }
    const int last=std::stoi(argv[1]);
    assert(last>=1 && last<=27);
    std::ofstream ref(argv[2]);
    ref<<"b,bin,count,lo,hi\n";
    std::cout<<"b,P,K,gap,scale,min,max,lo,hi,diag,peak,free,num,den,hash\n";
    kola::Driver driver;
    // Alternative: K=122112... obtained by reading its own runs in bytes.
    std::vector<uint8_t> k{1,2,2};
    size_t at=2;
    auto digit=[&](size_t i) {
        if (!reverse) return int(1+driver[i]);
        while (k.size()<=i+1) {
            auto c=3-k.back();
            if (k[at++]==2) k.push_back(c);
            k.push_back(c);
        }
        return int(k[i+1]);
    };
    int x=0;
    for (int i=0;i<2;++i) x+=2*digit(i)-3;
    for (int b=1;b<=last;++b) {
        std::vector<int> D(1<<b);
        for (int i=0;i<1<<b;++i) D[i]=(x+=2*digit((1<<b)+i)-3);
        test(b,D,reverse,ref);
    }
}
