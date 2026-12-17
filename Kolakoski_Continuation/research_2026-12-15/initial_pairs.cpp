// ./initial_pairs 33 52 all pairs.csv spans.csv
// Record all collisions of the initial phase lists, including opposite
// seeds. The marker files at heights >=base are emitted by wide_counts.
// The shorter lists can be calculated economically from scratch.
// For last<base an optional final multiplier replaces 24 in the cut cap.
#include "highcuts.hpp"

#include <algorithm>
#include <ctime>
#include <iostream>
#include <memory>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Assertions are required for the collision scan.
#endif

namespace {
using namespace kola;
u64 mask(int h) { return (2ull<<h)-2; }
struct Part { u64 length,next; };
struct Decoder {
    int low;
    std::vector<Table> data;
    explicit Decoder(int limit):low(limit) {
        for (int j=0;j<=limit;++j) data.emplace_back(j);
    }
    Part step(int j,u64 key) const {
        if (j<=low) {
            const auto v=data[j].lookup(u32(key));
            return {v.length,v.next};
        }
        u64 first=key>>1;
        auto x=step(j-1,first);
        if (key&1) {
            auto y=step(j-1,x.next|(first&1));
            x.length+=y.length;
            x.next=y.next;
        }
        return {x.length,(x.next<<1)|((~key)&2)};
    }
    // In the forward direction, place the first symbol of the next
    // run and everything it generates. Going left, reverse the row by
    // complementing every entering color at its current end.
    u64 flank(int h,u64 phase,bool left) const {
        u64 len=0;
        if (left) phase^=mask(h);
        for (int j=h-1;j>=0;--j) {
            const Part v=step(j,phase>>1);
            phase=v.next;
            len+=v.length;
        }
        return len;
    }
};

struct Order {
    u64 phase;
    u32 p;
    bool operator<(const Order& b) const {
        return phase!=b.phase ? phase<b.phase : p<b.p;
    }
};

struct Scan {
    const int base;
    const u64 end;
    const u64 factor;
    const std::string stem;
    std::ofstream pairs,spans;
    Decoder decode;
    Driver word;
    Scan(int n,const std::string& dir,const std::string& a,const std::string& b,u64 multiplier)
        :base(n),end(size_at(n)),factor(multiplier),stem(dir),decode(std::min(n,23)) {
        pairs.exceptions(std::ios::badbit|std::ios::failbit);
        spans.exceptions(std::ios::badbit|std::ios::failbit);
        pairs.open(a);
        spans.open(b);
        pairs<<"h,t,p,key,later,cut,second,left,gap,letter\n";
        spans<<"h,count,last_ordinal,last_key,last_cut,duplicates,first_p\n";
    }
    void load(int h,std::vector<Marker>& values) {
        const u64 cap=factor<<(h/2);
        if (h<base) {
            u64 phase=mask(h),pos=0;
            for (u64 i=0;i<cap && pos<end;++i) {
                const u64 key=phase|word[i];
                values.push_back({key,pos});
                auto v=decode.step(h,key);
                phase=v.next;
                pos+=v.length;
            }
        } else {
            std::ifstream f(stem+std::to_string(h)+".marks",std::ios::binary|std::ios::ate);
            f.exceptions(std::ios::badbit|std::ios::failbit);
            const u64 n=f.tellg();
            assert(n && n%sizeof(Marker)==0 && n/sizeof(Marker)<=cap);
            values.resize(n/sizeof(Marker));
            f.seekg(0);
            f.read(reinterpret_cast<char*>(values.data()),n);
        }
        const auto count=values.size();
        assert(count && count<(1ull<<32) && values.front().position==0);
        assert(values.front().key==mask(h)+1);
        for (u64 i=0;i<count;++i) {
            const auto [key,x]=values[i];
            assert(key<=mask(h)+1 && (key&1)==word[i] && bool(key&2)==!(i&1));
            if (i) assert(values[i-1].position<x);
        }
        const auto [key,x]=values.back();
        const auto v=decode.step(h,key);
        assert(x<end && (count==cap || x+v.length>=end));
    }

    void run(int h) {
        std::vector<Marker> val;
        load(h,val);
        std::vector<Order> order(val.size());
        for (u32 i=0;i<val.size();++i) order[i]={val[i].key&~1ull,i};
        std::sort(order.begin(),order.end());
        u64 pairs_seen=0;
        size_t first=val.size();
        for (size_t low=0,high=1;low<val.size();low=high++) {
            const u64 phase=order[low].phase;
            while (high<val.size() && order[high].phase==phase) ++high;
            if (high-low<=1) continue;
            const u64 left=decode.flank(h,phase,true), gap=decode.flank(h,phase,false);
            u64 width[2]={};
            for (size_t i=low;i<high;++i) {
                const u32 p=order[i].p;
                const auto [key,x]=val[p];
                if (p) assert(left<x);
                const auto next=decode.step(h,key);
                const u64 reach=next.length+decode.flank(h,next.next,false);
                assert(reach>gap);
                if (width[key&1]) assert(width[key&1]==reach);
                width[key&1]=reach;
                if (p+1<val.size()) {
                    assert(val[p+1].position==x+next.length);
                    assert((val[p+1].key&~1ull)==next.next);
                }
                for (size_t j=low;j<i;++j) {
                    ++pairs_seen;
                    first=std::min(first,size_t(p));
                    const u32 t=order[j].p;
                    const auto [prior,start]=val[t];
                    assert(t<p && ((prior^key)&~1ull)==0);
                    pairs<<h<<','<<t<<','<<p<<','<<prior<<','<<key<<','<<start<<','<<x<<','
                         <<left<<','<<gap<<','<<(prior==key?reach:0)<<'\n';
                }
            }
        }
        const auto [key,x]=val.back();
        spans<<h<<','<<val.size()<<','<<val.size()-1<<','<<key<<','<<x<<','<<pairs_seen<<','
             <<first<<std::endl;
        pairs.flush();
        std::fprintf(stderr,"h=%d, %zu cuts, %lu pairs, CPU %.1fs\n",
                     h,val.size(),pairs_seen,double(std::clock())/CLOCKS_PER_SEC);
    }
};
}

int main(int argc,char** argv) {
    if (argc!=6 && argc!=7) return 2;
    const int base=std::stoi(argv[1]),last=std::stoi(argv[2]);
    if (base<3 || base>33 || last<1 || last>base+20) return 2;
    const int factor=argc==7?std::stoi(argv[6]):24;
    if (factor<1 || factor>256 || (factor!=24 && last>=base)) return 2;
    Scan scan(base,argv[3],argv[4],argv[5],factor);
    for (int h=1;h<=last;++h) scan.run(h);
    scan.pairs.close();
    scan.spans.close();
}
