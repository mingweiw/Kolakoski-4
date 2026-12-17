// Affine bounds for the length of a k-fold image of an arbitrary
// smooth word. Usage: image_charge k driver_depth slope_times_1000 ...
// Slopes use units of (3/2)^k / 1000. Values below 1000 test a lower
// bound. Above 1000, test an upper bound with the opposite score.
#include "positive.hpp"
#include "tile.hpp"
#include <ctime>

int main(int argc,char** argv) {
    using namespace bound;
    if(argc<4) return 2;
    int k=std::stoi(argv[1]),d=std::stoi(argv[2]);
    if(k<1 || k>22 || d<1 || d>13) return 2;
    Language lang(d);
    kola::Table dec(k);
    const i64 pw3=kola::size_at(k)/2;
    const i64 scale=i64(1000)<<k;
    const u32 end=1u<<(k-1);
    const u32 block=512;
    std::vector<Task> a,b;
    std::cout<<"k,depth,slope,phases,visits,positive,max_charge,longest\n";
    for(int s=3;s<argc;s++) {
        int t=std::stoi(argv[s]);
        if(t==1000 || t<1 || t>2000) return 2;
        int sign=t<1000?1:-1;
        i64 center=t*pw3;
        for(const auto& z:dec.entries) {
            __int128 v=__int128(center)+__int128(scale)*z.length;
            assert(v*(limit+1)<(__int128(1)<<62));
        }
        Stats res;
        for(u32 start=0;start<end;start+=block) {
            a.clear();
            for(u32 i=start;i<std::min(end,start+block);i++)
                for(u32 x=0;x<2;x++) a.push_back({2*i+x,2+x,0});
            for(int j=1;!a.empty();j++) {
                if(j>limit || a.size()>(1u<<23)) {
                    std::cerr<<"Unresolved at "<<start<<" level "<<j<<" size "<<a.size()<<"\n";
                    return 1;
                }
                b.clear();
                res.visits+=a.size();
                for(const Task& z:a) {
                    auto v=dec.lookup(z.key);
                    i64 val=z.credit+sign*(center-scale*v.length);
                    if(val<=0) continue;
                    res.peak=std::max(res.peak,val);
                    ++res.positives;
                    res.longest=std::max(res.longest,j);
                    const auto p=lang.links[z.state];
                    for(u32 x=0;x<2;x++) if(p.digit[x])
                        b.push_back({v.next|x,p.digit[x],val});
                }
                a.swap(b);
            }
        }
        std::cout<<k<<','<<d<<','<<t<<','<<end<<','<<res.visits<<','
                 <<res.positives<<','<<res.peak<<','<<res.longest<<std::endl;
        std::cerr<<"Slope "<<t<<", error "<<double(res.peak)/pw3/1000
                 <<", CPU "<<double(std::clock())/CLOCKS_PER_SEC<<"\n";
    }
}
