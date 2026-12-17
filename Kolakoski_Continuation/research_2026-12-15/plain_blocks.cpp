// Local counts of ordinary fixed-length substrings, with lookahead.
// Each input block contains D_h starts. Compress the incidence table
// between ordinary words and complete copies of shifted depth-h tiles.
#include "stream.hpp"
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <ctime>
#include <map>
#include <numeric>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif

namespace {
using namespace kola;
using Slice=std::vector<u32>;

struct Tile {
    u32 next;
    std::string guarded;
    Slice ids;
    // ids lists the ranks of the ordinary strings starting here.
    u32 length() const { return ids.size(); }
};

Tile make_tile(int h,u32 key) {
    std::string whole(1,'1'+(key&1)),row=whole;
    u32 next=0;
    for(int j=1;j<=h;j++) {
        int c=(key>>j)&1;
        next|=u32(c^(row.size()&1))<<j;
        // Ordinary integration with one extra site on the left and
        // a right guard if the last run is a singleton.
        std::string result(1,'2'-c);
        for(char x:whole) {
            result.append(x-'0','1'+c);
            c^=1;
        }
        if(whole.back()=='1') result.push_back('1'+c);
        whole=result;
        // The row of starting sites has both boundaries shifted.
        c=(key>>j)&1;
        result.clear();
        for(char x:row) {
            result.push_back('2'-c);
            if(x=='2') result.push_back('1'+c);
            c^=1;
        }
        row=result;
        assert(whole.compare(0,row.size(),row)==0);
    }
    return {next,whole,Slice(row.size())};
}

struct Shapes {
    Slice keys,ends,weight,shape;
    std::vector<Tile> tiles;
    u32 prior=0;
    u32 width,n;
    Shapes(int h,u32 scale):width(size_at(h)),n((scale*width)>>(h+1)) {
        std::map<std::string,u32> ranks;
        std::vector<Slice> covers;
        for(u32 x=0;x<(2u<<h);x++) {
            tiles.push_back(make_tile(h,x));
            Tile& t=tiles.back();
            if((x&1)&&t.next==0) {assert(!prior);prior=x;}
            if(t.length()-1+n>t.guarded.size()) {
                std::fprintf(stderr,"A guard is too short for this scale.\n");
                std::exit(2);
            }
            for(u32 i=0;i<t.length();i++) {
                auto [it,new_rank]=ranks.emplace(t.guarded.substr(i,n),covers.size());
                if(new_rank) covers.emplace_back();
                t.ids[i]=it->second;
                covers[it->second].push_back(x);
            }
        }
        assert(prior);
        std::map<Slice,u32> distinct;
        for(const auto& v:covers) {
            auto [it,first]=distinct.emplace(v,weight.size());
            if(first) {
                keys.insert(keys.end(),v.begin(),v.end());
                ends.push_back(keys.size());
                weight.push_back(0);
            }
            shape.push_back(it->second);
            ++weight[it->second];
        }
        assert(std::accumulate(covers.begin(),covers.end(),0u,
            [](u32 a,const Slice& v){return a+v.size();})==width);
        std::fprintf(stderr,"h=%d length=%u words=%zu groups=%zu incidences=%zu\n",
            h,n,covers.size(),weight.size(),keys.size());
    }
};

void scan(int h,int last,u32 scale) {
    Shapes a(h,scale);
    u32 prior=a.prior;
    const u32 width=a.width;
    Slice copies(a.tiles.size()),base(a.ends.size()),extra(a.shape.size()),touched;
    std::vector<u64> hist(width+1);
    u32 left=1,phase=0;
    ByteStream stream;
    u64 bits=stream.chunk(0)>>1,pos=1,stop=1;
    std::puts("N,h,n,sites,blocks,words,groups,pairs,distinct,site_histogram");
    for(int N=h;N<=last;++N,stop*=3) {
        for(u64 block=(N==h?0:stop/3);block<stop;block++) {
            std::fill(copies.begin(),copies.end(),0);
            u32 rest=width-left,key=0;
            while(rest) {
                if(!(pos&63)) bits=stream.chunk(pos);
                key=phase|(bits&1);
                bits>>=1;
                ++pos;
                const Tile& t=a.tiles[key];
                phase=t.next;
                if(t.length()>rest) break;
                ++copies[key];
                rest-=t.length();
            }
            u32 i=0;
            for(u32 g=0;g<a.ends.size();g++) {
                u32 total=0;
                for(;i<a.ends[g];i++) total+=copies[a.keys[i]];
                base[g]=total;
                hist[total]+=a.weight[g];
            }
            auto add=[&](const Tile& t,u32 low,u32 high) {
                for(u32 j=low;j<high;j++) {
                    u32 z=t.ids[j];
                    if(!extra[z])touched.push_back(z);
                    ++extra[z];
                }
            };
            const auto& t=a.tiles[prior];
            add(t,t.length()-left,t.length());
            add(a.tiles[key],0,rest);
            for(u32 z:touched) {
                u32 c=base[a.shape[z]];
                assert(hist[c] && c+extra[z]<=width);
                --hist[c];
                ++hist[c+extra[z]];
                extra[z]=0;
            }
            touched.clear();
            prior=key;
            left=rest?a.tiles[key].length()-rest:0;
        }
        u64 sites=0,pairs=0,distinct=0;
        u32 peak=0;
        for(u32 i=1;i<=width;i++) {
            sites+=i*hist[i];
            pairs+=i*hist[i]*i;
            distinct+=hist[i];
            if(hist[i])peak=i;
        }
        assert(sites==size_at(N) && distinct+hist[0]==stop*a.shape.size());
        std::printf("%d,%d,%u,%lu,%lu,%zu,%zu,%lu,%lu,",N,h,a.n,sites,stop,
                    a.shape.size(),a.ends.size(),pairs,distinct);
        for(u32 i=1;i<=peak;i++)std::printf("%s%lu",i==1?"":" ",i*hist[i]);
        std::puts("");
        std::fflush(stdout);
        std::fprintf(stderr,"N=%d h=%d CPU %.3f\n",N,h,double(std::clock())/CLOCKS_PER_SEC);
    }
}
}

int main(int argc,char** argv) {
    if(argc!=4) return 2;
    int h=std::stoi(argv[1]),last=std::stoi(argv[2]),scale=std::stoi(argv[3]);
    if(h<1||h>11||last<h||last>28||scale<1||scale>2)return 2;
    scan(h,last,scale);
    return std::fflush(stdout)?1:0;
}
