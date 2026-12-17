// Every prefix marginal of the choices of the *same* top list of tiles.
// Input all2, ..., all31 from global.cpp. Optional first height.
// OMP_NUM_THREADS=1 ./cut_profile /tmp/all 31 > cut_profile.csv
// OMP_NUM_THREADS=1 ./cut_profile /tmp/all 33 32 --nibbles > extra.csv
#include "tile.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace kola;
using U128=__uint128_t;
using Byte=unsigned char;

namespace {
std::string dec(U128 x) {
    std::string s;
    do {s.push_back(char('0'+x%10)); x/=10;} while(x);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Row {
    u64 tiles=0, missing=0, smallest=~u64(0), largest=0;
    U128 squares=0, length=0, length2=0, fair2=0;
    void add(u64 z) {
        tiles+=z;
        missing+=!z;
        smallest=std::min(smallest,z);
        largest=std::max(largest,z);
        squares+=U128(z)*z;
    }
    void print(int n,int i) const {
        std::cout<<n<<','<<i<<','<<tiles<<','<<missing<<','<<smallest<<','
                 <<largest<<','<<dec(squares)<<',';
        if (length) std::cout<<dec(length)<<','<<dec(length2)<<','<<dec(fair2);
        else std::cout<<",,";
        std::cout<<'\n';
    }
};

void census(const std::string& path,int n,bool nib) {
    std::ifstream f(path,std::ios::binary);
    f.exceptions(std::ios::badbit|std::ios::failbit);
    int level;
    u64 last,tail;
    f>>level>>last>>tail;
    if (level!=n || f.get()!='\n' || last>=(u64(2)<<n) || tail>=size_at(n))
        throw std::runtime_error("invalid input header");
    const auto start=f.tellg();
    const u64 pairs=u64(1)<<n;
    f.seekg(0,std::ios::end);
    if (f.tellg()-start!=std::streamoff(nib?pairs:2*pairs))
        throw std::runtime_error("incorrect count file length");

    // Keys start at the low bit. Retain all first k-bit marginal counts,
    // and fold the remaining bits in stripes small enough for memory.
    const int k=std::min(n,22), d=std::min(k,14);
    const u32 width=1u<<d, rows=1u<<(n-k);
    std::vector<Row> result(n+1);
    std::vector<u64> low(1u<<k);
    std::vector<u32> stripe(u64(width)*rows);
    const u32 bytes=width>>nib;
    std::vector<Byte> a(bytes),b(bytes);
    for (u32 base=0;base<low.size();base+=width) {
        for (u32 j=0;j<rows;++j) {
            const u64 offset=base+(u64(j)<<k);
            f.seekg(start+std::streamoff(offset>>nib));
            f.read(reinterpret_cast<char*>(a.data()),bytes);
            f.seekg(start+std::streamoff((offset+pairs)>>nib));
            f.read(reinterpret_cast<char*>(b.data()),bytes);
            if (nib) {
                for (u32 v=0;v<bytes;++v) {
                    stripe[j*width+2*v]=(a[v]&15)+(b[v]&15);
                    stripe[j*width+2*v+1]=(a[v]>>4)+(b[v]>>4);
                }
            } else {
                for (u32 v=0;v<width;++v)
                    stripe[j*width+v]=u32(a[v])+b[v];
            }
        }
        for (int i=n;i>k;--i) {
            const u32 half=width<<(i-1-k);
            for (u32 v=0;v<half;++v) {
                const u32 x=stripe[v],y=stripe[v+half];
                result[i].add(x);
                result[i].add(y);
                // No count in a stripe exceeds 510*2048.
                stripe[v]=x+y;
            }
        }
        std::copy_n(stripe.begin(),width,low.begin()+base);
    }
    for (int i=k;i>=0;--i) {
        Table table(i);
        Row& r=result[i];
        for (u32 j=0;j<(1u<<i);++j) {
            const u64 z=low[j],l=table.lookup(j).length;
            r.add(z);
            r.length+=U128(z)*l;
            r.length2+=U128(z)*l*l;
            r.fair2+=U128(l)*l;
        }
        if (i) for (u32 j=0;j<(1u<<(i-1));++j)
            low[j]+=low[j+(1u<<(i-1))];
    }
    for (int i=0;i<=n;++i) {
        const Row& r=result[i];
        assert(r.tiles==result[0].tiles && r.tiles>0 && r.missing<(u64(1)<<i));
        assert((r.squares<<i)>=U128(r.tiles)*r.tiles);
        if (i) assert(2*r.squares>=result[i-1].squares && r.squares<=result[i-1].squares);
        if (i==n && n<=k) assert(r.length==size_at(n)-tail);
        r.print(n,i);
    }
    std::cout.flush();
    std::cerr<<"N="<<n<<" top tiles="<<result[0].tiles<<'\n';
}
}
int main(int argc,char** argv) {
    const bool nib=argc==5 && std::string(argv[4])=="--nibbles";
    if (argc<3 || (argc>4 && !nib)) return 2;
    const int n=std::stoi(argv[2]),first=argc>=4?std::stoi(argv[3]):2;
    if (first<2 || first>n || n>33) return 2;
    std::cout<<"N,i,tiles,missing,min_count,max_count,count_squares,sites,length_squares,fair_squares\n";
    for (int i=first;i<=n;++i) census(argv[1]+std::to_string(i)+(nib?".nib":""),i,nib);
}
