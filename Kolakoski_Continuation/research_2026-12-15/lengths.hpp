#pragma once

// Optional side calculation in phase_certificate.cpp. The entries of
// allN from global.cpp count complete copies before a terminal partial
// tile. Process both terminal orientations at once. Keep 128-bit sums.
#include "packed.hpp"
#include <fstream>
#include <iostream>
#include <numeric>

namespace actual_lengths {
using wide=__uint128_t;
inline std::string decimal(wide x) {
    std::string s;
    do { s.push_back('0'+x%10); x/=10; } while(x);
    std::reverse(s.begin(),s.end());
    return s;
}

constexpr u32 chunk=1u<<19;
inline void collect(const Packed& t,int h,const std::string& prefix,std::ostream& output,
                    std::ostream* moments=nullptr) {
    assert(2<=h && h<=31 && (t.h==h || t.h+1==h));
    const u32 count=1u<<h;
    const std::string name=prefix+std::to_string(h);
    std::ifstream left(name,std::ios::binary),right(name,std::ios::binary);
    left.exceptions(std::ios::badbit | std::ios::failbit);
    right.exceptions(std::ios::badbit | std::ios::failbit);
    u64 tail, last, tiles=0;
    int n;
    left >> n >> last >> tail;
    assert(n==h && last<2ull*count && tail<size_at(h));
    char nl=left.get();
    assert(nl=='\n');
    const auto start=left.tellg();
    std::vector<unsigned char> a(chunk),b(chunk);
    for (u64 i=0;i<2ull*count;i+=chunk) {
        const auto len=std::min<u64>(chunk,2ull*count-i);
        left.read(reinterpret_cast<char*>(a.data()),len);
        tiles=std::accumulate(a.begin(),a.begin()+len,tiles);
    }
    assert(tiles>0 && tiles<=size_at(h) && left.peek()==EOF);
    left.clear();
    left.seekg(start);
    right.seekg(start+std::streamoff(count));
    const u64 mass=size_at(h)-tail;
    u64 check=0,half=0,small=0,large=0;
    u32 longest=0;
    int peak=0;
    wide overlap=0,second=0,collisions=0,canonical=0,pair_squares=0;
    u64 smallest=mass,largest=0;
    for (u32 i=0;i<count;i+=chunk) {
        const u32 len=std::min<u32>(chunk,count-i);
        left.read(reinterpret_cast<char*>(a.data()),len);
        right.read(reinterpret_cast<char*>(b.data()),len);
        for (u32 j=0;j<len;j+=2) {
            const auto add=[&](u32 digit,u32 size,int sign) {
                const u64 copies=u32(a[j+digit])+b[j+digit];
                if ((last&(count-1))==i+j+digit) assert(tail<size);
                half+=size;
                check+=copies*size;
                longest=std::max(longest,size);
                peak=std::max(peak,std::abs(sign));
                const wide scaled=wide(size)*tiles;
                second+=wide(size)*size*copies;
                if (moments) {
                    collisions+=wide(copies)*copies*size;
                    canonical+=wide(size)*size;
                    pair_squares+=wide(copies*size)*(copies*size);
                    smallest=std::min(smallest,copies);
                    largest=std::max(largest,copies);
                }
                overlap+=std::min<wide>(mass,scaled)*copies;
                if (2*scaled<mass) small+=copies*size;
                if (scaled>2*mass) large+=copies*size;
            };
            if (h==t.h) {
                const auto x=t.get(i+j),y=t.get(i+j+1);
                add(0,x.length,x.sum);
                add(1,y.length,y.sum);
            } else {
                // One extra upper level, emitting either one or two
                // runs with identical seed in the lower dictionary.
                const u32 key=(i+j)/2;
                const auto x=t.get(key),y=t.get(x.next|(key&1));
                add(0,x.length,x.sum);
                add(1,x.length+y.length,x.sum+y.sum);
            }
        }
    }
    assert(2*half==size_at(h) && check==mass && small+large<=mass);
    assert(second*tiles>=wide(mass)*mass && overlap<=wide(tiles)*mass);
    output<<h<<','<<mass<<','<<tiles<<','<<longest<<','<<peak<<','
          <<decimal(second)<<','<<decimal(overlap)<<','<<small<<','<<large<<std::endl;
    if (moments)
        *moments<<h<<','<<h<<','<<mass<<','<<tiles<<','<<smallest<<','<<largest<<','
                <<decimal(second)<<','<<decimal(collisions)<<','<<decimal(canonical)<<','
                <<decimal(pair_squares)<<std::endl;
}
}

namespace actual_lengths {
template<class Count>
void chain_data(const Packed& t,int n,u64 sites,std::istream& src,std::ostream& out) {
    // The paired count file uses the same key up to the absent last bit.
    const u32 total=1u<<t.h;
    std::vector<Count> row(chunk);
    u64 mass=0,tiles=0,smallest=sites,largest=0;
    wide squares=0,collisions=0,canonical=0,pair_squares=0;
    for (u32 i=0;i<total;i+=chunk) {
        const u32 len=std::min<u32>(chunk,total-i);
        src.read(reinterpret_cast<char*>(row.data()),sizeof(Count)*len);
        for (u32 j=0;j<len;++j) {
            const u64 m=row[j],l=t.get(i+j).length;
            assert(m<=(sites-mass)/l);
            tiles+=m;
            mass+=m*l;
            smallest=std::min(smallest,m);
            largest=std::max(largest,m);
            squares+=wide(l)*l*m;
            collisions+=wide(m)*m*l;
            canonical+=wide(l)*l;
            pair_squares+=wide(m*l)*(m*l);
        }
    }
    assert(src.peek()==EOF && mass==sites && tiles && squares*tiles>=wide(sites)*sites);
    out<<n<<','<<t.h<<','<<mass<<','<<tiles<<','<<smallest<<','<<largest<<','
       <<decimal(squares)<<','<<decimal(collisions)<<','<<decimal(canonical)<<','
       <<decimal(pair_squares)<<std::endl;
}

inline void chain(const Packed& t,const std::string& stem,std::ostream& out) {
    std::ifstream f(stem+std::to_string(t.h),std::ios::binary);
    f.exceptions(std::ios::failbit | std::ios::badbit);
    int n,h,width;
    u64 sites;
    f>>n>>h>>sites>>width;
    const char nl=f.get();
    assert(nl=='\n' && h==t.h && n>h && n<=31 && sites<=size_at(n) && sites>0);
    if (width==2) chain_data<std::uint16_t>(t,n,sites,f,out);
    else {
        assert(width==8);
        chain_data<u64>(t,n,sites,f,out);
    }
}
}
