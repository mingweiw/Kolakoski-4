// Replay the maximum shared class at each stage of periodic_paths.
// Literal integration up to one period. Beyond that period use the
// entire prefix before the marked position in a single reverse pass.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#ifdef NDEBUG
#error Keep assertions.
#endif
namespace {
using u64=std::uint64_t;
using u32=std::uint32_t;
using Word=std::vector<unsigned char>;

// Undo one digit on a list of exit colors, stored from low bit upward.
// No phase table or code from the forward computation is used here.
struct Inverse {
    int d;
    std::array<std::vector<u32>,2> table;
    explicit Inverse(int depth):d(depth) {
        for (int a:{0,1}) table[a].push_back(0);
        for (int h=1;h<=d;++h) {
            std::array<std::vector<u32>,2> t;
            for (auto& v:t) v.resize(1u<<h);
            for (u32 exit=0;exit<(1u<<h);++exit) {
                unsigned i=1-(exit&1);
                u32 u=table[i][exit>>1];
                t[0][exit]=2*u+i;
                t[1][exit]=2*table[i][u]+i;
            }
            table.swap(t);
        }
    }
    u64 undo(unsigned a, int h, u64 end) const {
        assert(h>=0 && h<63 && end<(u64(1)<<h));
        if (h<=d) return table[a][end]&((u64(1)<<h)-1);
        unsigned i=1-(end&1);
        u64 v=undo(i,h-1,end>>1);
        if (a) v=undo(i,h-1,v);
        return 2*v+i;
    }
};

std::vector<int> path(u32 label) {
    std::vector<int> trits;
    while (label>=3) {trits.push_back(label%3); label/=3;}
    assert(label==1 && !trits.empty());
    std::reverse(trits.begin(),trits.end());
    const int n=trits.size();
    for (int i=1;i<n;++i)
        if (n%i==0) assert(!std::equal(trits.begin(),trits.end()-i,trits.begin()+i));
    return trits;
}

u64 read(const Inverse& q,u32 label,int height) {
    auto trits=path(label);
    int n=trits.size();
    Word row{static_cast<unsigned char>(trits[0]!=0)};
    size_t p=0;
    u64 key=row[0];
    // At stage n the marked seed must equal the original seed.
    for (int i=0;i<n;++i) {
        assert(p<row.size() && row[p]==(trits[i]!=0));
        unsigned c=(trits[(i+1)%n]!=0)^(p%2);
        key|=u64(c)<<(i+1);
        Word next;
        size_t index=0;
        for (size_t t=0;t<row.size();++t) {
            if (p==t) index=next.size()+(trits[i]==2);
            next.push_back(c);
            if (row[t]) next.push_back(c);
            c=1-c;
        }
        p=index;
        row.swap(next);
    }
    assert(row[p]==(key&1));
    for (int done=n+1;done<height;done+=n) {
        int t=std::min(done-1,height-(n+1));
        // The exit before the marked site must be the known prefix
        // of the original colors. Reconstruct all needed entrance bits.
        u64 u=(key>>1)&((u64(1)<<t)-1);
        for (size_t j=p;j>0;--j) u=q.undo(row[j-1],t,u);
        assert((((u64(1)<<done)-1) & (u<<(n+1))) == (key>> (n+1) << (n+1)));
        key|=u<<(n+1);
    }
    return key&((u64(1)<<height)-1);
}
}
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    int d=std::stoi(argv[1]);
    if (d<1 || d>23) return 2;
    Inverse q(d);
    std::string s;
    assert(std::getline(std::cin,s));
    assert(s=="period,depth,total,checked,groups,left,pairs,width,key,left_id,right_id,hash");
    unsigned tested=0,finals=0;
    while (std::getline(std::cin,s)) {
        for (auto& c:s) if (c==',') c=' ';
        std::istringstream in(s);
        u64 p,h,total,checked,groups,left,pairs,width,key,x,y,hash;
        assert(in>>p>>h>>total>>checked>>groups>>left>>pairs>>width>>key>>x>>y>>hash);
        assert(p>=1 && p<=18 && h>0 && h<64);
        if (!left) { assert(!x && !y && !key); ++finals; continue; }
        assert(x<y && y<1000000000);
        for (u64 m:{x,y}) {
            assert(read(q,m,h)==key);
            ++tested;
        }
    }
    assert(tested && finals);
    std::cout<<tested<<" extremal periodic path prefixes verified. "<<finals<<" completed searches.\n";
}
