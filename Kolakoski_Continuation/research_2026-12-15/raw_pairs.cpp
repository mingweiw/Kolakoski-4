// Count longest common words in both directions by length and derivative height.
// ./raw_pairs 12 > raw_pairs.csv
// ./raw_pairs 12 1 --maximal > maximal.csv
#include "tile.hpp"
#include "table_memory.hpp"
#include <algorithm>
#include <cstring>
#include <iostream>
#include <map>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
using Indices=LargeTable<u32>;

std::string fixed_word(u32 m) {
    std::string w;
    w.reserve(m+2);
    w.append("22");
    for (u32 j=1;w.size()<m;++j) {
        assert(j<w.size());
        w.append(w[j]-'0',j%2?'1':'2');
    }
    w.resize(m);
    return w;
}

// Sort just the first 2^r symbols of each suffix. A missing symbol is
// lexicographically smaller than either digit. Ties need no further sort.
Indices order(const std::string& w,u32 cap) {
    const u32 m=w.size();
    Indices p(m),rank(m),temp(m),start(4,0);
    u32 distinct=2;
    for (u32 i=0;i<m;++i) ++start[1+(rank[i]=w[i]-'0')];
    start[2]+=start[1];
    for (u32 i=0;i<m;++i) p[start[rank[i]]++]=i;
    for (u32 width=1;width<cap && distinct<m;width*=2) {
        start.assign(distinct+2,0);
        for (u32 v:rank) ++start[v+1];
        for (u32 j=2;j<=distinct;++j) start[j]+=start[j-1];
        // Stable sort on the first rank, with input sorted by second rank.
        for (u32 i=m-width;i<m;++i) temp[start[rank[i]]++]=i;
        for (u32 j:p) if (j>=width) {
            const auto i=j-width;
            temp[start[rank[i]]++]=i;
        }
        assert(start[distinct]==m);
        p.swap(temp);
        distinct=0;
        u32 x=0,y=0;
        for (u32 i:p) {
            u32 a=rank[i],b=i+width<m?rank[i+width]:0;
            assert(x<a || (x==a && y<=b));
            distinct+=(x!=a || y!=b);
            temp[i]=distinct;
            x=a;
            y=b;
        }
        rank.swap(temp);
    }
    return p;
}

u32 common(const std::string& w,u32 a,u32 b,u32 cap) {
    assert(a!=b && a<w.size() && b<w.size());
    cap=std::min(cap,u32(w.size())-std::max(a,b));
    u32 j=0;
    const char* x=w.data()+a;
    const char* y=w.data()+b;
    while (j+16<=cap && std::memcmp(x+j,y+j,16)==0) j+=16;
    while (j<cap && x[j]==y[j]) ++j;
    assert(j==cap || x[j]<y[j]);
    return j;
}

// Parent coordinates refer to W again. An exposed singleton is removed.
// Stop as soon as the current word is empty or has one letter.
u32 height(const std::string& w,const Indices& parent,u32 start,u32 len) {
    u32 lo=start,hi=lo+len,h=0;
    while (hi>lo+1) {
        const u32 a=parent[lo]+(w[lo]!=w[lo+1]);
        const u32 b=parent[hi-1]+(w[hi-1]==w[hi-2]);
        assert(a<=b && b-a<hi-lo);
        lo=a;
        hi=b;
        ++h;
    }
    return h;
}

struct Edge { u32 index,length,h; };

// For each interval of suffix ranks, count preceding 1's and 2's.
// The unique suffix without a predecessor pairs with either class.
struct Before {
    u32 one=0, two=0;
    void add(char c) {
        one += c=='1';
        two += c=='2';
    }
};

void maximal(u32 n) {
    const u32 m=size_at(n);
    const auto w=fixed_word(m);
    const auto p=order(w,m);
    Indices parent(m);
    for (u32 i=1;i<m;++i) parent[i]=parent[i-1]+(w[i-1]!=w[i]);
    struct Link { u32 index,length,h; Before prefix; };
    std::vector<Link> stack;
    std::map<std::pair<u32,u32>,u64> freq;
    Before prefix{};
    u64 mass=0, total=0;
    for (u32 i=1;i<=m;++i) {
        if (p[i-1]) prefix.add(w[p[i-1]-1]);
        const u32 l=i<m?common(w,p[i-1],p[i],m):0;
        u32 h=m;
        while (!stack.empty() && stack.back().length>=l) {
            const auto e=stack.back();
            stack.pop_back();
            const u32 left=stack.empty()?0:stack.back().index;
            const Before start=stack.empty()?Before{}:stack.back().prefix;
            u64 pairs=u64(e.index-left)*(i-e.index);
            const u64 same=u64(e.prefix.one-start.one)*(prefix.one-e.prefix.one)
                          +u64(e.prefix.two-start.two)*(prefix.two-e.prefix.two);
            assert(pairs>=same);
            pairs=2*(pairs-same);
            if (pairs && e.length) {
                freq[{e.length,e.h}]+=pairs;
                mass+=pairs*e.length;
                total+=pairs;
            }
            if (e.length==l) h=e.h;
        }
        if (i==m) break;
        if (h==m) h=height(w,parent,p[i],l);
        stack.push_back({i,l,h,prefix});
    }
    assert(stack.empty());
    const u64 ones=std::count(w.begin(),w.end(),'1'),twos=m-ones;
    assert(mass==ones*(ones-1)+twos*(twos-1));
    for (const auto& row:freq)
        std::cout<<n<<','<<row.first.first<<','<<row.first.second<<','<<row.second<<'\n';
    std::cout.flush();
    std::cerr<<"N="<<n<<" full maximal matches="<<total<<", covered pairs="<<mass<<'\n';
}

void census(u32 n,bool reverse) {
    assert(n>=1 && n<=18);
    const u32 m=size_at(n);
    const u32 cap=m>>(n+1);
    const auto w=fixed_word(m);
    const std::string rev=reverse?std::string(w.rbegin(),w.rend()):"";
    const auto& sorted=reverse?rev:w;
    const auto p=order(sorted,cap);
    Indices parent(m);
    for (u32 i=1;i<m;++i) parent[i]=parent[i-1]+(w[i-1]!=w[i]);
    std::vector<std::vector<u64>> counts(cap+1,std::vector<u64>(n+1));
    std::vector<Edge> stack;
    // Every pair of leaves in sorted order is counted at the rightmost
    // minimum of their intervening adjacent common-prefix lengths.
    for (u32 i=1;i<=m;++i) {
        const u32 l=i<m?common(sorted,p[i-1],p[i],cap):0;
        u32 h=n+1;
        while (!stack.empty() && stack.back().length>=l) {
            const auto e=stack.back();
            stack.pop_back();
            const u32 left=stack.empty()?0:stack.back().index;
            counts[e.length][e.h]+=2ull*(e.index-left)*(i-e.index);
            if (e.length==l) h=e.h; // same common prefix across adjacent ties
        }
        if (i==m) break;
        const u32 at=reverse?m-p[i]-l:p[i];
        if (h>n) h=std::min(n,height(w,parent,at,l));
        stack.push_back({i,l,h});
    }
    assert(stack.empty());
    u64 sum=0;
    for (u32 l=0;l<=cap;++l) for (u32 h=0;h<=n;++h) {
        const auto v=counts[l][h];
        if (!v) continue;
        std::cout<<n<<','<<int(reverse)<<','<<l<<','<<h<<','<<v<<'\n';
        sum+=v;
    }
    assert(sum==u64(m)*(m-1));
    std::cout.flush();
    std::cerr<<"N="<<n<<" reverse="<<reverse<<" cap="<<cap<<" ordered off-diagonal pairs="<<sum<<'\n';
}
}

int main(int argc,char** argv) {
    const bool full=argc==4 && std::string(argv[3])=="--maximal";
    if (argc!=2 && argc!=3 && !full) return 2;
    int last=std::stoi(argv[1]),first=argc>=3?std::stoi(argv[2]):1;
    if (first<1 || first>last || last>18) return 2;
    if (full) {
        std::cout<<"N,length,height,pairs\n";
        for (int n=first;n<=last;++n) maximal(n);
        return 0;
    }
    std::cout<<"N,reverse,length,capped_height,pairs\n";
    for (int n=first;n<=last;++n) {
        census(n,false);
        census(n,true);
    }
}
