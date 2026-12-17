// Address squares, support and deficits at the two largest heights.
// OMP_NUM_THREADS=1 ./orientation_edge all33.nib 24 64
// The second parameter is the packed-table depth, the third the number
// of low keys allowed per pass (one or more entire permutation cycles).
#include "packed.hpp"
#include <algorithm>
#include <array>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>

#ifdef NDEBUG
#error Keep the integer checks enabled
#endif

namespace {
using Byte=std::uint8_t;
using Digits=std::vector<Byte>;

struct Score {
    u64 n,h,ideal,sites=0,full=0,trit=0,full_seen=0,trit_seen=0;
    u64 full_deficit=0,trit_deficit=0;
    Score(u64 n,u64 h):n(n),h(h),ideal(n==h?1:3) { assert(h==n || h+1==n); }
    void add(u64 l,u64 a,u64 b) {
        assert(a<=46 && b<=46);
        sites+=l*(a+b);
        full+=l*(a*a+b*b);
        trit+=l*(a+b)*(a+b);
        full_seen+=l*((a>0)+(b>0));
        trit_seen+=l*((a+b)>0);
        full_deficit+=l*(2*ideal-std::min(ideal,a)-std::min(ideal,b));
        trit_deficit+=l*(2*ideal-std::min(2*ideal,a+b));
    }
    void tile(u64 len,u64 a,u64 b,u64 tail,u32 side) {
        assert(tail<=len);
        add(len-tail,a,b);
        if (tail) add(tail,a+!side,b+side);
    }
    void print() const {
        assert(sites==size_at(n) && trit>=full && 2*full>=trit);
        std::cout<<n<<','<<h<<','<<sites<<','<<full_deficit<<','<<full<<','
                 <<full_seen<<','<<trit_deficit<<','<<trit<<','<<trit_seen<<','
                 <<2*full-trit<<'\n';
    }
};

struct Plan {
    u32 d,width;
    std::vector<Digits> first;
    std::vector<u32> after;
    explicit Plan(u32 d):d(d),width(2u<<d),first(width),after(width) {
        assert(d>=1 && d<=10);
        for (u32 z=0;z<width;++z) {
            Digits w{Byte(z&1)};
            after[z]=z&1;
            for (u32 k=1;k<=d;++k) {
                Byte color=(z>>k)&1;
                Digits v;
                for (Byte digit:w) {
                    v.push_back(color);
                    if (digit) v.push_back(color);
                    color^=1;
                }
                after[z]|=u32(color)<<k;
                w.swap(v);
            }
            first[z]=std::move(w);
        }
    }
    std::vector<std::vector<u32>> groups(u32 cap) const {
        std::vector<std::vector<u32>> result;
        std::vector<Byte> seen(width);
        for (u32 z=0;z<width;++z) if (!seen[z]) {
            std::vector<u32> cycle;
            u32 a=z;
            do {
                assert(!seen[a] && (a&1)==(z&1));
                seen[a]=1;
                cycle.push_back(a);
                a=after[a];
            } while (a!=z);
            assert(cycle.size()<=cap);
            if (result.empty() || result.back().size()+cycle.size()>cap) result.emplace_back();
            result.back().insert(result.back().end(),cycle.begin(),cycle.end());
        }
        for (auto& g:result) std::sort(g.begin(),g.end());
        return result;
    }
};

struct End {
    u64 parent,first,second;
    u32 rest,part_a,part_b;
    End(u64 key,u64 tail,const Plan& plan,const Packed& p):
        parent(key),first(key>>1),second(0),rest(tail),part_a(0),part_b(0) {
        // The unfinished parent may cover one or both of its children.
        assert(tail==rest);
        const u32 z=first&(plan.width-1);
        u32 c=(first>>plan.d)&~1u;
        auto length=[&](u32 which) {
            u32 t=0;
            for (Byte b:plan.first[which]) {
                auto a=p.get(c|b);
                t+=a.length;
                c=a.next;
            }
            return t;
        };
        const u32 a=length(z);
        second=(u64(c)<<plan.d)|plan.after[z];
        u32 b=(parent&1)?length(plan.after[z]):0;
        assert(rest<a+b);
        part_a=std::min(a,rest);
        part_b=rest-part_a;
    }
};

struct Node {u32 from,bit,child[2]{};};
struct Index {
    std::vector<Node> nodes{{0,0}};
    std::vector<u32> a,b;
    u32 add(u32 pos,const Digits& digits) {
        for (Byte x:digits) {
            if (!nodes[pos].child[x]) {
                nodes[pos].child[x]=nodes.size();
                nodes.push_back({pos,x});
            }
            pos=nodes[pos].child[x];
        }
        return pos;
    }
    Index(const Plan& plan,const std::vector<u32>& group) {
        for (u32 z:group) {
            a.push_back(add(0,plan.first[z]));
            b.push_back(add(a.back(),plan.first[plan.after[z]]));
        }
    }
};

struct Bytes {Byte half[2];};

void calculate(const std::string& file,int depth,u32 cap) {
    std::ifstream input(file,std::ios::binary);
    input.exceptions(std::ios::badbit|std::ios::failbit);
    int n;
    u64 key,tail;
    input>>n>>key>>tail;
    assert(input.get()=='\n' && n>=3 && n<=33 && key<(u64(2)<<n));
    const auto start=input.tellg();
    const int h=n-1;
    assert(depth>=1 && depth<=28 && h-depth>=1 && h-depth<=10);
    Packed p;
    while (p.h<depth) p.grow();
    const Plan plan(h-depth);
    const auto parts=plan.groups(cap);
    const End end(key,tail,plan,p);
    const u32 rows=u32(1)<<(depth-1);
    const u64 half=u64(1)<<h;
    const u32 stripe=std::min(rows,(1u<<21)/plan.width);
    Digits raw(stripe*plan.width);
    Score upper(n,n),lower(n,h);
    unsigned round=0;
    for (const auto& part:parts) {
        const u32 m=part.size();
        const Index trie(plan,part);
        LargeTable<Bytes> counts(u64(rows)*m);
        std::vector<u32> where(plan.width,~0u);
        for (u32 j=0;j<m;++j) where[part[j]]=j;
        for (u32 z:part) assert(where[plan.after[z]]<m);
        // The two orientations are in separate halves of the file.
        // A byte contains counts for both possible parent seeds.
        input.seekg(start);
        for (int q=0;q<2;++q) for (u32 r=0;r<rows;r+=stripe) {
            input.read(reinterpret_cast<char*>(raw.data()),raw.size());
            for (u32 i=0;i<stripe;++i) {
                auto dst=counts.data()+u64(r+i)*m;
                const auto src=raw.data()+i*plan.width;
                for (u32 j=0;j<m;++j) dst[j].half[q]=src[part[j]];
            }
        }
        assert(input.peek()==EOF);
        input.clear();
        constexpr u32 lanes=16;
        struct State {u32 color[lanes]{},len[lanes]{};};
        std::vector<State> cache(trie.nodes.size());
        const u32 batch=std::min(lanes,rows);
        for (u32 r=0;r<rows;r+=batch) {
            for (u32 i=0;i<batch;++i) cache[0].color[i]=(r+i)<<1;
            for (u32 k=1;k<trie.nodes.size();++k) {
                const auto& parent=cache[trie.nodes[k].from];
                for (u32 i=0;i<batch;++i) {
                    auto a=p.get(parent.color[i]|trie.nodes[k].bit);
                    cache[k].color[i]=a.next;
                    cache[k].len[i]=parent.len[i]+a.length;
                }
            }
            for (u32 j=0;j<m;++j) {
                const auto& a=cache[trie.a[j]];
                const auto& b=cache[trie.b[j]];
                const u32 low=plan.after[part[j]],dest=where[low];
                for (u32 i=0;i<batch;++i) {
                    const u64 x=u64(r+i)*plan.width+part[j];
                    const u64 y=(u64(a.color[i])<<plan.d)|low;
                    const u64 yy=y&(half-1);
                    const auto c=counts[u64(r+i)*m+j].half;
                    const auto f=counts[u64(yy/plan.width)*m+dest].half;
                    const u32 len=a.len[i],both=b.len[i],flip=y>>h;
                    const u64 last=end.parent&(2*half-1);
                    upper.tile(len,c[0]&15,c[1]&15,last==2*x?end.rest:0,end.parent>>n);
                    upper.tile(both,c[0]>>4,c[1]>>4,last==2*x+1?end.rest:0,end.parent>>n);
                    // y is the second child after x. It is also the first
                    // child of either parent seed at its own starting key.
                    u32 amount=0,side=0;
                    if ((end.first&(half-1))==yy) {amount=end.part_a;side=end.first>>h;}
                    if ((end.second&(half-1))==yy) {amount=end.part_b;side=end.second>>h;}
                    lower.tile(both-len,(f[0]&15)+(f[0]>>4)+(c[flip]>>4),
                               (f[1]&15)+(f[1]>>4)+(c[1-flip]>>4),amount,side);
                }
            }
        }
        std::cerr<<"pass "<<++round<<'/'<<parts.size()<<", keys "<<m<<", CPU "
                 <<double(std::clock())/CLOCKS_PER_SEC<<'\n';
    }
    std::cout<<"N,height,sites,full_deficit,full_square,full_distinct,trit_deficit,"
                "trit_square,trit_distinct,signed_square\n";
    upper.print();
    lower.print();
}
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    calculate(argv[1],std::stoi(argv[2]),std::stoul(argv[3]));
}
