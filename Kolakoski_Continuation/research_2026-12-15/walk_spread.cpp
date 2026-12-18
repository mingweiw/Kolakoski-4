// Extremal endpoint entropies over all ordinary color lists.
// Count sites by adding edge contributions, independently of walk_limits.
#include "walk_bits.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

using I=std::uint32_t;
using Word=std::vector<unsigned char>;
using Path=std::vector<I>;
constexpr U scale=1u<<28;
struct Record {
    U lo=std::numeric_limits<U>::max(),hi=0,cases=0;
    I il=0,ih=0;
};
struct Test {
    int last;
    std::vector<Record> record;
    std::vector<Band> cost;
    explicit Test(int depth):last(depth),record(depth+1) {
        I a=0,b=1;
        for (int i=0;i<depth;++i) {
            I old=a;a=b;b+=old;
        }
        for (I i=1;i<=b;++i) {
            const auto v=binary_log(i);
            assert(W(i)*v.u<(W(1)<<60));
            cost.push_back({i*v.l,i*v.u});
        }
    }
    void visit(int n,I key,const Word& word,const Path& weights) {
        assert(n>=1 && word.size()+1==weights.size());
        Path next(1+weights.size()+std::count(word.begin(),word.end(),2),0);
        size_t j=0;
        for (size_t i=0;i<weights.size();++i) {
            next[j]+=weights[i];
            next[j+1]+=weights[i];
            if (i<word.size()) j+=word[i];
        }
        assert(j+2==next.size());
        U sum=0,low=0,high=0;
        for (I m:next) {
            assert(m && m<=cost.size());
            sum+=m;
            low+=cost[m-1].l; high+=cost[m-1].u;
        }
        assert(sum==(U(1)<<n) && high<(U(1)<<63));
        const U d=(unit/scale)*sum;
        const U l=n*scale-(high+d-1)/d, u=n*scale-low/d;
        auto& r=record[n];
        if (l<r.lo || (l==r.lo && key<r.il)) { r.lo=l;r.il=key; }
        if (u>r.hi || (u==r.hi && key<r.ih)) { r.hi=u;r.ih=key; }
        ++r.cases;
        if (n==last) return;
        for (I bit=0;bit<2;++bit) {
            // Work backwards from the ordinary color at the right edge.
            unsigned char color=1+bit;
            Word gaps(j+1);
            size_t k=j+1;
            for (auto it=word.rbegin();it!=word.rend();++it) {
                color=3-color;
                for (unsigned t=0;t<*it;++t) gaps[--k]=color;
            }
            assert(k==1);
            gaps[0]=3-color;
            visit(n+1,key|(bit<<(n-1)),gaps,next);
        }
    }
    void run() {
        visit(1,0,{},Path{1});
        std::puts("n,inputs,min_lower_x2p28,max_upper_x2p28,first_min,first_max");
        for (int n=1;n<=last;++n) {
            const auto r=record[n];
            assert(r.cases==(U(1)<<(n-1)));
            std::printf("%d,%llu,%llu,%llu,%u,%u\n",n,(unsigned long long)r.cases,
                (unsigned long long)r.lo,(unsigned long long)r.hi,r.il,r.ih);
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    const int n=std::atoi(argv[1]);
    if (n<1 || n>18) return 2;
    Test(n).run();
}
