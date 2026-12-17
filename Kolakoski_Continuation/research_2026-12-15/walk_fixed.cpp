// Resets in the greedy ancestry under arbitrary prescribed run colors.
// c++ -O3 -std=c++17 walk_fixed.cpp -o walk_fixed
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

// For each position keep the most recent four trits, nearest in the
// low place. A hit anywhere among all trits stays with every descendant.
struct Site {
    int digit, recent, hit, paths;
};
using Row=std::vector<Site>;

struct Counts {
    int minimum=1<<30, maximum=0, first=0, positive=0;
    long long cases=0, total=0;
    void put(int hits,int key) {
        ++cases;
        total+=hits;
        if(minimum>hits) {minimum=hits; first=key;}
        maximum=std::max(maximum,hits);
        positive+=int(hits>0);
    }
};
constexpr int last=18;
std::array<Counts,last+1> robust,direct;

void visit(int h,int n,int key,const Row &row,int width) {
    assert(width>0 && width+2<=int(row.size()));
    int mass=0,single=0,triple=0;
    for(int i=0;i<width;i++) {
        assert(row[i].paths>0);
        mass+=row[i].paths;
        if(row[i].hit) {
            single+=row[i].paths;
            if(row[i+1].hit && row[i+2].hit) triple+=row[i].paths;
        }
    }
    assert(mass==(1<<h));
    robust[h].put(triple,key);
    direct[h].put(single,key);
    if(h==n) return;

    Row next;
    next.reserve(2*row.size());
    int new_width=0;
    for(int i=0;i<int(row.size());i++) {
        if(i+1==width) new_width=int(next.size())+2;
        const int d=row[i].digit,c=1+(i&1);
        for(int k=0;k<d;k++) {
            const int t=d-1+k;
            const int recent=t+3*(row[i].recent%27);
            const int reset=h>=3 && recent==2*3+2*27;
            next.push_back({k?c:3-c,recent,row[i].hit||reset,0});
        }
    }
    // Both sides are legal from each parent, even if its second
    // destination belongs to the shifted tile of the next parent.
    int j=0;
    for(int i=0;i<width;i++) {
        next[j].paths+=row[i].paths;
        next[j+1].paths+=row[i].paths;
        j+=row[i].digit;
    }
    visit(h+1,n,2*key,next,new_width);
    for(auto &x:next) x.digit=3-x.digit;
    visit(h+1,n,2*key+1,next,new_width);
}

int main(int argc,char **argv) {
    if(argc!=2) return 2;
    int n=std::stoi(argv[1]);
    if(n<0 || n>last) return 2;
    for(int seed=1;seed<7;seed++) {
        Row top;
        for(int j=0;j<3;j++)
            top.push_back({1+((seed>>j)&1),0,0,int(j==0)});
        visit(0,n,seed,top,1);
    }
    std::puts("steps,cases,positive,min_paths,first_key,max_paths,total_paths,"
              "direct_positive,direct_min,direct_total");
    for(int i=0;i<=n;i++) {
        const auto &a=robust[i],&b=direct[i];
        assert(a.cases==(6LL<<i) && a.cases==b.cases && a.maximum<=(1<<i));
        if(i==14) assert(a.minimum==5 && a.first==27846 && a.maximum==2060);
        std::printf("%d,%lld,%d,%d,%d,%d,%lld,%d,%d,%lld\n",i,a.cases,
                    a.positive,a.minimum,a.first,a.maximum,a.total,
                    b.positive,b.minimum,b.total);
    }
}
