// Enumerate every returning phase for each prefix of a fixed driver.
// ./distance_fibres 30 23 witness_word.txt >distance_fibres.csv
// Optional last argument selects just one of W, K, lag16.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>

#ifdef NDEBUG
#error Assertions must be enabled.
#endif
namespace {
using namespace kola;
using Word=std::vector<std::uint8_t>;
constexpr u64 none=~u64(0);

u32 limit(int h) {
    // The verifier certifies every rounded integer with rational bounds.
    return u32(std::exp2(0.40001*h));
}

u64 width(const Word& digits,u32 lag,int h,u64 p,const Table& table) {
    const int top=h-table.depth;
    assert(top>=0 && !(p>>(h-1)));
    Word in,out;
    if (top) {
        in.assign(digits.begin(),digits.begin()+lag);
        for (int j=0;j<top;++j) {
            assert(!(in.size()&1));
            out.clear();
            out.reserve(in.size()*2);
            unsigned color=(p>>j)&1;
            for (const auto digit:in) {
                out.push_back(color);
                if (digit) out.push_back(color);
                color^=1;
            }
            in.swap(out);
        }
    }
    const u32 start=(p>>top)<<1;
    u32 phase=start;
    u64 total=0;
    const auto* data=top?in.data():digits.data();
    const auto n=top?in.size():lag;
    for (u32 i=0;i<n;++i) {
        const auto e=table.lookup(phase|data[i]);
        total+=e.length;
        phase=e.next;
    }
    assert(phase==start);
    return total;
}

struct Event {
    u32 d;
    u64 s,p;
};
struct Witness {
    u64 count=0;
    Event e{0,0,0};
    void propose(u64 c, Event v) {
        if (count<c || (count==c && std::tie(v.d,v.s,v.p)<std::tie(e.d,e.s,e.p)))
            count=c,e=v;
    }
    void write() const {
        std::printf(",%lu,%u,%lu,%lu",count,e.d,e.s,e.p);
    }
};

void report(const std::string& name,int h,const std::vector<std::vector<Event>>& hits) {
    std::map<u32,u64> rows;
    std::map<u64,u64> cols;
    std::map<std::pair<u32,u64>,u64> both;
    std::set<u64> phases;
    u64 mass=0, mixed=0;
    for (u32 i=2;i<=limit(h);i+=2) for (auto e:hits[i/2]) {
        mass+=2;
        rows[e.d]+=2;
        cols[e.s]+=2;
        both[{e.d,e.s}]+=2;
        phases.insert(e.p);
    }
    Witness row,col,cell,different;
    u64 min_s=none,max_s=0, q1=0, q2=0, q12=0;
    for (u32 i=2;i<=limit(h);i+=2) for (auto e:hits[i/2]) {
        const u64 a=rows[e.d], b=cols[e.s], c=both[{e.d,e.s}];
        assert(!(a&1) && !(b&1) && !(c&1) && 0<c && c<=a && c<=b);
        row.propose(a,e);
        col.propose(b,e);
        cell.propose(c,e);
        if (c<b) {
            mixed+=2;
            different.propose(b-c,e);
        }
        q1+=2*a;
        q2+=2*b;
        q12+=2*c;
        min_s=std::min(min_s,e.s);
        max_s=std::max(max_s,e.s);
    }
    std::printf("%s,%d,%u,%lu,%zu,%zu,%zu,%zu,%lu,%lu,%lu,%lu,%lu,%lu",name.c_str(),
        h,limit(h),mass,2*phases.size(),rows.size(),cols.size(),both.size(),
        mixed,mass?min_s:0,max_s,q1,q2,q12);
    for (const auto& a:{row,col,cell,different}) a.write();
    std::putchar('\n');
    std::fflush(stdout);
}

struct Study {
    const std::string name;
    const Word digits;
    const int bound;
    std::vector<std::vector<u64>> lists;
    Study(const std::string& label,Word w):name(label),digits(w),bound(w.size()-1),lists(bound/2+1) {
        for (int d=2;d<=bound;d+=2)
            if (digits[d]==digits[0]) lists[d/2].push_back(0);
    }
    void run(int h,const Table& table) {
        std::vector<std::vector<Event>> hits(limit(h)/2+1);
        #pragma omp parallel for schedule(dynamic,4)
        for (int d=2;d<=bound;d+=2) {
            auto& v=lists[d/2];
            if (v.empty()) continue;
            std::vector<u64> next;
            for (u64 p:v) {
                const u64 s=width(digits,d,h,p,table);
                if (u32(d)<=limit(h)) hits[d/2].push_back({u32(d),s,p});
                if (!(s&1)) {
                    next.push_back(p);
                    next.push_back(p|(u64(1)<<(h-1)));
                }
            }
            v.swap(next);
        }
        report(name,h,hits);
    }
};

} // namespace

int main(int argc,char** argv) {
    if (argc!=4 && argc!=5) {
        std::fprintf(stderr,"usage: distance_fibres height table_depth driver.txt [W|K|lag16]\n");
        return 2;
    }
    const int H=std::stoi(argv[1]),depth=std::stoi(argv[2]);
    assert(H>=1 && H<=36 && depth>=1 && depth<=28);
    const u32 n=limit(H);
    const std::string select=argc==5?argv[4]:"";
    Word w,k,v;
    k.push_back(0);
    Driver driver;
    for (u32 j=0;j<=n;++j) {
        w.push_back(driver[j]);
        if (j<n) k.push_back(driver[j]);
    }
    std::vector<Study> jobs;
    if (select.empty() || select=="W") jobs.emplace_back("W",w);
    if (select.empty() || select=="K") jobs.emplace_back("K",k);
    if (select.empty() || select=="lag16") {
        std::ifstream in(argv[3]);
        std::string text;
        assert((in>>text) && text.size()>n && text.find_first_not_of("12")==std::string::npos);
        for (u32 i=0;i<=n;++i) v.push_back(text[i]-'1');
        jobs.emplace_back("lag16",v);
    }
    assert(!jobs.empty());
    std::printf("driver,h,budget,pairs,lists,lags,distances,cells,cross_lag_pairs,min_site_lag,"
                "max_site_lag,lag_squares,distance_squares,cell_squares");
    for (const char* label:{"lag","distance","cell","cross"})
        std::printf(",max_%s,%s_d,%s_s,%s_p",label,label,label,label);
    std::putchar('\n');
    Table table(0);
    for (int h=1;h<=H;++h) {
        if (table.depth<std::min(depth,h)) table.grow();
        for (auto& exp:jobs) exp.run(h,table);
        std::fprintf(stderr,"height %d CPU %.2fs\n",h,double(std::clock())/CLOCKS_PER_SEC);
    }
}
