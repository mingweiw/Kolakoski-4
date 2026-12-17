// Verify the value at each reported extremizer and band endpoint.
// No block pruning, running quadratic scores or signed-count updates.
// ./orientation_replay orientation.csv 20 [--initial]
#include "tile.hpp"
#include <algorithm>
#include <ctime>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>

#ifdef NDEBUG
#error Keep all verification assertions
#endif

namespace {
using namespace kola;
using Big=__uint128_t;
struct Test {u64 n; int h; bool paired; u64 want;};

// The input stores the exact number of whole copies of each oriented
// tile. The final tile has 'tail' used sites and is stored separately.
template<class T>
void moment(const Table& table,const std::vector<T>& all,
            u32 key,u64 tail,const Test& test) {
    const u32 half=u32(1)<<test.h;
    assert(all.size()==2*half && key<2*half);
    assert(tail<table.lookup(key).length);
    Big count=0,cost=0;
    auto add=[&](u64 length,u64 a,u64 b) {
        count+=Big(length)*(a+b);
        const u64 m=test.paired?a+b:(a>b?a-b:b-a);
        cost+=Big(m)*m*length;
    };
    for (u32 x=0;x<half;++x) {
        const u64 a=all[x],b=all[x|half];
        if (!a && !b) continue;
        u32 length=table.lookup(x).length;
        if (x==(key&(half-1))) length-=tail;
        add(length,a,b);
    }
    const u32 k=key&(half-1);
    add(tail,u64(all[k])+(key<half),u64(all[k|half])+(key>=half));
    assert(count==test.n && cost==test.want);
}

void projection(const std::vector<Table>& levels,const std::vector<u32>& top,
                u32 key,u64 tail,const Test& test) {
    int j=int(levels.size())-1;
    if (j==test.h) {
        moment(levels[j],top,key,tail,test);
        return;
    }
    std::vector<u64> all;
    while (j>test.h) {
        u32 width=u32(1)<<j;
        std::vector<u64> lower(width);
        const auto& table=levels[j-1];
        for (u32 a=0;a<width;++a) {
            const u64 first=all.empty()?top[2*a]:all[2*a];
            const u64 second=all.empty()?top[2*a+1]:all[2*a+1];
            lower[a]+=first+second;
            if (second) lower[table.lookup(a).next|(a&1)]+=second;
        }
        u32 a=key>>1;
        const auto part=table.lookup(a);
        if (tail<part.length) key=a;
        else {
            assert(key&1);
            ++lower[a];
            tail-=part.length;
            key=part.next|(a&1);
        }
        all.swap(lower);
        --j;
    }
    moment(levels[j],all,key,tail,test);
}

void replay(int h,std::vector<Test>& tests,bool initial) {
    std::sort(tests.begin(),tests.end(),[](const auto& a,const auto& b){return a.n<b.n;});
    std::vector<Table> levels;
    bool project=false;
    for (const Test& t:tests) if (t.h<h) project=true;
    if (project) {
        levels.emplace_back(0);
        for (int j=1;j<=h;++j) {
            Table tbl=levels.back();
            tbl.grow();
            levels.push_back(std::move(tbl));
        }
    } else levels.emplace_back(h);
    const auto& table=levels.back();
    Driver driver;
    u64 i=0,pos=0;
    u32 key=(u32(2)<<h)-2+driver[0];
    Entry block=table.lookup(key);
    std::vector<u32> top(u32(2)<<h);
    if (initial) {
        // The initial 1 is a whole tile at every height.
        assert(table.lookup(0).length==1);
        pos=top[0]=1;
    }
    for (const Test& t:tests) {
        while (pos+block.length<=t.n) {
            pos+=block.length;
            assert(top[key]<std::numeric_limits<u32>::max());
            ++top[key];
            key=block.next|driver[++i];
            block=table.lookup(key);
        }
        if (project) projection(levels,top,key,t.n-pos,t);
        else moment(table,top,key,t.n-pos,t);
    }
    std::cerr<<"h="<<h<<" targets "<<tests.size()<<" cuts "<<i
             <<" CPU "<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
}
}

int main(int argc,char** argv) {
    const bool initial=argc>1 && std::string(argv[argc-1])=="--initial";
    if (initial) --argc;
    if (argc!=3) return 2;
    std::ifstream file(argv[1]);
    const int cut=std::stoi(argv[2]);
    std::string s;
    if (cut<1 || cut>24 || !std::getline(file,s) ||
        s!="paired,h,N,end,value,maximum_num,maximum_at") return 2;
    std::map<int,std::vector<Test>> batches;
    u64 count=0;
    while (std::getline(file,s)) {
        std::replace(s.begin(),s.end(),',',' ');
        std::istringstream row(s);
        int paired,h,n;
        u64 end,a,b,where;
        if (!(row>>paired>>h>>n>>end>>a>>b>>where)) return 2;
        assert(0<=h && h<=27 && n>=0 && n<=26 && size_at(n)+initial==end && where && where<=end);
        assert(paired==0 || paired==1);
        // Use a smaller table on the early bands to reduce the work of
        // projecting mostly empty counts.
        int top=std::max(h,std::min(n,cut));
        batches[top].push_back({end,h,bool(paired),a});
        batches[top].push_back({where,h,bool(paired),b});
        count+=2;
    }
    assert(file.eof() && count);
    for (auto& entry:batches) replay(entry.first,entry.second,initial);
    std::cout<<count<<" exact values verified\n";
}
