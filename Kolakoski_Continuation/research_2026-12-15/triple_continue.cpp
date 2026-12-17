// All right continuations of a prescribed three-key return.
// gzip -dc data/triple1536_cases.csv.gz | ./triple_continue 3076 fourth.csv >audit.csv
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace kola;

namespace {
constexpr int H=24, Max=8192, Rows=36;
struct Stats {
    u64 cases=0, nodes=0, leaves=0, equal=0, hits[H+1]{};
};
struct Search {
    int limit;
    std::ofstream hits;
    Table table{H}, low{12};
    bool replay;
    int last=0;
    u64 weight=0;
    std::vector<Stats> counts;
    int n[Rows]{};
    unsigned char row[Rows][Max+2]{};
    int id=0;
    u32 start=0;
    u64 found=0;

    Search(int t,const char* name,bool slow):limit(t),hits(name),replay(slow),counts(t+1) {
        assert(hits);
        hits<<"id,span,phase,word\n";
    }

    // Append at the right. Work recursively on the trimmed derivative
    // before committing any change, so failed calls leave no trace.
    int append(int j,unsigned x) {
        assert(j<Rows);
        auto* v=row[j];
        const int a=n[j];
        int k=j;
        if(a && v[a-1]==x) {
            if(a>=2 && v[a-2]==x) return -1;
            k=append(j+1,1);
        } else if(a>=2 && v[a-2]!=v[a-1]) k=append(j+1,0);
        if(k>=0) v[n[j]++]=x;
        return k;
    }

    u64 mass() const {
        int k=0;
        while(k<H && n[k]>1) ++k;
        assert(n[k]<=1);
        return size_at(H-k)/(1+n[k]);
    }
    static constexpr u32 mask=(2u<<12)-1;
    void extend(int site,u32 phase,Stats& s) {
        assert(n[0]==site && site<=limit);
        for(u32 x=0;x<2;++x) {
            int k=append(0,x);
            if(k<0) continue;
            ++s.nodes;
            if(!(site&1) && x==row[0][0]) {
                ++s.equal;
                u32 diff=(phase^start)&(replay?mask:~0u);
                // On the second pass keep just twelve colors. If they
                // all match, replay the entire suffix from its first cut.
                if(replay && !diff) {
                    u32 a=start;
                    for(int i=last;i<site;++i) a=table.lookup(a|row[0][i]).next;
                    assert((a&mask)==phase);
                    diff=a^start;
                }
                const int agree=diff?__builtin_ctz(diff)-1:H;
                assert(agree>=1 && agree<=H);
                ++s.hits[agree];
                if(!diff) {
                    hits<<id<<','<<site<<','<<(start>>1)<<',';
                    for(int j=0;j<=site;++j) hits.put('1'+row[0][j]);
                    hits<<'\n';
                    assert(hits);
                    ++found;
                }
            }
            if(site<limit) extend(site+1,(replay?low:table).lookup(phase|x).next,s);
            else { ++s.leaves; weight+=mass(); }
            for(int j=0;j<=k;++j) --n[j];
        }
    }

    void run() {
        std::string line;
        std::getline(std::cin,line);
        assert(line=="lag,seed,phase,inside,first,mass,word");
        while(std::getline(std::cin,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream in(line);
            std::string word;
            int d,seed,c,f;
            u32 p;
            u64 m;
            in>>d>>seed>>p>>c>>f>>m>>word;
            assert(in && d>=2 && d<limit && !(d&1) && int(word.size())==d+1);
            assert(c==1 && f>0 && f<d && p<(1u<<(H-2)) && m>0 && word[0]=='0'+seed);
            std::fill(n,n+Rows,0);
            start=p<<1;
            u32 a=start;
            ++id;
            for(int i=0;i<=d;++i) {
                u32 x=word[i]-'1';
                assert(x<2 && append(0,x)>=0);
                assert((a==start && x==row[0][0])==(i==0 || i==f || i==d));
                a=table.lookup(a|x).next;
            }
            ++counts[d].cases;
            assert(m==mass());
            last=d;
            weight=0;
            extend(d+1,replay?(a&mask):a,counts[d]);
            assert(weight==m);
            if(id%2048==0) {
                hits.flush();
                std::fprintf(stderr,"%d cases, %llu extensions, CPU %.3f\n",id,
                    static_cast<unsigned long long>(found),double(std::clock())/CLOCKS_PER_SEC);
            }
        }
        assert(std::cin.eof() && id && hits.flush());
        std::cout<<"lag,cases,nodes,leaves,equal";
        for(int j=1;j<=H;++j) std::cout<<",agree"<<j;
        std::cout<<'\n';
        for(int i=2;i<limit;i+=2) if(counts[i].cases) {
            const auto& s=counts[i];
            assert(s.leaves>=s.cases);
            std::cout<<i<<','<<s.cases<<','<<s.nodes<<','<<s.leaves<<','<<s.equal;
            for(int j=1;j<=H;++j) std::cout<<','<<s.hits[j];
            std::cout<<'\n';
        }
        assert(std::cout.flush());
    }
};
}

int main(int argc,char** argv) {
    const bool replay=argc==4 && std::string(argv[3])=="--replay";
    if(argc!=3 && !replay) return 2;
    int t=std::stoi(argv[1]);
    if(t<2 || t>Max || (t&1)) return 2;
    Search(t,argv[2],replay).run();
}
