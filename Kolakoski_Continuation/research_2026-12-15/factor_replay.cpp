// Replay all record words by direct multi-pattern matching on the digits.
// ./factor_replay factor_scores.csv >factor_starts.csv
// Input fields are the ones printed by factor_scores.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions on
#endif
namespace {
using u64=std::uint64_t;
using i64=std::int64_t;

std::string word(bool K,int h,u64 c,int t,unsigned shift) {
    std::string s;
    if (t) s.push_back(t==1?'1':'2');
    for (int j=0;j<h;j++) {
        std::string u;
        int x=2-((c>>j)&1);
        if (t!=3) u.push_back('0'+(3-x));
        for (char a:s) {
            u.append(a-'0',char('0'+x));
            x=3-x;
        }
        u.push_back(char('0'+x));
        s.swap(u);
    }
    if (K&&t==3) s.insert(s.begin(),'1');
    assert(shift<s.size());
    return s.substr(shift);
}

struct Query {
    std::string origin,metric;
    int height,seed;
    u64 n,code,d;
    unsigned shift;
    i64 value;
    u64 length=0,count=0,first=0,last=0,sum=0;
    i64 alternate=0;
    std::vector<u64> starts;
    u64 stop() const {return n+length-1+(origin=="W");}
    void visit(u64 pos) {
        if (pos>=stop()) return;
        u64 j=pos+1-length;
        if (origin=="W") {
            if (!j) return;
            --j;
        }
        assert(j<n);
        if (!count) first=j;
        if (count<32) starts.push_back(j);
        last=j;
        ++count; sum+=j; alternate+=1-2*int(j&1);
    }
    void write() const {
        assert(value==(metric=="parity"?alternate:i64(count)));
        std::cout<<origin<<','<<metric<<','<<n<<','<<height<<','<<code<<','
            <<seed<<','<<shift<<','<<d<<','<<value<<','<<length<<','<<count<<','
            <<alternate<<','<<first<<','<<last<<','<<sum<<',';
        if (!count||count>32) std::cout<<'-';
        else for (size_t i=0;i<starts.size();i++) std::cout<<(i?" ":"")<<starts[i];
        std::cout<<'\n';
    }
};

struct Node {
    int next[2]={0,0};
    int fail=0,out=0;
    u64 stop=0;
    std::vector<int> ids;
};

struct Matcher {
    std::vector<Node> v{1};
    std::vector<Query> q;
    u64 last=0;
    int state=0;
    void load(const char* file) {
        std::ifstream f(file);
        std::string line;
        std::map<std::string,u64> at;
        assert(std::getline(f,line)&&line=="word,score,k,n,h,code,seed,shift,d,value");
        while (std::getline(f,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream parse(line);
            Query r;
            int k;
            assert(parse>>r.origin>>r.metric>>k>>r.n>>r.height>>r.code
                   >>r.seed>>r.shift>>r.d>>r.value);
            assert((r.origin=="K"||r.origin=="W")&&k>=0&&k<=36&&r.n<=(u64(1)<<k));
            auto& before=at[r.origin+r.metric];
            if (r.n==before) continue;
            assert(r.n>before);before=r.n;
            auto s=word(r.origin=="K",r.height,r.code,r.seed,r.shift);
            r.length=s.size();
            last=std::max(last,r.stop());
            int a=0;
            for (char x:s) {
                int k=x-'1';
                if (!v[a].next[k]) {
                    v[a].next[k]=int(v.size());
                    v.emplace_back();
                }
                a=v[a].next[k];
            }
            v[a].ids.push_back(int(q.size()));
            v[a].stop=std::max(v[a].stop,r.stop());
            q.push_back(r);
        }
        assert(f.eof());
        std::queue<int> todo;
        for (int a:v[0].next) if (a) todo.push(a);
        while (!todo.empty()) {
            int a=todo.front();todo.pop();
            int f=v[a].fail;
            v[a].out=v[f].ids.empty()?v[f].out:f;
            v[a].stop=std::max(v[a].stop,v[f].stop);
            for (int j=0;j<2;j++) {
                const int x=v[a].next[j],y=v[f].next[j];
                if (!x) v[a].next[j]=y;
                else {
                    v[x].fail=y;
                    todo.push(x);
                }
            }
        }
    }
    void consume(u64 j,int c) {
        state=v[state].next[c];
        for (int x=state;j<v[x].stop;x=v[x].out)
            for (int id:v[x].ids) q[id].visit(j);
    }
    void run() {
        // Position zero belongs to K alone. Generate its tail W by runs.
        consume(0,0);
        const u64 keep=3*last/4+4;
        std::vector<u64> tape((keep+63)/64);
        for (u64 i=0,j=0;j+1<last;i++) {
            assert(i<keep&&(!i||i<j));
            const int len=i?1+((tape[i>>6]>>(i&63))&1):2;
            const int c=1-(i&1);
            for (int a=0;a<len;a++,j++) {
                if (j<keep&&c) tape[j>>6]|=u64(1)<<(j&63);
                consume(j+1,c);
            }
            if (!(i%u64(1<<27)))
                std::cerr<<"sites "<<j<<" CPU "<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
        }
        std::cout<<"word,score,n,h,code,seed,shift,d,value,length,visits,signed,first,last,sum_mod64,starts\n";
        for (const auto& r:q) r.write();
        std::cerr<<q.size()<<" patterns tested to "<<last<<" sites\n";
    }
};
}
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    Matcher m;m.load(argv[1]);m.run();
}
