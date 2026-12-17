// Independent position-by-position calculation using only W, its run
// boundaries, the three forward choices and their completion times.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

namespace {
using U=std::uint32_t;
using V=std::uint64_t;
U D(int j) { U t=2;while(j-->0)t*=3;return t; }

void one(int n) {
    U t=D(n);
    std::vector<unsigned char> w{2,2};
    for(U i=1;w.size()<t+2;i++) {
        auto a=w[i];
        for(int j=0;j<a;j++) w.push_back(2-i%2);
    }
    // f(i) is the first retained run in the ray beginning at i.
    // It equals the number of changes through the cut after i.
    std::vector<U> f(t),s(t+1),end(t),code(t);
    U changes=0;
    for(U i=0;i<t;i++) {
        changes+=w[i]!=w[i+1];
        f[i]=changes;
        s[i+1]=s[i]+w[i];
        assert(f[i]<=i && s[f[i]]<=i+1 && i+1<s[f[i]+1]);
        end[i]=i+1;
    }
    for(int b=0;b<=n;b++) {
        if(b) {
            // Descending order keeps old values available at f[i].
            for(U i=t;i-->0;) {
                U z=w[i]==w[i+1]?0:(w[i]==w[i+2]?1:2);
                code[i]=z+3*code[f[i]];
                U d=end[f[i]];
                end[i]=d>t?t+1:std::min(t+1,s[d-1]+2);
                assert(end[i]>i);
            }
        }
        U cells=D(b),r=t;
        while(r && end[r-1]>t) --r;
        for(U i=0;i<t;i++) {
            assert((i<r)==(end[i]<=t));
            assert(code[i]<cells/2);
        }
        std::vector<U> counts(cells);
        std::vector<U> key(t);
        for(U i=0;i<t;i++) key[i]=2*code[i]+w[i]-1;
        for(int k=0;k<=n;k++) {
            U width=D(k);
            V s=0,q=0;
            for(U j=0;j<t;j+=width) {
                for(U i=j;i<j+width;i++) {
                    V delta=2*counts[key[i]]++ + 1;
                    s+=delta;
                    if(i<r) q+=delta;
                }
                if(width<cells) {
                    for(U i=j;i<j+width;i++) counts[key[i]]=0;
                } else std::fill(counts.begin(),counts.end(),0);
            }
            std::printf("%d,%d,%d,%llu,%llu,%u\n",n,b,k,
                        (unsigned long long)s,(unsigned long long)q,t-r);
        }
    }
    std::fflush(stdout);
    std::fprintf(stderr,"depth %d CPU %.3f\n",n,double(std::clock())/CLOCKS_PER_SEC);
}
}
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    int limit=std::stoi(argv[1]);
    if(limit<0 || limit>16)return 2;
    std::puts("N,height,block,pairs,visible,unfinished");
    for(int i=0;i<=limit;i++) one(i);
    return std::fflush(stdout)?1:0;
}
