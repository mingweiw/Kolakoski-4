#include <cstdint>
#include <vector>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
using namespace std;
using U=uint32_t;using L=uint64_t;
struct Tile{U next[2],length[2];};
vector<Tile> next_table(const vector<Tile>& a) {
    vector<Tile>b(2*a.size());
    for (U tail=0;tail<a.size();++tail)for(U c=0;c<2;++c){
        auto &r=b[2*tail+c]; U t=tail, n=0;
        for (U z=0;z<2;++z){
            n+=a[t].length[c];
            t=a[t].next[c];
            r.next[z]=2*t+(1-c); r.length[z]=n;
        }
    }
    return b;
}
struct Word {
    vector<uint8_t> w{1,1}; L j=1;
    U operator()(L i){
        while(i>=w.size()){
            U a=1-(j&1);
            U dbl=w[j++];
            w.push_back(a);
            if(dbl) w.push_back(a);
        }
        return w[i];
    }
};
L pow3(int n){L a=1;while(n--)a*=3;return a;}
#include <cmath>
#include <array>
// g++ -O3 -std=c++17 entropy_counts.cpp -o entropy_counts
// ./entropy_counts 27
int main(int argc, char **argv){
    int limit=argc>1?atoi(argv[1]):24; assert(limit>0 && limit<=28);
    vector<Tile> v(1,Tile{{0,0},{1,1}});
    Word W;
    puts("N,sites,complete_driver,tail,distinct_complete,distinct_full,collision_numerator,Gamma,g,geometric_mean,max_n,histogram");
    for(int h=1;h<=limit;h++){
        v=next_table(v);
        vector<uint8_t> counts(2*v.size(),0);
        L D=2*pow3(h),left=D,j=0;U phase=(1u<<h)-1,tail=0;
        for(;;){
           U x=W(j),key=2*phase+x,len=v[phase].length[x];
           if(len>left){tail=key;break;}
           left-=len;
           assert(counts[key]<254);counts[key]++;
           phase=v[phase].next[x];j++;
        }
        array<L,256> hist{};
        for(U k=0;k<counts.size();++k)hist[counts[k]]+=v[k>>1].length[k&1];
        L old=hist[0];assert(hist[counts[tail]]>=left);
        hist[counts[tail]]-=left; hist[counts[tail]+1]+=left;
        L vars=0,sites=0,coll=0;long double logsum=0; U mx=0;
        for (U n=0;n<hist.size();n++){
            vars+=hist[n]; sites+=hist[n]*n;
            if(n && hist[n]){
                mx=n;logsum+=hist[n]*n*logl(n);
                __uint128_t add=__uint128_t(hist[n])*n*n; assert(add+coll<=UINT64_MAX);
                coll+=L(add);
            }
        }
        assert(sites==D && vars==D);
        printf("%d,%lu,%lu,%lu,%lu,%lu,%lu,%.15Lg,%.15Lg,%.15Lg,%u,",h,D,j,left,D-old,D-hist[0],coll,(long double)coll/D,logsum/D,expl(logsum/D),mx);
        for(U n=0;n<=mx;n++)printf("%s%lu",n?" ":"",hist[n]);
        puts("");fflush(stdout);
    }
}
