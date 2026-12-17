// Exact test of full credit. g++ -O3 -std=c++17 integer_caps.cpp -o integer_caps
// ./integer_caps 24 14 24  (prefix depth, start height, end height)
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
int main(int argc,char**argv){
    int N=argc>1?atoi(argv[1]):20, a=argc>2?atoi(argv[2]):14, b=argc>3?atoi(argv[3]):N;
    assert(a>=3 && b>=a && N>=b && N<=24);
    vector<Tile> v(1,Tile{{0,0},{1,1}});
    Word W;
    printf("N,h,blocks,violating_blocks,max_m_squared_L,cap_rhs_div_2h,first_max_block,phase,digit,m,L\n");
    for(int h=1;h<=b;++h){
        v=next_table(v); if(h<a)continue;
        L D=2*pow3(h),nb=pow3(N-h), chk=0;for(auto &r:v)chk+=r.length[0]+r.length[1];assert(chk==D);
        vector<U> cnt(2*v.size(),0);
        L threshold=pow3(h)*h*h, j=0, maxScore=0,bad=0,mxBlock=0; U phase=(1u<<h)-1, off=0, mxKey=0, mxM=0;
        for(L block=0;block<nb;++block){
            fill(cnt.begin(),cnt.end(),0);
            U firstKey=0,firstOff=off; L left=D,local=0;
            auto check=[&](U key,U mult){
                U length=v[key>>1].length[key&1];
                assert(mult>0 && mult<=1000000u);
                L value=L(mult)*mult*length;
                local=max(local,value);
                if(value>maxScore){maxScore=value;mxBlock=block;mxKey=key;mxM=mult;}
            };
            if(off){
                U x=W(j++);firstKey=2*phase+x;
                left-=v[phase].length[x]-off;phase=v[phase].next[x];
            }
            while(true){
                U x=W(j), key=2*phase+x, length=v[phase].length[x];
                if(length>left){
                    off=U(left);
                    if(firstOff)check(firstKey,cnt[firstKey]+1);
                    if(off)check(key,cnt[key]+1+U(firstOff && firstKey==key && off>firstOff));
                    break;
                }
                U m=++cnt[key];check(key,m);left-=length;
                phase=v[phase].next[x];j++;
            }
            // The explicit count guard and length <= 2^24 keep each product below 2^64.
            // Computed products are small. Shift threshold down rather than score up.
            bad+=local>(threshold>>h);
        }
        printf("%d,%d,%lu,%lu,%lu,%lu,%lu,%u,%u,%u,%u\n",N,h,nb,bad,maxScore,threshold>>h,mxBlock,mxKey>>1,1+(mxKey&1),mxM,v[mxKey>>1].length[mxKey&1]);fflush(stdout);
    }
}
