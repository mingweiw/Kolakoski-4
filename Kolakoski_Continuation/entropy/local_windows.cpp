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
// Each full type at depth 17 gets enumerated once with its actual frequency.
// g++ -std=c++17 -O3 local_windows.cpp -o local_windows
// ./local_windows 27 17 6 3
#include <limits>
using Counts=vector<U>;
using Table=vector<Tile>;
Table previous_level(const Table &v){
    Table a(v.size()/2);
    for(U p=0;p<a.size();p++)for(U c=0;c<2;c++){
        a[p].length[c]=v[2*p+c].length[0];
        a[p].next[c]=v[2*p+c].next[0]>>1;
    }
    return a;
}
void add(Counts &v,U key,U n){
    assert(v[key]<=UINT32_MAX-n); v[key]+=n;
}
struct Segment {U key,len;};
vector<Segment> step(const vector<Segment>& seg,const Table &child){
    vector<Segment> out;
    for(auto x:seg){
        U left=x.len,p=x.key>>2,c=(x.key>>1)&1;
        for(U j=0;j<= (x.key&1) && left;j++){
            U u=min(left,child[p].length[c]);out.push_back({2*p+c,u});
            left-=u;p=child[p].next[c];
        }
        assert(!left);
    }
    return out;
}
int main(int argc,char**argv){
    int N=argc>1?atoi(argv[1]):27, H=argc>2?atoi(argv[2]):17,
        high=argc>3?atoi(argv[3]):6,low=argc>4?atoi(argv[4]):3;
    assert(1<=low && low<=high && high<=8 && high<H && H<=18 && H<=N && N<=27);
    L D=2*pow3(N);
    Table v(1,Tile{{0,0},{1,1}});
    for(int h=1;h<=N;h++)v=next_table(v);
    Counts counts(2*v.size(),0);
    U tail=0,off=0;
    {
        Word W;L left=D,j=0;U phase=(1u<<N)-1;
        for(;;){
            U x=W(j),key=2*phase+x,len=v[phase].length[x];
            if(len>left){tail=key;off=left;break;}
            left-=len; add(counts,key,1);
            phase=v[phase].next[x];j++;
        }
        fprintf(stderr,"N=%d, complete=%lu, tail=%u\n",N,j,off);
    }
    for(int d=N;d>H;d--){
        Table child=previous_level(v);
        Counts below(v.size(),0);
        for(U key=0;key<counts.size();key++){
            U n=counts[key];if(!n)continue;
            U p=key>>2,c=(key>>1)&1;
            add(below,2*p+c,n);
            if(key&1) add(below,2*child[p].next[c]+c,n);
        }
        if(off){
            auto rem=step({{tail,off}},child);
            off=0;
            for(auto x:rem){
                if(x.len==child[x.key>>1].length[x.key&1])add(below,x.key,1);
                else{assert(!off);tail=x.key;off=x.len;}
            }
        }
        v.swap(child);counts.swap(below);
        L check=off;
        for(U k=0;k<counts.size();k++)check+=L(counts[k])*v[k>>1].length[k&1];
        assert(check==D);
        fprintf(stderr,"depth %d mass %lu\n",d-1,check);
    }
    vector<Table> a(H+1);a[H].swap(v);
    vector<Counts> index(high+1);
    for(int d=H-1;d>=low;d--){
        a[d]=previous_level(a[d+1]);
        if(d<=high){
            U sum=0;
            for(auto &t:a[d])for(U c=0;c<2;c++){index[d].push_back(sum);sum+=t.length[c];}
            assert(sum==2*pow3(d));
        }
    }
    L mass=0;
    vector<L> masks(1u<<(high-low+1),0);
    auto scan=[&](U word,U len,U mult){
        if(!mult||!len)return;
        vector<Segment> s{{word,len}};
        Counts mask(len),z(len),pr(len);
        mass+=L(mult)*len;
        for(int d=H-1;d>=low;d--){
            s=step(s,a[d]); if(d>high)continue;
            U t=0,Dk=2*pow3(d);
            for(auto x:s){
                for(U i=0;i<x.len;i++)z[t++]=index[d][x.key]+i;
            }
            assert(t==len);
            Counts last(Dk,0);
            for(U i=0;i<len;i++){pr[i]=last[z[i]];last[z[i]]=i+1;}
            fill(last.begin(),last.end(),len);
            for(U i=len;i--;){
                if(last[z[i]]-pr[i]>=Dk) mask[i]|=1u<<(d-low);
                last[z[i]]=i;
            }
        }
        for(U m:mask)masks[m]+=mult;
    };
    for(U k=0;k<counts.size();k++)scan(k,a[H][k>>1].length[k&1],counts[k]);
    if(off)scan(tail,off,1);
    assert(mass==D);
    puts("N,tile_depth,min_k,max_k,mask,sites");
    L total=0;
    for(U k=0;k<masks.size();k++){
        printf("%d,%d,%d,%d,%u,%lu\n",N,H,low,high,k,masks[k]);total+=masks[k];
    }
    assert(total==D);
}
