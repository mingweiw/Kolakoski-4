// g++ -O3 -march=native -fopenmp -std=c++17 coverage.cpp -o coverage
// OMP_NUM_THREADS=3 ./coverage 20
// The bit 1 denotes digit 2. Phase bit 0 (least significant) acts first.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using I=uint64_t; using U=uint32_t; using D=double;using L=long double;
constexpr int J=20;
I len[J+1]={2};
D q[J+1]={1};
struct Wbits{
 vector<I> w;
 I size;
 explicit Wbits(I N):w(N/64+4,0),size(N){
    auto put=[&](I i,U x){w[i>>6]|=I(x)<<(i&63);if((i&63)>48)w[(i>>6)+1]|=x>>(64-(i&63));};
    U bits[256]={},lens[256]={};
    for(U i=0;i<256;i++)for(int j=0;j<8;j++){
       U a=(i>>j)&1;
       if(!(j&1))bits[i]|=((2u<<a)-1)<<lens[i];
       lens[i]+=a+1;
    }
    put(0,3);I j=1,n=2;
    while(j<64){U x=get(j);if(!(j&1))put(n,(2<<x)-1);n+=x+1;j++;}
    while(n<N){U x=byte(j);put(n,bits[x]);n+=lens[x];j+=8;}
 }
 U get(I i) const{return (w[i>>6]>>(i&63))&1;}
 U byte(I i)const{return (w[i>>6]>>(i&63))&255;}
 U word(I i)const{U r=i&63;I x=w[i>>6]>>r;if(r>32)x|=w[(i>>6)+1]<<(64-r);return U(x);}
 int signed_sum(I s,U width) const {
   U k=width,ones=0;
   while(k){U r=s&63,t=min(64-r,k);I x=w[s>>6]>>r;
     if(t<64)x&=(I(1)<<t)-1;
     ones+=__builtin_popcountll(x);s+=t;k-=t;
   }return int(2*ones)-int(width);
 }
};
struct Stats{
 I blocks=0;L C=0,b=0,ab=0,b2=0,cb=0,cab=0,cb2=0; D lo=1;
 void offer(D c,D bias){blocks++;C+=c;b+=bias;ab+=abs(bias);b2+=bias*bias;cb+=c*bias;cab+=c*abs(bias);cb2+=c*bias*bias;lo=min(lo,c);}
 void add(const Stats& z,I k=1){if(!k)return;blocks+=z.blocks*k;C+=z.C*k;b+=z.b*k;ab+=z.ab*k;b2+=z.b2*k;cb+=z.cb*k;cab+=z.cab*k;cb2+=z.cb2*k;lo=min(lo,z.lo);}
} out[J+1][J+1];
struct Row{U next,l;int diff;D cap;};
vector<Row> table(int h){
 vector<Row> v={{0,1,-1,0},{0,1,1,0}};
 for(int d=1;d<=h;d++){
   vector<Row> u(2*v.size());
   I total=0;
   for(U p=0;p<v.size();p++){
     U a=p&1,j=p>>1,l=0;int diff=0;
     for(U b=0;b<2;b++){
       auto &r=v[2*j+a];j=r.next;l+=r.l;diff+=r.diff;
       u[p*2+b]={2*j+1-a,l,diff,d*sqrt(q[d]/l)};total+=l;
     }
   }assert(total==len[d]);v.swap(u);
 }return v;
}
vector<D> credit[J+1];
int N;
D extra(U count,D cap){return min(1.,max(0.,1.+count-cap));}
void high(int h,const Wbits& w){
 auto v=table(h);vector<U> count(v.size(),0);
 I d=len[h],blocks=len[N]/d;
 auto &t=credit[h];t.resize(blocks);
 Stats cum;
 U p=(1U<<h)-1,offset=0;
 I j=0;
 int n=h;
 for(I b=0;b<blocks;b++){
    memset(count.data(),0,count.size()*sizeof(U));
    I rem=d;U first=0,off=offset;
    int64_t diff=0; D loss=0;
    if(off){
        first=2*p+w.get(j);auto &r=v[first];U k=r.l-off;assert(k<d);
        diff+=w.signed_sum(b*d,k);p=r.next;j++;rem-=k;
    }
    while(true){
       U id=2*p+w.get(j);auto &r=v[id];
       if(r.l>rem){
         offset=U(rem);
         if(off)loss+=(v[first].l-off)*extra(count[first],v[first].cap);
         if(offset){
           diff+=w.signed_sum((b+1)*d-offset,offset);
           U overlap=off&&id==first&&offset>off?offset-off:0;
           loss+=(offset-overlap)*extra(count[id],r.cap);
           if(overlap)loss+=overlap*extra(count[id]+1,r.cap);
         }break;
       }
       U c=count[id]++;
       if(c+1>r.cap)loss+=r.l*extra(c,r.cap);
       diff+=r.diff;rem-=r.l;p=r.next;j++;
    }
    D c=t[b]=1-loss/d;
    cum.offer(c,diff/(3.*d));
    if((b+1)*d==len[n])out[n++][h]=cum;
 }
 assert(n==N+1);
 fprintf(stderr,"height %d finished: %llu blocks, min %.10g\n",h,(unsigned long long)blocks,cum.lo);
}
// Expand depth 3 directly, annotating every leaf with its address and
// the actual full lengths of the three tiles that enclose it.
struct Small{
 Stats st[4];D cs[3][9]={};U p,j,off;
};
Small make_small(U code,U p,U off){
 Small z{};U adr[64][4]{},sz[64][4]{},m=0,j=0;
 auto emit=[&](auto&& self,U digit,int h,U path)->void{
   if(h==0){for(int d=1;d<=3;d++)adr[m][d]=digit*U(len[d]/2)+path%(len[d]/2);m++;return;}
   U b=(p>>(3-h))&1;p^=1<<(3-h);
   U lo=m;
   for(U r=0;r<=digit;r++)
      self(self,b,h-1,path+(digit?1+r:0)*U(len[h-1]/2));
   for(U x=lo;x<m;x++)sz[x][h]=m-lo;
 };
 while(m<54+off){
   assert(j<32);U before=p,lo=m;
   emit(emit,(code>>j)&1,3,0);
   if(m>54+off){z.p=before;z.j=j;z.off=54+off-lo;}
   else {z.p=p;z.j=j+1;z.off=0;}j++;
 }
 for(int d=1;d<=3;d++){
   U a=len[d];
   for(U b=0;b<54/a;b++){
      U ct[54]{};D loss=0;int diff=0;
      for(U i=off+b*a;i<off+(b+1)*a;i++){
         U id=adr[i][d];diff+=id>=a/2?1:-1;
         loss+=extra(ct[id]++,d*sqrt(q[d]/sz[i][d]));
      }
      z.cs[d-1][b]=1-loss/a;z.st[d].offer(1-loss/a,diff/(3.*a));
   }
 }
 return z;
}
vector<Small> small;
vector<U> indices;
void low(const Wbits& w){
 I blocks=len[N]/54;
 indices.resize(blocks);
 unordered_map<I,U> cache;cache.reserve(90000);
 vector<I> freq;
 U p=7,off=0;I j=0;
 int n=3;
 for(I b=0;b<blocks;b++){
    assert(j+32<w.size);
    U code=w.word(j);I key=(I(code)<<6)+(p<<3)+off;
    auto u=cache.emplace(key,small.size());
    if(u.second){small.push_back(make_small(code,p,off));freq.push_back(0);}
    U id=u.first->second;
    auto &a=small[id];indices[b]=id;freq[id]++;j+=a.j;p=a.p;off=a.off;
    if((b+1)*54==len[n]){
       for(U i=0;i<freq.size();i++)for(int h=1;h<=3;h++)out[n][h].add(small[i].st[h],freq[i]);
       n++;
    }
 }
 assert(n==N+1);fprintf(stderr,"low: %zu keys, %zu blocks\n",small.size(),indices.size());
 for(int n=1;n<=2;n++)for(int h=1;h<=n;h++){
   // Re-evaluate these first small blocks directly from the packed word.
   for(I b=0;b<len[n]/len[h];b++)out[n][h].offer(small[0].cs[h-1][b],w.signed_sum(b*len[h],len[h])/(3.*len[h]));
 }
}
// Histogram after first grouping 54-site blocks by low pattern and common tail.
using Hist=unordered_map<D,I>;
void report(FILE* f,int n){
 Hist hist;L harmonic=0,weighted=0;
 for(int h=1;h<=n;h++){
   auto &s=out[n][h];assert(s.blocks==len[n]/len[h]);
   harmonic+=s.C/s.blocks/h;weighted+=s.cb2/s.blocks/h;
 }
 if(n<4){
    for(I b=0;b<len[n]/6;b++){
        D x=0;for(int h=1;h<=n;h++)x+=small[0].cs[h-1][b*6/len[h]]/h;
        hist[x]+=6;
    }
 }else{
    unordered_map<D,U> tailid;
    vector<D> tails;unordered_map<I,I> group;
    vector<D> A={credit[n][0]/n};
    for(int h=n-1;h>=4;h--){
       vector<D> B(len[n]/len[h]);
       for(I b=0;b<B.size();b++)B[b]=credit[h][b]/h+A[b/3];
       A.swap(B);
    }
    for(I b=0;b<A.size();b++){
       auto k=tailid.emplace(A[b],tails.size());
       if(k.second)tails.push_back(A[b]);
       I hi=I(k.first->second)<<32;
       for(U i=0;i<3;i++)group[hi+indices[3*b+i]]++;
    }
    for(auto [key,reps]:group){
       D tail=tails[key>>32];auto& z=small[U(key)];
       for(int b=0;b<9;b++)hist[z.cs[0][b]+z.cs[1][b/3]/2+z.cs[2][0]/3+tail]+=6*reps;
    }
    fprintf(stderr,"prefix %d: %zu tails, %zu groups, %zu histogram values\n",n,tails.size(),group.size(),hist.size());
 }
 vector<pair<D,I>> v(hist.begin(),hist.end());sort(v.begin(),v.end());
 I count=0;L sum=0;for(auto [x,k]:v){count+=k;sum+=L(x)*k;}
 assert(count==len[n]);assert(fabsl(sum/count-harmonic)<1e-11L);
 auto quant=[&](U p){I target=(count*p+99)/100,y=0;for(auto [x,k]:v){y+=k;if(y>=target)return x;}abort();};
 fprintf(f,"%d,%llu",n,(unsigned long long)count);
 for(U p:{0,1,5,10,25,50,75,90,95,99,100})fprintf(f,",%.14g",quant(p));
 fprintf(f,",%.14Lg,%.14Lg\n",harmonic,weighted);fflush(f);
}
int main(int argc,char**argv){
 N=argc>1?atoi(argv[1]):18;if(N<3||N>J)return 2;
 for(int i=1;i<=J;i++){len[i]=3*len[i-1];q[i]=1.5*q[i-1];}
 {
 Wbits w(len[N]+512);
 #pragma omp parallel for schedule(dynamic,1) num_threads(3)
 for(int h=4;h<=N;h++)high(h,w);
 // A driver of depth 3 needs at most (3/4)^3 of the physical length + O(1).
 w.size=len[N]/2+512;w.w.resize(w.size/64+4);w.w.shrink_to_fit();
 low(w);
 }
 FILE* f=fopen("harmonic_sites.csv","w");
 FILE* g=fopen("harmonic_heights.csv","w");assert(f&&g);
 fprintf(f,"N,sites,min,p01,p05,p10,p25,p50,p75,p90,p95,p99,max,mean,sum_mean_C_b2_over_H\n");
 fprintf(g,"N,H,blocks,min_C,mean_C,mean_b,mean_abs_b,mean_b2,mean_C_b,mean_C_abs_b,mean_C_b2\n");
 for(int n=1;n<=N;n++){
   for(int h=1;h<=n;h++){
     auto &r=out[n][h];
     fprintf(g,"%d,%d,%llu,%.14g",n,h,(unsigned long long)r.blocks,r.lo);
     for(auto x:{r.C,r.b,r.ab,r.b2,r.cb,r.cab,r.cb2})fprintf(g,",%.14Lg",x/r.blocks);
     fprintf(g,"\n");
     assert(fabsl(r.b/r.blocks-out[n][n].b)<1e-11L);
   }
   report(f,n);fflush(g);
 }
 fclose(f);fclose(g);
}
