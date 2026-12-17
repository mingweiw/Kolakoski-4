// g++ -std=c++17 -O3 -march=native -fopenmp halfdepth.cpp -o halfdepth
// ./halfdepth 24
#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <string>
using namespace std;
using U=uint32_t;using I=uint64_t;using R=long double;
I integer3(int n){I x=1;while(n--)x*=3;return x;}
struct Word{
  // Store driver symbols using one bit each, 1 for digit 2.
  vector<I> bits;
  I count;
  explicit Word(I n):bits(n/64+8),count(n){
     auto put=[&](I i,U x){
       bits[i/64]|=I(x)<<(i%64);
       if(i%64>48)bits[i/64+1]|=x>>(64-(i%64));
     };
     put(0,3);
     I j=1,k=2;
     while(j<64){
       U a=(*this)[j];if(j%2==0)put(k,(2u<<a)-1);
       k+=1+a;j++;
     }
     U val[256]={},len[256]={};
     for(U b=0;b<256;b++)for(U i=0;i<8;i++){
       U a=(b>>i)&1;
       if(i%2==0)val[b]|=((2u<<a)-1)<<len[b];
       len[b]+=1+a;
     }
     while(k<n){
       assert(j+8<=k);
       U b=(bits[j/64]>>(j%64))&255;
       put(k,val[b]);k+=len[b];j+=8;
     }
  }
  U operator[](I i) const {assert(i<count);return (bits[i/64]>>(i%64))&1;}
};
struct Tile{U length,next;};
// Expand each candidate literally from the seed through all colors.
vector<Tile> literal(int h){
   vector<Tile> t(2u<<h);vector<unsigned char> a(1u<<h),b(1u<<h);
   I total=0;
   for(U key=0;key<t.size();key++){
     U phase=key>>1,n=1,next=0;a[0]=key&1;
     for(int level=0;level<h;level++){
       U m=0,c=(phase>>level)&1;
       for(U r=0;r<n;r++){b[m++]=c;if(a[r])b[m++]=c;c^=1;}
       next|=c<<level;
       n=m;a.swap(b);
     }
     t[key]={n,next};total+=n;
   }
   assert(total==2*integer3(h));return t;
}
using Bins=array<I,128>;
struct Result{
  I sites,blocks,drivers,min_good,max_good,pass,clipped,cut,maximum;
  Bins hist;
};
Result scan(int h,const Word& w){
   Result v{};
   auto t=literal(h);
   const I D=2*integer3(h),nb=integer3(h),cap=integer3(2*h)>>(3*h);
   vector<U> counts(t.size());
   U phase=(1u<<h)-1;
   I j=0,pos=0;
   v.sites=2*integer3(2*h);v.blocks=nb;v.cut=cap;v.min_good=D;
   for(I i=0;i<nb;i++){
      fill(counts.begin(),counts.end(),0);
      I end=(i+1)*D,good=0;
      U first=2*phase+w[j],off=U(i*D-pos),last=first,stop=0;
      while(true){
        U key=2*phase+w[j],L=t[key].length;
        counts[key]++;
        if(pos+L>=end){
          last=key;stop=U(end-pos);
          if(pos+L==end){phase=t[key].next;j++;pos=end;}
          break;
        }
        pos+=L;phase=t[key].next;j++;
      }
      v.clipped+=(off>0 || stop<t[last].length);
      // Classify an offset interval whose multiplicity is m.
      auto add=[&](U m,U width){
         if(!m||!width)return;
         assert(m<v.hist.size());I sites=I(width)*m;
         v.hist[m]+=sites;
         if(m<=cap)good+=sites;
      };
      // Interior types have all their offsets present in every copy.
      U a=counts[first],b=counts[last];counts[first]=counts[last]=0;
      for(U id=0;id<t.size();id++)add(counts[id],t[id].length);
      if(first!=last){
        add(a-1,off);add(a,t[first].length-off);
        add(b,stop);add(b-1,t[last].length-stop);
      }else{
        assert(a>=2);
        U x=min(off,stop),y=max(off,stop);
        add(a-1,x+t[first].length-y);add(stop>off?a:a-2,y-x);
      }
      v.pass+=good;v.min_good=min(v.min_good,good);v.max_good=max(v.max_good,good);
   }
   I sum=0,ok=0;
   for(U m=1;m<v.hist.size();m++)if(v.hist[m]){
     v.maximum=m;sum+=v.hist[m];if(m<=cap)ok+=v.hist[m];
     assert(v.hist[m]%m==0);
   }
   assert(sum==v.sites && ok==v.pass);v.drivers=j;
   fprintf(stderr,"N %d h %d max %llu cap %llu good %llu of %llu\n",2*h,h,(unsigned long long)v.maximum,(unsigned long long)cap,(unsigned long long)v.pass,(unsigned long long)v.sites);
   return v;
}
int main(int argc,char**argv){
  int N=argc>1?atoi(argv[1]):24;assert(N>=2&&N<=24&&N%2==0);
  I reserve=1;for(int i=0;i<N/2;i++)reserve*=6;
  Word w(reserve*21/10+256);
  Result out[13];
  #pragma omp parallel for schedule(dynamic,1) num_threads(3)
  for(int h=N/2;h>=1;h--)out[h]=scan(h,w);
  FILE *f=fopen("counts.csv","w"),*g=fopen("histogram.csv","w");assert(f&&g);
  fprintf(f,"N,h,sites,blocks,block_size,threshold,good_sites,good_fraction,min_good_per_block,max_good_per_block,max_m,blocks_with_clip,complete_driver_count\n");
  fprintf(g,"N,h,m,site_count,block_address_pairs\n");
  for(int h=1;h<=N/2;h++){
    auto &r=out[h];
    for(I x:{I(2*h),I(h),r.sites,r.blocks,2*integer3(h),r.cut,r.pass})fprintf(f,"%llu,",(unsigned long long)x);
    fprintf(f,"%.17Lg",R(r.pass)/r.sites);
    for(I x:{r.min_good,r.max_good,r.maximum,r.clipped,r.drivers})fprintf(f,",%llu",(unsigned long long)x);
    fprintf(f,"\n");
    for(I m=1;m<=r.maximum;m++)fprintf(g,"%d,%d,%llu,%llu,%llu\n",2*h,h,(unsigned long long)m,(unsigned long long)r.hist[m],(unsigned long long)(r.hist[m]/m));
  }
  fclose(f);fclose(g);
}
