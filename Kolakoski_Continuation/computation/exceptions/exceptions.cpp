// g++ -std=c++17 -O3 -march=native -fopenmp exceptions.cpp -o exceptions
// ./exceptions
// Independent fractional deficits for the height-14 and height-16 blocks of D24.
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
struct Point{U key,offset;I driver;};
struct Range{I block;Point first,last;U key,multi,L,r0,r1;R deficit;string indices;};
vector<Range> scan(int h,const Word& w){
   auto t=literal(h);
   const I D=2*integer3(h),nb=integer3(24-h),threshold=h*h*integer3(h)/(1u<<h);
   vector<U> counts(t.size()),watch;vector<Range> result;
   U phase=(1u<<h)-1;
   I j=0,pos=0,maxscore=0,bad=0;
   for(I i=0;i<nb;i++){
      fill(counts.begin(),counts.end(),0);watch.clear();
      I end=(i+1)*D;
      Point first{2*phase+w[j],U(i*D-pos),j},last{};
      while(true){
        U key=2*phase+w[j],L=t[key].length;
        I m=++counts[key];
        // Count all intersecting copies first. Any type with a possible
        // violation enters the candidate list exactly once.
        if(m*m*L>threshold && (m-1)*(m-1)*L<=threshold)watch.push_back(key);
        if(pos+L>=end){
          last={key,U(end-pos),j};
          if(pos+L==end){phase=t[key].next;j++;pos=end;}
          break;
        }
        pos+=L;phase=t[key].next;j++;
      }
      if(watch.empty())continue;
      auto before=result.size();
      for(U key:watch){
         U L=t[key].length;
         auto occ=[&](U r){
            return counts[key]-U(key==first.key && r<first.offset)
                              -U(key==last.key && r>=last.offset);
         };
         string copies;
         U p=first.key>>1;
         for(I k=first.driver;k<=last.driver;k++){
           U id=2*p+w[k];if(id==key){if(!copies.empty())copies+=' ';copies+=to_string(k);}
           p=t[id].next;
         }
         for(U r0=0,r1;r0<L;r0=r1){
           U m=occ(r0);r1=r0+1;
           while(r1<L && occ(r1)==m)r1++;
           I score=I(m)*m*L;maxscore=max(maxscore,score);
           if(score<=threshold)continue;
           R cap=h*sqrtl(R(integer3(h))/((1u<<h)*I(L)));
           R deficit=(r1-r0)*(m-cap)/D;assert(deficit>0);
           result.push_back({i,first,last,key,m,L,r0,r1,deficit,copies});
         }
      }
      bad+=result.size()!=before;
   }
   fprintf(stderr,"h=%d blocks=%llu bad=%llu max offending m^2 L=%llu driver_end=%llu\n",h,(unsigned long long)nb,(unsigned long long)bad,(unsigned long long)maxscore,(unsigned long long)j);
   return result;
}
int main(){
  Word w(2050000000ULL);
  vector<Range> rows[2];
  #pragma omp parallel for num_threads(2)
  for(int i=0;i<2;i++)rows[i]=scan(14+2*i,w);
  FILE *f=fopen("exceptions.csv","w");assert(f);
  fprintf(f,"H,block,start,stop,first_driver,first_phase,first_digit,first_offset,last_driver,last_phase,last_digit,last_stop_offset,phase,digit,L,offset_begin,offset_end,m,address_count,site_incidence,m_squared_L,cap_threshold_floor,block_deficit_term,harmonic_loss_term,copy_drivers\n");
  vector<R> loss(integer3(10));R mean=0;
  for(int z=0;z<2;z++){
    int h=14+2*z;I D=2*integer3(h),scale=integer3(h-14);
    for(const auto &r:rows[z]){
      auto a=r.first,b=r.last;
      for(I i:{I(h),r.block,r.block*D,(r.block+1)*D,a.driver,I(a.key>>1),I(1+(a.key&1)),I(a.offset),b.driver,I(b.key>>1),I(1+(b.key&1)),I(b.offset),I(r.key>>1),I(1+(r.key&1)),I(r.L),I(r.r0),I(r.r1),I(r.multi),I(r.r1-r.r0),I(r.multi)*(r.r1-r.r0),I(r.multi)*r.multi*r.L,I(h*h)*integer3(h)/(1u<<h)})
         fprintf(f,"%llu,",(unsigned long long)i);
      fprintf(f,"%.18Lg,%.18Lg,%s\n",r.deficit,r.deficit/h,r.indices.c_str());
      for(I b=r.block*scale;b<(r.block+1)*scale;b++)loss[b]+=r.deficit/h;
    }
  }
  fclose(f);R worst=0,base=0;I index=0,affected=0;
  for(int h=14;h<=24;h++)base+=1.L/h;
  for(I i=0;i<loss.size();i++){
    if(loss[i]>worst){worst=loss[i];index=i;}
    affected+=loss[i]>0;mean+=loss[i]/loss.size();
  }
  // The only other input to the 14..24 result is the zero-deficit
  // certification at the other nine heights in exact24.csv.
  printf("first worst D14 block %llu, affected D14 blocks %llu of %zu\n",(unsigned long long)index,(unsigned long long)affected,loss.size());
  printf("uncapped harmonic sum %.18Lg\nworst loss %.18Lg\nmean loss %.18Lg\nminimum harmonic sum %.18Lg\n",base,worst,mean,base-worst);
}
