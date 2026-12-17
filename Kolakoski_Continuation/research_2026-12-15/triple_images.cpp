// Verify the two intervals of every saved triple by integrating the actual
// digits. No phase transition table is used. The byte packing does not omit
// any output letter. The final test uses the parity of the next total length.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using U=std::uint64_t;
using Byte=unsigned char;
struct Code {unsigned word,length;};
Code table[2][256];
void prepare() {
    for(unsigned c=0;c<=1;++c)for(unsigned i=0;i<256;++i) {
        unsigned x=0,n=0;
        for(unsigned j=0;j<8;j++) {
            for(unsigned k=0;k<=((i>>j)&1);k++) x|=(c^(j&1))<<n++;
        }
        table[c][i]={x,n};
    }
}
struct Length {
    U n,m,next;
};
struct Row {
    U n=0;
    std::vector<Byte> words;
    Row()=default;
    explicit Row(const std::string& v):n(v.size()),words((n+7)/8) {
        for(U j=0;j<n;++j) {
            assert(v[j]=='1' || v[j]=='2');
            words[j/8]|=(v[j]-'1')<<(j%8);
        }
    }
    Row integrate(unsigned c) const {
        assert(!(n&1) && n && words.size()==(n+7)/8);
        Row dst;
        dst.words.resize(2*words.size());
        U k=0;
        unsigned x=0,b=0;
        for(Byte digit:words) {
            Code r=table[c][digit];
            x|=r.word<<b;
            b+=r.length;
            dst.words[k++]=Byte(x);
            b-=8;
            x>>=8;
            if(b>=8) {
                dst.words[k++]=Byte(x);
                b-=8;
                x>>=8;
            }
        }
        if(b) dst.words[k]=Byte(x);
        // Each zero pad digit encodes a singleton, so drop one output per pad.
        dst.n=8*k+b-(8*words.size()-n);
        dst.words.resize((dst.n+7)/8);
        if(dst.n%8) dst.words.back()&=(1u<<(dst.n%8))-1;
        return dst;
    }
    Length measure() const {
        // If the next entering color is 1, output twos occupy the odd runs.
        U m=n,twos=n/2;
        for(Byte digit:words) {
            m+=__builtin_popcount(digit);
            twos+=__builtin_popcount(digit&0xaa);
        }
        return {n,m,m+twos};
    }
};
unsigned start_h,top;
U id=0,visits=0;
void trip(const Row& u,const Row& v,unsigned h,U phase) {
    Length a=u.measure(),b=v.measure();
    assert(!(a.n&1) && !(b.n&1) && !(a.m&1) && !(b.m&1));
    ++visits;
    std::cout<<id<<','<<h<<','<<phase<<','<<a.n<<','<<b.n<<','
             <<a.m<<','<<b.m<<','<<a.next<<','<<b.next<<'\n';
    if(h<top && !(a.next&1) && !(b.next&1)) {
        for(unsigned c=0;c<=1;c++) {
            Row p=u.integrate(c),q=v.integrate(c);
            assert(p.n==a.m && q.n==b.m);
            trip(p,q,h+1,phase|(U(c)<<(h-2)));
        }
    }
}
}
int main(int argc,char** argv) {
    if(argc!=3) return 2;
    start_h=std::stoi(argv[1]);top=std::stoi(argv[2]);
    if(start_h<3 || top<start_h || top>42) return 2;
    prepare();
    std::string line;
    assert(std::getline(std::cin,line) && line=="lag,seed,phase,inside,first,mass,word");
    std::cout<<"id,h,phase,a,b,a1,b1,a2,b2\n";
    while(std::getline(std::cin,line)) {
        ++id;
        std::replace(line.begin(),line.end(),',',' ');
        unsigned lag,seed,first,inside;
        U mass,phase;
        std::string word;
        std::istringstream in(line);
        assert(in>>lag>>seed>>phase>>inside>>first>>mass>>word);
        assert(lag+1==word.size() && first>0 && first<lag && inside==1);
        assert(word[0]==char('0'+seed) && word[first]==word[0] && word[lag]==word[0]);
        Row u(word.substr(0,first)),v(word.substr(first,lag-first));
        for(unsigned j=0;j<start_h-2;j++) {
            unsigned c=(phase>>j)&1;
            u=u.integrate(c);
            v=v.integrate(c);
        }
        trip(u,v,start_h,phase);
        if(id%512==0) {
            std::fprintf(stderr,"%llu rows CPU %.3f\n",
                         (unsigned long long)id,double(std::clock())/CLOCKS_PER_SEC);
            std::cout.flush();
        }
    }
    assert(std::cin.eof());
    std::fprintf(stderr,"%llu rows, %llu triples\n",
                 (unsigned long long)id,(unsigned long long)visits);
}
