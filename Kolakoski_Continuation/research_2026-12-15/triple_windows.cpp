// Longest guarded inverse over a singleton and over an unequal pair.
// At each step the left interval is kept in reverse order. Its run
// adjacent to the tracked cut has the opposite of the entering color.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
namespace {
using U=std::uint64_t;
using Byte=unsigned char;
struct Code {unsigned word,length;};
Code table[2][256];
void setup() {
    for(unsigned c=0;c<=1;++c)for(unsigned v=0;v<256;v++) {
        unsigned y=0,k=0;
        for(unsigned j=0;j<8;++j) {
            for(unsigned d=0;d<=((v>>j)&1);d++) y|=(c^(j&1))<<k++;
        }
        table[c][v]={y,k};
    }
}

// Count the length of the image including one final guard letter
// at each step. Entries in the packed word are digit minus one.
unsigned side(unsigned bits,unsigned n,unsigned steps,U phase) {
    std::vector<Byte> src(1,bits),dst;
    for(unsigned j=0;j<steps;j++) {
        unsigned c=(phase>>j)&1;
        unsigned pad=8*src.size()-n;
        assert(pad<8);
        dst.resize(2*src.size()+1);
        unsigned q=0,b=0,x=0;
        for(Byte v:src) {
            Code r=table[c][v];
            x|=r.word<<b;
            b+=r.length;
            dst[q++]=Byte(x);
            x>>=8;
            b-=8;
            if(b>=8) {
                dst[q++]=Byte(x);
                x>>=8;
                b-=8;
            }
        }
        dst[q]=Byte(x);
        const unsigned len=8*q+b-pad;
        dst[len/8]&=(1u<<(len%8))-1;
        dst[len/8]|=(c^(n&1))<<(len%8);
        n=len+1;
        dst.resize((n+7)/8);
        src.swap(dst);
    }
    return n;
}
}
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    std::ifstream src(argv[1]);
    setup();
    std::vector<unsigned> seed{0};
    std::string line;
    assert(std::getline(src,line) && line=="lag,seed,phase,inside,first,mass,word");
    while(std::getline(src,line)) {
        auto p=line.find(',');
        assert(p!=std::string::npos && (line[p+1]=='1' || line[p+1]=='2'));
        seed.push_back(line[p+1]-'1');
    }
    assert(src.eof());
    assert(std::getline(std::cin,line) && line=="id,h,phase,inside,first");
    std::cout<<"id,h,phase,left,singleton,pair\n";
    unsigned rows=0;
    while(std::getline(std::cin,line)) {
        ++rows;
        unsigned id,h,n,j;
        U phi;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream r(line);
        assert(r>>id>>h>>phi>>n>>j);
        assert(id>0 && id<seed.size() && 3<=h && h<=38 && !(phi>>(h-2)) && n==1);
        const unsigned a=seed[id];
        for(unsigned c=0;c<2;++c) {
            const U p=phi|(U(c)<<(h-2));
            // The first left guard has color opposite to the entering one.
            unsigned x=side(unsigned(1-(p&1)),1,h-1,~(p>>1));
            unsigned y=side(a,1,h,p);
            unsigned z=side(a|((1-a)<<1),2,h,p);
            assert(z>=y);
            std::cout<<id<<','<<h<<','<<p<<','<<x<<','<<x+y<<','<<x+z<<'\n';
        }
        if(!(rows%1024)) {
            std::cout.flush();
            std::fprintf(stderr,"%u records CPU %.3f\n",rows,
                         double(std::clock())/CLOCKS_PER_SEC);
        }
    }
    assert(std::cin.eof());
}
