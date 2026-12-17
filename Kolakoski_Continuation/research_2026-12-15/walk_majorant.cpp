// Uniform-trit upper bound for log path multiplicity via the next trit.
// c++ -std=c++17 -O3 -Wall -Wextra walk_majorant.cpp -o walk_majorant
#include "walk_bits.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using V=std::array<unsigned,6>;
constexpr unsigned bits=19;
static std::vector<Band> table((1<<bits)+1);

std::string decimal(W n) {
    std::string s;
    do {s+=char('0'+n%10);n/=10;} while(n);
    std::reverse(s.begin(),s.end());
    return s;
}

Band lookup(U a) {
    assert(a>0 && a<table.size());
    Band &b=table[a];
    if(!b.u) b=binary_log(a);
    return b;
}

U down(U a) {
    assert(a);
    const unsigned d=std::max<int>(0,64-__builtin_clzll(a)-int(bits));
    return lookup(a>>d).l+unit*d;
}

U up(W a) {
    assert(a);
    int n=(a>>64)?(128-__builtin_clzll(U(a>>64))):(64-__builtin_clzll(U(a)));
    const unsigned d=std::max(0,n-int(bits));
    return lookup(U((a+((W(1)<<d)-1))>>d)).u+unit*d;
}

V step(const V &v,int i) {
    const auto [a,b,c,d,e,f]=v;
    if(i==0) return {a+b,c,b,f,0,c+e};
    if(i==1) return {a+c,b,c+d,e,d,b+f};
    return {a,0,a+c,b,c+d,0};
}

struct Layer {
    W fixed=0,moving=0;
    U carry=0,count=0;
};
Layer levels[23];

void visit(int n,int last,const V &x,const V &y,const V &z) {
    const U a=x[0],b=y[0],c=z[0];
    assert(a>0 && b>0 && c>0);
    W num=0;
    U den=1;
    bool fixed=true;
    for(int i=0;i<6;i++) {
        if(b*x[i]!=a*y[i] || c*x[i]!=a*z[i]) fixed=false;
        U d=U(x[i])+y[i]+z[i];
        W t=W(x[i])*b*c+W(y[i])*a*c+W(z[i])*a*b;
        if(t*den>num*d) {num=t;den=d;}
    }
    const U l=2*(down(a)+down(b)+down(c))+3*down(den);
    const U h=3*up(num);
    const U gain=l>h?l-h:0;
    auto &v=levels[n];
    if(fixed) {
        v.fixed+=gain;
        v.carry++;
        return;
    }
    v.moving+=gain;
    v.count++;
    if(n<last) for(int i=0;i<3;i++)
        visit(n+1,last,step(x,i),step(y,i),step(z,i));
}

int main(int argc,char **argv) {
    if(argc!=2) return 2;
    const int n=std::stoi(argv[1]);
    if(n<1||n>20) return 2;
    const V p={16,4,12,4,5,7};
    visit(0,n,step(p,0),step(p,1),step(p,2));
    U width=1,fixed=0;
    const U cap=2*unit-binary_log(3).l;
    U best=cap;
    W carry=0;
    std::puts("length,strings,live,settled,gain,cap_bits,upper_bits");
    for(int i=0;i<=n;i++) {
        auto &s=levels[i];
        carry+=s.fixed;
        fixed+=s.carry;
        assert(fixed+s.count==width);
        W score=carry+s.moving;
        U step_cap=cap-U(score/(3*width));
        best=std::min(best,step_cap);
        std::printf("%d,%lu,%lu,%lu,%s,%lu,%lu\n",i,width,s.count,fixed,
                    decimal(score).c_str(),step_cap,best);
        carry*=3;fixed*=3;width*=3;
    }
    std::fprintf(stderr,"length %d CPU %.3f\n",n,double(std::clock())/CLOCKS_PER_SEC);
}
