// Typical log path count for independent uniform trits.
// c++ -O3 -std=c++17 -Wall -Wextra walk_typical.cpp -o walk_typical
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using U=std::uint64_t;
using Wide=__uint128_t;
using Row=std::array<U,6>;
constexpr U unit=U(1)<<48;
constexpr U err=8192;
constexpr U scale=U(1)<<32;
constexpr Row weight={9,12,24,21,22,29};

std::string decimal(Wide n) {
    std::string s;
    do {s+=char('0'+n%10);n/=10;} while(n);
    std::reverse(s.begin(),s.end());
    return s;
}

// Floor every operation in 2*atanh((a-b)/(a+b)).
U log_ratio(U a,U b) {
    assert(b<=a && a<=2*b);
    U t=Wide(a-b)*unit/(a+b),z=t;
    U square=Wide(t)*t/unit;
    U sum=0;
    for(int i=1;i<=35;i+=2) {
        sum+=z/i;
        z=Wide(z)*square/unit;
    }
    return 2*sum;
}

U log_lower(U a) {
    static std::vector<U> logs(2);
    assert(a && a<(U(1)<<25));
    if(a>=logs.size()) logs.resize(2*a+2);
    if(!logs[a] && a>1) {
        const int h=63-__builtin_clzll(a);
        static const U l2=log_ratio(2,1);
        logs[a]=h*l2+log_ratio(a,U(1)<<h);
    }
    return logs[a];
}

Row step(const Row &v,int i) {
    const auto [a,b,c,d,e,f]=v;
    if(i==0) return {a,a+c,b+f,0,f,d};
    if(i==1) return {a,b+f,a+c,c+e,d,f};
    return {a+c,d,c+e,e,0,0};
}

struct Layer {
    U live=0,settled=0;
    Wide score=0,tail=0;
    Wide fixed=0;
};
Layer layer[24];

void visit(int k,int n,const Row &r,const Row &s) {
    assert(r[0]>0 && r[0]<=s[0]);
    // r=e M_w, s=e M_t M_w. Test the signs for every live word.
    U gain=0;
    for(int i=1;i<6;++i) {
        const U a=r[0]*s[i],b=s[0]*r[i];
        assert(a>=b);
        gain+=weight[i]*(a-b);
    }
    Layer &z=layer[k];
    const U x=log_lower(s[0])-log_lower(r[0]);
    if(!gain) {
        ++z.settled;
        z.fixed+=x;
        return;
    }
    ++z.live;
    z.score+=x;
    const U den=9*r[0]*s[0];
    z.tail+=(Wide(gain)*scale+den-1)/den;
    if(k<n) for(int i=0;i<3;i++)
        visit(k+1,n,step(r,i),step(s,i));
}

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    int n=std::stoi(argv[1]);
    if(n<1 || n>22) return 2;
    std::puts("length,strings,live,settled,score,tail,lower,upper");
    std::fflush(stdout);
    const Row e={1,0,0,0,0,0};
    // t=2 has equal rows from the outset and contributes zero.
    for(int i=0;i<2;i++) {
        visit(0,n,e,step(e,i));
        std::fprintf(stderr,"trit %d CPU %.3f\n",i,double(std::clock())/CLOCKS_PER_SEC);
    }
    U count=3,settled=1;
    Wide fixed=0;
    U lower=0,upper=2*unit;
    for(int j=0;j<=n;j++) {
        const Layer &a=layer[j];
        settled+=a.settled;
        fixed+=a.fixed;
        assert(count==settled+a.live);
        const Wide score=fixed+a.score;
        const Wide total=score+a.tail*(unit/scale);
        if(score>=Wide(err)*count) lower=std::max(lower,U(score/count)-err);
        upper=std::min(upper,U((total+count-1)/count)+err);
        assert(lower<=upper);
        std::printf("%d,%lu,%lu,%lu,%s,%s,%lu,%lu\n",j,count,a.live,settled,
                    decimal(score).c_str(),decimal(a.tail).c_str(),lower,upper);
        std::fflush(stdout);
        count*=3;
        settled*=3;
        fixed*=3;
    }
}
