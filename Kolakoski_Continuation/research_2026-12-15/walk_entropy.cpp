// Entropy of the greedy address process from its six nonnegative matrices.
// c++ -std=c++17 -O3 walk_entropy.cpp -o walk_entropy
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
using Col=std::array<unsigned,6>;
constexpr Col mass={16,4,12,4,5,7};
constexpr Col weight={10,8,10,3,1,1};
constexpr U scale=U(1)<<52;
constexpr U err=8192;

std::string decimal(Wide x) {
    std::string s;
    do {s+=char('0'+x%10);x/=10;} while(x);
    std::reverse(s.begin(),s.end());
    return s;
}

// Lower approximation to scale*log(num/den), 1 <= num/den <= 2.
// All multiplications in the series are rounded down at scale 2^52.
U series(U num,U den) {
    assert(den<=num && num<=2*den);
    U t=Wide(num-den)*scale/(num+den);
    U square=Wide(t)*t/scale;
    U z=t,sum=0;
    for (int k=1;k<=35;k+=2) {
        sum+=z/k;
        z=Wide(z)*square/scale;
    }
    return 2*sum;
}

U approx(U n) {
    assert(0<n && n<scale);
    const int h=63-__builtin_clzll(n);
    static const U ln2=series(2,1);
    return ln2*h+series(n,U(1)<<h);
}

struct Hist {
    std::vector<U> mixed,known;
    U count=0;
    void put(const Col& v) {
        ++count;
        unsigned sum=0;
        for(unsigned i=0;i<6;i++) {
            const unsigned x=v[i];
            sum+=weight[i]*x;
            if(x>=known.size()) known.resize(2*U(x)+2);
            known[x]+=weight[i];
        }
        if(sum>=mixed.size()) mixed.resize(2*U(sum)+2);
        mixed[sum]++;
    }
    // Prepend one symbol to each possible suffix.
    void visit(int h,const Col& x) {
        if(h==0) {put(x);return;}
        const auto [a,b,c,d,e,f]=x;
        visit(h-1,{a+b,c,b,f,0,c+e});
        visit(h-1,{a+c,b,c+d,e,d,b+f});
        visit(h-1,{a,0,a+c,b,c+d,0});
    }
};

Wide sum_logs(const std::vector<U>& v,U total) {
    U check=0;
    Wide s=0;
    for(U x=1;x<v.size();x++) if(v[x]) {
        const U w=x*v[x];
        check+=w;
        s+=Wide(w)*approx(x);
    }
    assert(check==total);
    return s;
}

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    int n=std::stoi(argv[1]);
    if(n<0||n>22) return 2;
    std::puts("length,strings,mass,mixed_log_lo,known_log_lo,entropy_lo,entropy_hi");
    U all=1,total=336;
    Wide prev_mix=0,prev_know=0;
    U low=0,high=2*scale;
    for(int h=0;h<=n;h++) {
        Hist q;
        q.visit(h,mass);
        assert(all==q.count);
        const Wide mix=sum_logs(q.mixed,total);
        const Wide know=sum_logs(q.known,total);
        if(h) {
            const U L=approx(2);
            assert(2*Wide(L)*total+4*prev_know>=know+Wide(err)*total);
            assert(2*Wide(L)*total+4*prev_mix>=mix);
            U next_lo=(2*Wide(L)*total+4*prev_know-know)/total-err;
            U next_hi=(2*Wide(L)*total+4*prev_mix-mix+total-1)/total+3*err;
            low=std::max(low,next_lo);
            high=std::min(high,next_hi);
            assert(low<=high);
        }
        std::printf("%d,%lu,%lu,%s,%s,%lu,%lu\n",h,all,total,decimal(mix).c_str(),
                    decimal(know).c_str(),low,high);
        std::fflush(stdout);
        std::fprintf(stderr,"length %d CPU %.3f\n",h,double(std::clock())/CLOCKS_PER_SEC);
        prev_mix=mix;
        prev_know=know;
        all*=3;
        total*=4;
    }
}
