// Expectations of parity products under a fair walk through run boundaries.
// c++ -std=c++17 -O3 walk_phases.cpp -o walk_phases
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

using Big=__uint128_t;
using Signed=std::int64_t;
using Pair=std::array<int,2>;

std::string decimal(Big v) {
    std::string t;
    do {t+=char('0'+v%10);v/=10;} while(v);
    std::reverse(t.begin(),t.end());
    return t;
}

// A color d is stored as d-1, earliest color in the low bit.
// The inverse on d bits restricts to the inverse on every shorter prefix.
std::vector<Pair> inverses(int depth) {
    std::vector<Pair> p(1);
    for(int j=1; j<=depth; ++j) {
        std::vector<Pair> q(1<<j);
        for(int i=0;i<(1<<j);++i) {
            int c=1-(i&1);
            int u=p[i>>1][c];
            q[i]={2*u+c,2*p[u][c]+c};
        }
        q.swap(p);
    }
    return p;
}

void census(int mask,int d,const std::vector<Pair>& pred) {
    int h=0;
    for(int j=mask;j>0;j/=2) ++h;
    std::vector<int> v(1<<h);
    for(int j=0;j<(1<<h);j++) v[j]=1-2*(__builtin_popcount(j&mask)&1);
    Big exact=1<<h;
    for(int k=h;k<=d;k++) {
        const int L=1<<k,n=k-h;
        assert(v.size()==std::size_t(L));
        int top=0;
        Big sum=0;
        for(int i=0;i<L/2;i++) {
            assert(v[i+L/2]==-v[i]);
            if(std::abs(v[i])>std::abs(v[top])) top=i;
            sum+=2*Big(Signed(v[i])*v[i]);
        }
        assert(sum==exact);
        assert(std::abs(v[top])<=1<<n);
        std::printf("%d,%d,%d,%d,%d,%d,%d,%s\n",mask,h,n,L,std::abs(v[top]),
                    top,v[top],decimal(sum).c_str());
        if(k==d) break;
        std::vector<int> w(2*L);
        Big loss=0;
        for(int i=0;i<L;i++) {
            for(int b=0;b<2;b++) {
                int j=pred[i][1-b]&(L-1);
                w[2*i+b]=v[i]+v[j];
                Signed a=v[i]-v[j];
                loss+=Big(a*a);
            }
        }
        assert(8*sum>=loss);
        exact=8*sum-loss;
        v.swap(w);
    }
    std::fprintf(stderr,"mask %d depth %d CPU %.3f\n",mask,d,double(std::clock())/CLOCKS_PER_SEC);
}

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    int depth=std::stoi(argv[1]);
    if(depth<3 || depth>27) return 2;
    auto pred=inverses(depth-1);
    std::puts("mask,h,steps,states,maximum,first,signed,sum_squares");
    for(int i=1;i<8;i++) census(i,depth,pred);
}
