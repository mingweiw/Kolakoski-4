// Two choices at a run boundary, with all trajectories from index 1.
// c++ -std=c++17 -O3 cut_walk.cpp -o cut_walk && ./cut_walk 42
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Build with assertions enabled
#endif

using U=std::uint64_t;
using Big=__uint128_t;

std::string decimal(Big v) {
    std::string s;
    do {s+=char('0'+v%10);v/=10;} while(v);
    std::reverse(s.begin(),s.end());
    return s;
}

// Evolve the gaps and the weights in parallel. The gap following i has
// width W_i. It decides if the second image of i coincides with the
// first image of i+1. We use W[1..n] for a support of n positive sites.
struct Word {
    std::vector<unsigned char> digits{2,2};
    U run=1;
    void extend(U last) {
        while (digits.size()<=last) {
            unsigned v=digits[run];
            while (v--) digits.push_back(2-(run&1));
            ++run;
        }
    }
};

// Independently recover the two incoming edges by comparing digits.
// r is the index of the run at y. A first site can come from r, a
// last site from r+1. A singleton has both predecessors in the full row.
static std::vector<U> from_runs(Word& w,const std::vector<U>& f,U end) {
    w.extend(end+1);
    const auto& v=w.digits;
    std::vector<U> result(end+1);
    U r=0;
    for (U y=1;y<=end;y++) {
        if (v[y]!=v[y-1]) result[y]=f.at(++r);
        if (v[y]!=v[y+1] && r+1<f.size()) result[y]+=f[r+1];
        assert(result[y]);
    }
    assert(r+1==f.size() && v[end]!=v[end-1]);
    return result;
}

int main(int argc,char** argv) {
    const bool replay=argc==3 && std::string(argv[2])=="--replay";
    if (argc!=2 && !replay) return 2;
    const int last=std::stoi(argv[1]);
    if(last<0 || last>42) return 2;
    std::puts("steps,sites,paths,twos,peak,first_peak,peak_sites,unique,"
              "above_mean,above_paths,overlap_num,sum_squares,sum_cubes");
    Word w;
    std::vector<U> f{0,1};
    U n=1;
    for(int h=0;h<=last;h++) {
        w.extend(n);
        const U paths=U(1)<<h;
        U total=0,weighted_twos=0,weighted_odd=0,twos=0,peak=0,index=0,count=0;
        U unique=0,above=0,large=0;
        Big overlap=0,squares=0,cubes=0;
        for(U i=1;i<=n;i++) {
            const U x=f[i];
            assert(0<x && x<=paths);
            total+=x;
            if (w.digits[i]==2) {weighted_twos+=x;++twos;}
            if (i&1) weighted_odd+=x;
            if (x>peak) {peak=x;index=i;count=0;}
            if (x==peak) ++count;
            unique+=(x==1);
            if (Big(x)*n>paths) {++above;large+=x;}
            overlap+=std::min<Big>(Big(x)*n,paths);
            squares+=Big(x)*x;
            cubes+=Big(x)*x*x;
        }
        assert(total==paths);
        assert(h==0 || (2*weighted_twos==paths && 2*weighted_odd==paths));
        assert(overlap==Big(above)*paths+Big(n)*(paths-large));
        std::printf("%d,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%s,%s,%s\n",
                    h,n,paths,twos,peak,index,count,unique,above,large,
                    decimal(overlap).c_str(),decimal(squares).c_str(),decimal(cubes).c_str());
        std::fflush(stdout);
        std::fprintf(stderr,"step %d support %lu CPU %.3f\n",h,n,double(std::clock())/CLOCKS_PER_SEC);
        if (h==last) break;
        // n cells extend to S(n) cells. Fill right to left to reuse f.
        U end=n+twos+2-w.digits[n];
        assert(end==n+twos+(w.digits[n]==1));
        std::vector<U> ref;
        if (replay) ref=from_runs(w,f,end);
        f.resize(end+1);
        U j=end;
        f[j--]=f[n];
        for (U i=n;i>1;--i) {
            const U a=f[i-1], b=f[i];
            if (w.digits[i-1]==1) f[j--]=a+b;
            else {f[j--]=b;f[j--]=a;}
            assert(j>=i-1);
        }
        assert(j==1 && f[1]==1);
        if (replay) assert(f==ref);
        n=end;
    }
}
