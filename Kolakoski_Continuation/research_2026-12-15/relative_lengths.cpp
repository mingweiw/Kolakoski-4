// Exact lengths of ordinary or shifted h-tiles in the complete N-tile prefix.
// g++ -O3 -std=c++17 relative_lengths.cpp -o relative_lengths
// ./relative_lengths 27 >relative_lengths.csv
// ./relative_lengths 24 --shifted >relative_shifted.csv
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep the count and range checks enabled.
#endif

namespace {
using U=std::uint64_t;
using Key=std::uint32_t;
using Wide=__uint128_t;
struct Step {Key length,leave;};

std::string number(Wide x) {
    std::string s;
    do {s.push_back('0'+x%10); x/=10;} while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

// Generate W, where a set bit denotes 2.
struct Word {
    std::vector<U> bits{3};
    U size=2,run=1;
    Key get(U i) const {
        assert(i<size);
        return (bits[i>>6]>>(i&63))&1;
    }
    Key at(U i) {
        while (size<=i) {
            const Key b=1-(run&1),count=1+get(run);
            for (Key j=0;j<count;j++,size++) {
                if (!(size&63)) bits.push_back(0);
                bits[size>>6]|=U(b)<<(size&63);
            }
            run++;
        }
        return get(i);
    }
};

// Near the top many keys are absent or occur only a few times. Check
// every addition in 64 bits before narrowing. Define KOLA_RELATIVE_WIDE
// to use the original 64-bit storage at all levels.
struct Counts {
    std::vector<std::uint16_t> low;
    std::vector<U> wide;
    Counts(Key size, int drop) {
#ifdef KOLA_RELATIVE_WIDE
        (void)drop;
        wide.resize(size);
#else
        if (drop<=8) low.resize(size);
        else wide.resize(size);
#endif
    }
    U get(Key k) const {
        return low.empty() ? wide[k] : low[k];
    }
    void add(Key k,U c) {
        if (low.empty()) wide[k]+=c;
        else {
            const U value=low[k]+c;
            assert(value<=UINT16_MAX);
            low[k]=static_cast<std::uint16_t>(value);
        }
    }
    void swap(Counts& other) {
        low.swap(other.low);
        wide.swap(other.wide);
    }
};

// Bit zero is the seed, followed by the entering colors through
// height h-1. The last integration needs no color to find its length.
struct Table {
    const bool shifted;
    explicit Table(bool flag):shifted(flag) {}
    std::vector<Step> rows{{1,0},{2,0}};
    void grow() {
        std::vector<Step> next(2*rows.size());
        for (Key a=0;a<rows.size();a++) {
            const Key c=a&1;
            const auto t=rows[a^shifted],u=rows[2*t.leave+c];
            next[2*a]={t.length,2*t.leave+1-c};
            next[2*a+1]={t.length+u.length,2*u.leave+1-c};
        }
        rows.swap(next);
    }

    void measure(int n,U bound,Word& w) const {
        assert(rows.size()==(U(1)<<n));
        Counts counts(static_cast<Key>(rows.size()),0);
        U mass=0,tiles=0;
        // Under the shifted convention all P^k(1)=1 and the entering
        // colors there are 1. In the ordinary case start at 0 with 2.
        bound-=shifted;
        Key state=shifted?0:(Key(1)<<(n-1))-1;
        for (;;) {
            const Key k=2*state+w.at(tiles+shifted);
            const auto t=rows[k];
            if (mass+t.length>bound) break;
            mass+=t.length;
            counts.add(k,1);
            state=t.leave;
            tiles++;
        }
        assert(bound-mass<(U(1)<<n));
        U total=tiles;
        for (int h=n;h>=1;h--) {
            const Key m=Key(1)<<h;
            assert(counts.low.size()+counts.wide.size()==m);
            U amount=0,below=0,sites=0,small=0,big=0,big3=0,big4=0;
            U missing=0,least=~U(0),most=0;
            Key lmin=~Key(0),lmax=0;
            Wide second=0;
            Counts child(h>1?m/2:0,n-h+1);
            for (Key k=0;k<m;k++) {
                const U c=counts.get(k);
                missing+=!c;
                least=std::min(least,c);
                most=std::max(most,c);
                if (!c) continue;
                // Adding n-h initial singleton expansions retains the length.
                // A shifted singleton produces the opposite entering color.
                const Key flips=shifted?((Key(1)<<(n-h))-1)*2:0;
                const Key len=rows[(k<<(n-h))^flips].length;
                lmin=std::min(lmin,len);
                lmax=std::max(lmax,len);
                amount+=c;
                below+=c*(1+(k&1));
                const U s=U(len)*c;
                assert(s<=mass);
                sites+=s;
                second+=Wide(s)*len;
                const Wide t=Wide(len)*total;
                if (2*t<mass) small+=s;
                if (t>2*mass) big+=s;
                if (t>3*mass) big3+=s;
                if (t>4*mass) big4+=s;
                if (h>1) {
                    const Key a=k>>1;
                    child.add(a^shifted,c);
                    if (k&1) {
                        // Outgoing lower colors ignore all higher bits.
                        const Key b=(2*rows[a^shifted].leave+(a&1))&((m>>1)-1);
                        child.add(b,c);
                    }
                }
            }
            assert(amount==total && sites==mass && lmin>0 && lmax<=m);
            assert(Wide(total)*second>=Wide(mass)*mass);
            std::printf("%d,%d,%lu,%lu,%u,%u,%s,%lu,%lu,%lu,%lu,%lu,%lu,%lu\n",
                        n,h,mass,total,lmin,lmax,number(second).c_str(),
                        small,big,big3,big4,missing,least,most);
            counts.swap(child);
            total=below;
        }
        assert(total==mass);
        std::fflush(stdout);
        std::fprintf(stderr,"N=%d driver %lu sites %lu CPU %.3f\n",n,tiles,mass,
                     double(std::clock())/CLOCKS_PER_SEC);
    }
};
}

int main(int argc,char** argv) {
    const bool shifted=argc==3 && std::string(argv[2])=="--shifted";
    if (argc!=2 && !shifted) return 2;
    const int last=std::stoi(argv[1]);
    if (last<2||last>28) return 2;
    std::puts("N,h,sites,tiles,minimum,maximum,sum_squares,under_half,over_two,"
              "over_three,over_four,missing,min_count,max_count");
    Word w;
    Table table(shifted);
    U bound=6;
    for (int n=2;n<=last;n++) {
        table.grow();
        bound*=3;
        table.measure(n,bound,w);
    }
}
