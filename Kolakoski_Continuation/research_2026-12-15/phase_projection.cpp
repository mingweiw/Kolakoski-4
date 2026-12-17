// Correct the signed sum on a tile by a difference at its two boundary cuts.
// ./phase_projection 22 | python3 -B verify_cochains.py --raw -
// The conjugate gradient iterations only propose the potential. The integer
// residuals below certify both sides, with the gap bound in phase_transfer.md.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>

namespace {
using namespace kola;
using i64 = std::int64_t;
using u128 = unsigned __int128;
using Vector = std::vector<double>;
constexpr i64 scale = i64(1) << 40;

std::string decimal(u128 n) {
    std::string result;
    do {
        result.push_back(char('0' + n%10));
        n /= 10;
    } while (n);
    std::reverse(result.begin(),result.end());
    return result;
}

// Work on the odd subspace, with the last entering color fixed to 1.
struct Arc {
    u32 to;
    int sign, delta;
    u32 length;
};

struct Graph {
    int h;
    u32 n;
    std::vector<std::array<Arc,2>> out;
    Graph(int height) : h(height), n(1u << (h-1)), out(n) {
        Table t(h);
        const auto edges = t.entries;
        t.grow();
        for (u32 i=0; i<2*n; ++i) {
            auto e = edges[i];
            int delta = 2*int(t.entries[i].length) - 3*int(e.length);
            int sign = (e.next & (2*n)) ? -1 : 1;
            out[i/2][i%2] = {(e.next/2)%n,sign,delta,e.length};
        }
    }
};

double inner(const Vector& x,const Vector& y) {
    double s=0;
    for (u32 i=0; i<x.size(); ++i) s += x[i]*y[i];
    return s;
}

template<bool weighted>
void solve(const Graph& g) {
    u32 n=g.n;
    Vector b(n),diag(n);
    u32 largest=1;
    for (u32 i=0; i<n; ++i) for (auto e : g.out[i]) {
        double w=weighted ? 1.0/e.length : 1.0;
        if (weighted) largest=std::max(largest,e.length);
        b[i] += w*e.delta;
        b[e.to] -= e.sign*w*e.delta;
        diag[i] += w;
        diag[e.to] += w;
    }
    auto apply = [&](const Vector& x,Vector& y) {
        std::fill(y.begin(),y.end(),0.);
        for (u32 i=0; i<n; ++i) for (auto e : g.out[i]) {
            double v=x[i]-e.sign*x[e.to];
            if (weighted) v /= e.length;
            y[i] += v;
            y[e.to] -= e.sign*v;
        }
    };
    for (auto& x : diag) x = 1.0/x;
    Vector x(n),z(n),d(n),v(n),r=b;
    double target=inner(b,b)*1e-26,old=0.;
    int it=0;
    while (inner(r,r)>target && it<4096) {
        for (u32 i=0; i<n; ++i) z[i]=diag[i]*r[i];
        double next=inner(z,r);
        double beta=it ? next/old : 0.;
        for (u32 i=0; i<n; ++i) d[i]=z[i]+beta*d[i];
        apply(d,v);
        double alpha=next/inner(d,v);
        for (u32 i=0; i<n; ++i) {
            x[i] += alpha*d[i];
            r[i] -= alpha*v[i];
        }
        old=next;
        ++it;
    }
    std::vector<i64> a(n),div(n);
    for (u32 i=0; i<n; ++i) {
        assert(std::abs(x[i])<65536.);
        a[i]=std::llround(x[i]*scale);
    }
    u128 value=0,bound=0,raw=0;
    // At most 2^22 terms, each square strictly below 2^104.
    for (u32 i=0; i<n; ++i) for (auto e : g.out[i]) {
        i64 orig=i64(e.delta)*scale;
        i64 m=orig-a[i]+e.sign*a[e.to];
        assert(std::abs(m)<(i64(1)<<52) && std::abs(orig)<(i64(1)<<52));
        i64 den=weighted ? e.length : 1;
        value += u128(std::abs(m))*std::abs(m)/den;
        raw += u128(std::abs(orig))*std::abs(orig)/den;
        div[i] += m/den;
        div[e.to] -= e.sign*(m/den);
    }
    // Four incidences at each representative allow four units of rounding
    // error when dividing by lengths. Check the actual sums before squaring.
    for (i64 w : div) {
        u128 m=std::abs(w)+(weighted ? 4 : 0);
        assert(m<(u128(1)<<52));
        bound += m*m;
    }
    std::cout<<g.h<<','<<int(weighted)<<','<<largest<<','<<decimal(raw)
             <<','<<decimal(value)<<','<<decimal(bound)<<','<<it<<'\n'<<std::flush;
}
}

int main(int argc,char** argv) {
    assert(argc==2);
    int h=std::stoi(argv[1]);
    assert(1<=h && h<=22);
    std::cout<<"h,weighted,largest,raw,value,residual,iterations\n";
    for (int i=1;i<=h;++i) {
        Graph g(i);
        solve<false>(g);
        solve<true>(g);
    }
}
