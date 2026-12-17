// Exhaust degree-eight monic integer polynomials with a root near 3/2
// and every root at most 3/2 + 1/64000 in modulus. Necessary tests only.
// The small surviving list is checked by perron.py with exact disk tests.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#ifdef NDEBUG
#error Keep assertions for exact enumeration.
#endif
namespace {
using wide=__int128;
constexpr int bound[8]={0,12,18,27,40,60,91,136};
constexpr int pow3[9]={1,3,9,27,81,243,729,2187,6561};
constexpr int diag=570;
int a[9]={1}, moment[8]{}, first[8]={diag};
long long visited[8]{}, passed=0;
struct Prediction {
    wide D=1, next=diag;       // consecutive leading minors
    wide coeff[8]{};          // coefficients times D
};
int round_ratio(int x,int y) {
    assert(y>0 && y%2);
    return x<0 ? -((-x+y/2)/y) : (x+y/2)/y;
}
void finish(int k,int total) {
    assert((k-total)%256==0);
    a[8]=(k-total)/256;
    if (!a[8] || std::abs(a[8])>25) return;
    int derivative=0;
    for (int i=0;i<8;++i) derivative+=(8-i)*(1<<i)*pow3[7-i]*a[i];
    if (std::abs(k)*32000>std::abs(derivative)+50) return;
    ++passed;
    std::printf("%d",k);
    for (int i=1;i<=8;++i) std::printf(",%d",a[i]);
    std::putchar('\n');
}
void recurse(int j,int k,int total,const Prediction& prev) {
    ++visited[j];
    int offset=0;
    for (int i=1;i<j;++i) offset-=moment[i]*a[j-i];
    wide pred=0;
    for (int i=1;i<j;++i) pred+=prev.coeff[i]*first[j-i];
    // Newton's formula: moment[j]=offset-j*a[j].
    int bottom=(offset-bound[j])/j-1, top=(offset+bound[j])/j+1;
    for (int v=bottom;v<=top;++v) {
        const int sum=total+(1<<j)*pow3[8-j]*v;
        if ((k-sum)%(2<<j)) continue;
        const int m=offset-j*v;
        if (std::abs(m)>bound[j]) continue;
        first[j]=round_ratio(81*(1<<j)*m,pow3[j])-81;
        if (std::abs(first[j])>=diag) continue;
        const wide delta=prev.D*first[j]-pred;
        if (delta<=-prev.next || delta>=prev.next) continue;
        moment[j]=m;
        a[j]=v;
        assert(std::abs(v)<1000);
        if (j==7) {
            finish(k,sum);
            continue;
        }
        // Border a symmetric Toeplitz matrix using the reversed predictor.
        // No product uses a minor larger than order six.
        Prediction p;
        p.D=prev.next;
        const wide num=p.D*p.D-delta*delta;
        assert(num>0 && num%prev.D==0);
        p.next=num/prev.D;
        p.coeff[j]=delta;
        for (int i=1;i<j;++i) {
            const wide t=p.D*prev.coeff[i]-delta*prev.coeff[j-i];
            assert(t%prev.D==0);
            p.coeff[i]=t/prev.D;
        }
        recurse(j+1,k,sum,p);
    }
}
} // namespace
int main() {
    std::puts("scaled,a1,a2,a3,a4,a5,a6,a7,a8");
    for (int k=-7;k<=7;k+=2) recurse(1,k,pow3[8],Prediction{});
    std::fprintf(stderr,"tested prefixes");
    for (int i=1;i<=7;++i) std::fprintf(stderr," %lld",visited[i]);
    std::fprintf(stderr,", emitted %lld polynomials\n",passed);
}
