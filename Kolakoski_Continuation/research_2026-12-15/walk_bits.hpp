#pragma once
#include <cassert>
#include <cstdint>

using U=std::uint64_t;
using W=__uint128_t;
// Bound the binary logarithm of a at scale 2^40.
// Iterate squaring with outward rounding at 2^56. At a possible
// ambiguity stop and retain every completion of the known bits.
struct Band {U l,u;};
constexpr U unit=1ULL<<40;
constexpr U base=1ULL<<56;
inline Band binary_log(U a) {
    assert(a>0 && a<base);
    const unsigned n=63-__builtin_clzll(a);
    U z=n*unit;
    U l=a*(base>>n),h=l;
    assert(l>=base && h<2*base);
    for(U bit=unit/2;bit;bit/=2) {
        const W x=W(l)*l,y=W(h)*h;
        if(x>=2*W(base)*base) {
            z+=bit;
            l=x/(2*base);
            h=(y+2*base-1)/(2*base);
        } else if(y<2*W(base)*base) {
            l=x/base;
            h=(y+base-1)/base;
        } else return {z,z+2*bit};
    }
    return {z,z+1};
}
