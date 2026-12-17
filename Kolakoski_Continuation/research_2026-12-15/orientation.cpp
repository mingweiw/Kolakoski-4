// Every prefix through 2*3^N. Odd scores at heights lo..hi inclusive.
// If ceiling is 1, also scan unsigned trit scores at height hi.
// Optional last parameter is the height for accelerated low levels (0 = direct).
// OMP_NUM_THREADS=1 ./orientation N lo hi ceiling [group] [--initial]
// CSV fields are integers. All ratio comparisons use exact cross products.
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <string>
#include <utility>

#ifdef NDEBUG
#error Assertions are required
#endif

namespace {
using namespace kola;
using i64=std::int64_t;
using Wide=__uint128_t;

u32 root_up(u64 v) {
    u64 r=static_cast<u64>(std::sqrt(double(v)));
    if (r*r<v) ++r;
    assert(r<(u64(1)<<30) && r*r>=v);
    return u32(r);
}

struct Scan {
    int h,last;
    bool paired,initial;
    int n=0;
    u64 end=2, best=0, at=0, pos=0, value=0;
    u64 skipped=0;
    std::vector<int> counts;
    explicit Scan(int h,int last,bool paired,bool initial):
      h(h),last(last),paired(paired),initial(initial),counts(u32(1)<<h,0) {
        if (initial) {
            // The extra 1 has all singleton trits. Its tile is exactly
            // one site long, so it increments a single offset.
            counts[0]=paired?1:-1;
            value=best=at=pos=1;
            ++end;
        }
    }

    void test(u64 x,u64 v) {
        if (!at || Wide(v)*at>Wide(best)*x) { best=v; at=x; }
    }

    // A cut through a single tile adds the same amount to the score for
    // every additional offset. The ratio over a clipped piece is monotone.
    void piece(u64 length,i64 slope) {
        assert(length>0 && length<=(u64(1)<<27));
        while (true) {
            u64 take=std::min(length,end-pos);
            if (!at) test(pos+1,value+slope);
            pos+=take;
            value+=slope*i64(take);
            assert(value<(u64(1)<<56));
            test(pos,value);
            if (pos==end) {
                std::printf("%d,%d,%d,%lu,%lu,%lu,%lu\n",int(paired),h,n,pos,value,best,at);
                std::fflush(stdout);
                ++n;
                end=3*end-2*initial;
                best=at=0;
                if (n>last) break;
            }
            if (take==length) break;
            length-=take;
        }
    }

    template<bool Unsigned>
    void tile(u32 key,u32 length) {
        u32 bit=u32(1)<<h;
        i64 s=Unsigned || (key&bit)? 1:-1;
        int& c=counts[key&(bit-1)];
        // At the start of a whole tile all offsets have the same count
        // up to a deterministic sign, so c^2 <= value < 2^56.
        i64 slope=1+2*s*c;
        c+=s;
        if (pos+length>=end || !at) piece(length,slope);
        else {
            pos+=length;
            value+=slope*i64(length);
            assert(value<(u64(1)<<56));
            test(pos,value);
        }
    }

    template<bool Unsigned>
    void direct() {
        Table tbl(h);
        ByteStream w;
        u32 phase=(u32(2)<<h)-2;
        for (u64 i=0;n<=last;i+=64) {
            u64 bits=w.chunk(i);
            for (int k=0;k<64 && n<=last;++k,bits>>=1) {
                u32 key=phase|(bits&1);
                Entry e=tbl.lookup(key);
                phase=e.next;
                tile<Unsigned>(key,e.length);
            }
        }
    }

    // At a group boundary store c[u] for each unoriented h-key. The
    // Euclidean norm of the full vector indexed by trit lists is exactly
    // sqrt(sum_u L[u]*c[u]^2). A single further site changes this norm
    // by at most one. We use a tighter bound on the prefix displacement
    // from the norms of the two pieces (see grouped below).
    bool skip(u32 len,u64 radius) const {
        if (!at || pos+len>=end) return false;
        unsigned bits=64-__builtin_clzll(value|1);
        u64 root=u64(1)<<((bits+1)/2);
        u64 ceiling=value+radius*(2*root+radius);
        return Wide(ceiling)*at<=Wide(best)*(pos+1);
    }

    void descend(const std::vector<Table>& levels,int g,u32 key) {
        if (g==h) {
            tile<false>(key,levels[h].lookup(key).length);
            return;
        }
        u32 a=key>>1;
        descend(levels,g-1,a);
        if ((key&1) && n<=last)
            descend(levels,g-1,levels[g-1].lookup(a).next|(a&1));
    }

    void grouped(int g) {
        assert(h<=8 && h<g && g<=22 && h+g<=25 && !paired);
        std::vector<Table> levels;
        levels.emplace_back(0);
        for (int k=1;k<=g;++k) {
            Table next=levels.back();
            next.grow();
            levels.push_back(std::move(next));
        }
        u32 d=u32(1)<<h;
        std::vector<int> sums(d*d,0);
        std::vector<u32> weights(d),radius(d);
        for (u32 i=0;i<d;++i) {
            sums[i*d+i]=-1;
            weights[i]=levels[h].lookup(i).length;
            radius[i]=root_up(weights[i]);
        }
        // Only store the half with last bit zero. On the other half
        // the net displacement vector is its negative.
        for (int k=h+1;k<=g;++k) {
            u32 m=1u<<(k-1);
            std::vector<int> next(2*m*d);
            std::vector<u32> bound(2*m);
            for (u32 a=0;a<m;++a) {
                u32 b=levels[k-1].lookup(a).next|(a&1);
                int flip=(b&m)?-1:1;
                u64 norm=0;
                for (u32 i=0;i<d;++i) {
                    i64 v=sums[a*d+i];
                    norm+=u64(v*v)*weights[i];
                    next[2*a*d+i]=v;
                    next[(2*a+1)*d+i]=v+flip*sums[(b&(m-1))*d+i];
                }
                // A prefix is either in A, or A plus a prefix of B.
                // A complement reverses every sign without changing the norm.
                bound[2*a]=radius[a];
                bound[2*a+1]=std::max(radius[a],root_up(norm)+radius[b&(m-1)]);
                assert(bound[2*a+1]<=levels[k].lookup(2*a+1).length);
            }
            sums.swap(next);
            radius.swap(bound);
        }
        ByteStream w;
        u32 mask=(1u<<g)-1,phase=mask*2;
        for (u64 i=0;n<=last;i+=64) {
            u64 bits=w.chunk(i);
            for (int k=0;k<64 && n<=last;++k,bits>>=1) {
                u32 key=phase|(bits&1);
                Entry e=levels[g].lookup(key);
                phase=e.next;
                if (!skip(e.length,radius[key&mask])) {
                    descend(levels,g,key);
                    continue;
                }
                const int* net=sums.data()+(key&mask)*d;
                int flip=(key&~mask)?-1:1;
                u64 fresh=0;
                for (u32 j=0;j<d;++j) {
                    counts[j]+=flip*net[j];
                    i64 c=counts[j];
                    fresh+=u64(c*c)*weights[j];
                }
                // skip() gives an a priori bound below 2^57.
                assert(fresh<(u64(1)<<56));
                value=fresh;
                pos+=e.length;
                ++skipped;
            }
        }
    }
};

void run(int h,int last,bool paired,int group,bool initial) {
    double start=std::clock();
    Scan scan(h,last,paired,initial);
    if (group && !paired && h<=8) scan.grouped(std::min(group,25-h));
    else if (paired) scan.direct<true>();
    else scan.direct<false>();
    std::fprintf(stderr,"height %d paired %d skipped %lu CPU %.3f\n",
                 h,int(paired),scan.skipped,(std::clock()-start)/CLOCKS_PER_SEC);
}
}

int main(int argc,char** argv) {
    const bool initial=argc>1 && std::string(argv[argc-1])=="--initial";
    if (initial) --argc;
    if (argc<5 || argc>6) return 2;
    const int N=std::stoi(argv[1]),lo=std::stoi(argv[2]),hi=std::stoi(argv[3]),
              ceiling=std::stoi(argv[4]),group=argc>5?std::stoi(argv[5]):0;
    if (lo<0 || lo>hi || hi>27 || N<0 || N>26 || (ceiling!=0 && ceiling!=1)
        || (group && (group<9 || group>22))) return 2;
    std::puts("paired,h,N,end,value,maximum_num,maximum_at");
    for (int h=lo;h<=hi;++h) run(h,N,false,group,initial);
    if (ceiling) run(hi,N,true,0,initial);
}
