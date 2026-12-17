// Key histograms on the odd circles. See tree_windows.md.
// tree_incidence J R [serial|fold] measures heights 2R down to zero for w_J.
// The literal input is w_(J-R). No large circle is stored.
#include "tile.hpp"
#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using kola::u32;
using kola::u64;
using Wide=__uint128_t;
using Word=std::vector<unsigned char>;
using Counts=std::vector<u64>;

std::string number(Wide x) {
    std::string result;
    do { result+=char('0'+x%10); x/=10; } while (x);
    std::reverse(result.begin(),result.end());
    return result;
}
Word lift(const Word& w,int copies) {
    Word out;
    out.reserve(copies*w.size()*2);
    unsigned c=0;
    for (int t=0;t<copies;++t) for (auto b:w) {
        out.push_back(c);
        if (b) out.push_back(c);
        c^=1;
    }
    assert(!c);
    return out;
}

// Lookup next, using commutation with the last input bit.
u32 step(const kola::Table& table,u32 p) {
    if (!table.depth) return 0;
    const u32 last=1u<<table.depth;
    return table.entries[p&(last-1)].next^(p&last);
}

// At height h+2 find the phases at the first half of the copies from
// those already known at h. The second half differs by the final pair.
std::vector<u32> starts(const Word& w,int r) {
    constexpr unsigned B=64;
    std::vector<u32> s{0};
    for (int i=0;i<r;++i) {
        const u32 span=2u<<(2*i), hi=3*span, count=1u<<i;
        kola::Table table(2*i+2);
        std::vector<u32> t(2*count);
        u32 p=0;
        for (unsigned lo=0;lo<count;lo+=B) {
            const unsigned n=std::min(B,count-lo);
            u32 v[B];
            std::copy_n(s.begin()+lo,n,v);
            for (auto b:w) for (unsigned a=0;a<n;++a) v[a]=step(table,v[a]|b);
            for (unsigned a=0;a<n;++a) {
                assert((p&(span-1))==s[lo+a]);
                t[lo+a]=p;
                t[lo+a+count]=p^hi;
                p=(p&hi)^v[a];
            }
        }
        assert(p==hi);
        s.swap(t);
    }
    return s;
}

Counts measure(const Word& w,int r,bool serial) {
    const u32 count=1u<<r;
    std::vector<u32> s;
    if (!serial) s=starts(w,r);
    kola::Table table(2*r);
    Counts result(2u<<(2*r));
    if (serial) {
        u32 phase=0;
        for (u32 i=0;i<count;++i) {
            for (auto x:w) {
                ++result[phase|x];
                phase=table.lookup(phase|x).next;
            }
        }
        assert(phase==0);
        return result;
    }
    constexpr unsigned B=64;
    for (u32 i=0;i<count;i+=B) {
        const u32 n=std::min(B,count-i);
        u32 phase[B];
        std::copy_n(s.begin()+i,n,phase);
        for (auto x:w) {
            for (u32 a=0;a<n;++a) {
                const u32 key=phase[a]|x;
                ++result[key];
                phase[a]=step(table,key);
            }
        }
        for (u32 a=0;a<n;++a) assert(phase[a]==s[(i+a+1)%count]);
    }
    return result;
}

void report(int j,int h,const Counts& c,bool paired=false) {
    u64 sum=0,seen=0,raw=0,ex=0;
    u32 mi=0,ma=0;
    Wide sq=0;
    for (u32 k=0;k<c.size();++k) {
        auto z=c[k];
        sum+=z;
        seen+=bool(z);
        if (z<c[mi]) mi=k;
        if (z>c[ma]) ma=k;
        sq+=Wide(z)*z;
        if (k&1) ex+=z;
        else raw+=z;
    }
    const unsigned m=paired?2:1;
    assert(m*c.size()==(size_t(2)<<h));
    std::printf("%d,%d,%zu,%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64
                ",%" PRIu64 ",%u,%" PRIu64 ",%u,%s\n", j,h,m*c.size(),m*sum,m*raw,m*ex,
                m*seen,c[mi],mi,c[ma],ma,number(m*sq).c_str());
    std::fflush(stdout);
}

// Expand the first color into one or two child keys, then forget it.
Counts project(const Counts& c,int h) {
    assert(h>0 && c.size()==(2u<<h));
    kola::Table table(h-1);
    Counts b(c.size()/2);
    for (u32 u=0;u<b.size();++u) {
        b[u]+=c[2*u]+c[2*u+1];
        b[step(table,u)|(u&1)]+=c[2*u+1];
    }
    return b;
}

// The last two colors toggle independently of their initial settings.
// At height h, store just the exits on keys with these two bits cleared.
struct CompactStep {
    const u32 bit, hi;
    std::vector<u32> tab;
    explicit CompactStep(int h):bit(1u<<h),hi(3u<<(h-1)),tab(bit/2) {
        assert(2<=h && h<=28);
        kola::Table low(h-1);
        for (u32 i=0;i<bit/2;++i) {
            auto t=low.entries[i];
            tab[i]=t.next|((t.length&1)<<h);
        }
    }
    u32 next(u32 key) const { return tab[key&(bit/2-1)]^(key&hi); }
    u32 fold(u32 key) const { return key&bit?key^hi:key; }
};

// Measure half the copies. The matching copy differs in exactly the
// last two bits, throughout its traversal. Store the key with bit h clear.
Counts paired_measure(const Word& w,int r) {
    constexpr u32 B=64;
    const int h=2*r;
    auto s=starts(w,r-1);
    const u32 count=1u<<(r-1);
    CompactStep t(h);
    u32 p=0;
    for (u32 i=0;i<count;i+=B) {
        const u32 n=std::min(B,count-i);
        u32 v[B];
        std::copy_n(s.begin()+i,n,v);
        for (auto x:w) for (u32 a=0;a<n;++a) v[a]=t.next(v[a]|x);
        for (u32 a=0;a<n;++a) {
            assert((p&~t.hi)==s[i+a]);
            s[i+a]=p;
            p=(p&t.hi)^v[a];
        }
    }
    assert(p==t.hi);
    s.push_back(p);
    Counts c(t.bit);
    for (u32 i=0;i<count;i+=B) {
        const u32 n=std::min(B,count-i);
        u32 v[B];
        std::copy_n(s.begin()+i,n,v);
        for (auto x:w) for (u32 a=0;a<n;++a) {
            const u32 k=v[a]|x;
            ++c[t.fold(k)];
            v[a]=t.next(k);
        }
        for (u32 a=0;a<n;++a) assert(v[a]==s[i+a+1]);
    }
    return c;
}

Counts paired_project(const Counts& c,int h) {
    assert(h>=3 && c.size()==(1u<<h));
    CompactStep t(h-1);
    Counts b(c.size()/2);
    for (u32 u=0;u<b.size();++u) {
        b[u]+=c[2*u]+c[2*u+1];
        b[t.fold(t.next(u)|(u&1))]+=c[2*u+1];
    }
    return b;
}
}
int main(int argc,char** argv) {
    const std::string mode=argc==4?argv[3]:"";
    const bool fold=mode=="fold";
    if (argc<3 || argc>4 || (argc==4 && mode!="serial" && !fold)) {
        std::fprintf(stderr,"usage: tree_incidence J R [serial|fold]\n");
        return 2;
    }
    const int j=std::stoi(argv[1]), r=std::stoi(argv[2]);
    if (r<0 || r>(fold?14:13) || j<r || j-r>13) {
        std::fprintf(stderr,"require 0 <= R <= 13 (14 in fold mode) and 0 <= J-R <= 13\n");
        return 2;
    }
    Word w{0};
    for (int k=0;k<j-r;++k) w=lift(lift(w,2),1);
    auto c=fold && r?paired_measure(w,r):measure(w,r,mode=="serial");
    std::fprintf(stderr,"j %d r %d visits %zu CPU %.3f\n",
                 j,r,w.size()<<r,double(std::clock())/CLOCKS_PER_SEC);
    std::puts("j,h,keys,cuts,ones,twos,seen,min_count,min_key,max_count,max_key,squares");
    for (int h=2*r;h>=0;--h) {
        if (fold && h>=3) {
            report(j,h,c,true);
            c=paired_project(c,h);
        } else {
            if (fold && h==2) {
                c.resize(8);
                for (u32 k=0;k<4;++k) c[k^6]=c[k];
            }
            report(j,h,c);
            if (h) c=project(c,h);
        }
    }
    std::fprintf(stderr,"j %d complete CPU %.3f\n",j,double(std::clock())/CLOCKS_PER_SEC);
}
