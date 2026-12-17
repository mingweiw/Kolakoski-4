#pragma once
// Empirical parity lists weighted by driver digit. Each phase is
// projected to every lower height without resampling the prefix.
#include "two_flips.hpp"
#include "coverage.hpp"
#include <fstream>
#include <limits>
#include <map>
#include <type_traits>

namespace kola {
struct Dyadic {
    using Wide=__uint128_t;
    using Byte=std::uint8_t;
    // Optional marginal histograms. No table is allocated unless requested.
    // Pairs are indexed by their combined count for the rational scores.
    struct Marginals {
        struct Cell {
            u64 ones=0,twos=0,phase=0,output=0,remainder=0,length=0,child=0;
            Wide digit=0,repeat=0;
            bool used() const {return ones || twos || phase || output || remainder;}
        };
        std::ofstream out;
        std::vector<Cell> dense;
        std::map<u64,Cell> high;

        void start(const char* path) {
            out.exceptions(std::ios::failbit|std::ios::badbit);
            out.open(path);
            out<<"N,height,count,ones,twos,phase,output,remainder,length,child,digit,repeat\n";
        }
        void reset(u64 mean) {
            // The overflow map is exact at every size, including large means.
            if (out.is_open()) {
                dense.assign(mean<=16384? 16*mean+64:0,Cell{});
                high.clear();
            }
        }
        Cell& get(u64 a) {
            if (a<dense.size()) return dense[a];
            return high[a];
        }
        inline void add(u64 y,u64 c,u64 b,u64 x,u64 l,u64 x0,u64 x1,u64 w) {
            // y = twos at the unadvanced list, c = its total.
            // b = output count at the advanced list, x = twos there.
            ++get(c-y).ones;
            ++get(y).twos;
            Cell& phase=get(c);
            ++phase.phase;
            u64 u=std::max(2*y,c)-std::min(2*y,c);
            phase.digit+=Wide(u)*u;
            Cell& next=get(b);
            ++next.output;
            next.child+=l;
            assert(b>=x);
            ++get(b-x).remainder;
            u64 v=std::max(3*x,b)-std::min(3*x,b);
            next.repeat+=Wide(v)*v;
            get(x0).length+=w;
            get(x1).length+=w;
        }
        void row(int N,int h,u64 k,const Cell& r) {
            if (!r.used()) {
                assert(!r.length && !r.child && !r.digit && !r.repeat);
                return;
            }
            out<<N<<','<<h<<','<<k<<','<<r.ones<<','<<r.twos<<','<<r.phase
                <<','<<r.output<<','<<r.remainder<<','<<r.length<<','<<r.child;
            for (Wide a:{r.digit,r.repeat}) {
                char s[48]; int p=48;
                do { s[--p]=char('0'+a%10); a/=10; } while (a);
                out<<',';
                out.write(s+p,48-p);
            }
            out<<'\n';
        }
        void flush(int N,int h) {
            if (out.is_open()) {
                for (u64 k=0;k<dense.size();++k) row(N,h,k,dense[k]);
                for (const auto& e:high) row(N,h,e.first,e.second);
                out.flush();
            }
        }
    } hist;
    std::ofstream file;
    const int height, power;
    const u64 stop;
    // After the walk, finish() consumes this dictionary, shortening
    // the phase list in place as it projects the counts.
    Dictionary& table;
    LargeTable<Byte> counts;
    u32 end_phase=1;
    u64 mass=0;

    Dyadic(Dictionary& t,const char* path) :
          height(t.depth),power(height+4),stop(path?u64(1)<<power:0),table(t) {
        if (!path) return;
        file.exceptions(std::ios::failbit|std::ios::badbit);
        file.open(path);
        counts.assign(u64(2)<<height,0);
        file<<"N,height,n,total,end_phase,initial_count,exit_count,"
              "raw_square,weighted_square,child_square,loss,minimum,maximum,missed,"
              "joint_square,sites,full_square,full_l1,trit_square,trit_l1,child_site_square\n";
    }

    inline void increment(u32 key) {
        assert(counts[key]<255);
        ++counts[key];
    }
    void integer(Wide x) {
        char text[48];
        int i=48;
        do {
            text[--i]=char('0'+x%10);
            x/=10;
        } while (x);
        file<<',';
        file.write(text+i,48-i);
    }

    // Complementing the last row preserves length. The two penultimate
    // choices give lengths adding up to three times the shorter length.
    u32 shorter(u32 key,u32 bit) const {
        const u32 a=table.get(key).length+table.get(key^bit).length;
        assert(a%3==0);
        return a/3;
    }

    void contract(int h) {
        assert(table.depth==h && h>=2);
        if (h==2) {
            table=Dictionary(1);
            return;
        }
        const u32 count=u32(1)<<(h-2);
        assert(table.raw.size()==2*count);
        for (u32 i=0;i<count;++i) {
            const u32 a=shorter(i,2*count), b=shorter(i|count,2*count);
            const u32 target=table.get(i).next&(4*count-1);
            const int diff=int(b)-int(a);
            assert(a<table.limit && -2048<=diff && diff<2048);
            assert((table.get(i|count).next&(4*count-1))==(target^count));
            table.raw[i]=target|(u64(a)<<32)|(u64(2048+diff)<<52);
        }
        table.raw.resize(count);
        table.mask=count-1;
        --table.depth;
    }

    template<typename Next,typename C>
    void halve(int h,LargeTable<C>& freq) {
        const auto m=freq.size()/2;
        if constexpr (std::is_same_v<Next,C>) {
            for (u64 i=0;i<m;++i) {
                u64 a=u64(freq[i])+freq[m+i];
                assert(a<=std::numeric_limits<C>::max());
                freq[i]=C(a);
            }
            freq.resize(m);
            analyze(h-1,freq);
        } else {
            LargeTable<Next> small(m);
            for (u64 i=0;i<m;++i) small[i]=Next(freq[i])+freq[m+i];
            LargeTable<C>().swap(freq);
            analyze(h-1,small);
        }
    }

    template<typename C>
    void analyze(int h,LargeTable<C>& freq) {
        const u32 m=u32(1)<<h, end=(end_phase>>1)&(m-1);
        assert(freq.size()==u64(m)*2 && h>0 && table.depth==h);
        u64 used=0, weight=0, children=0, lo=stop*2, hi=0, absent=0;
        auto both=[&](u32 i) { return u64(freq[2*i])+freq[2*i+1]; };
        const u64 initial=both(m-1), final=both(end);
        Wide raw=0,weighted=0,output=0,loss=0;
        Wide joint=0,full=0,trit=0,desc=0;
        u64 sites=0,check=0,full_l1=0,trit_l1=0,fair_mass=0;
        const u64 e=stop/(u64(2)*m);
        hist.reset(e);
        const bool record=hist.out.is_open();
        auto gap=[](u64 a,u64 b) { return std::max(a,b)-std::min(a,b); };
        for (u32 i=0;i<m;++i) {
            const u64 y=freq[2*i+1], visits=both(i), a=visits+y;
            const u32 next=(table.get(i).next&(m-2))|(i&1);
            const u64 b=both(next)+y;
            const u64 z=freq[2*next+1], diff=std::max(y,z)-std::min(y,z);
            const u64 length=h==1?1:shorter(next,m/2);
            desc+=Wide(b)*b*length;
            check+=b*length;
            // Here i denotes a joint seed and h-1 colors. The two
            // completions by the bottom color have the same length.
            const u64 x0=freq[i], x1=freq[i+m], l=table.get(i).length;
            if (record) hist.add(y,visits,b,z,length,x0,x1,l);
            const Wide sq=Wide(x0)*x0+Wide(x1)*x1;
            joint+=sq;
            full+=l*sq;
            trit+=Wide(x0+x1)*(x0+x1)*l;
            sites+=l*(x0+x1);
            fair_mass+=l;
            full_l1+=l*(gap(x0,e)+gap(x1,e));
            trit_l1+=l*gap(x0+x1,2*e);
            raw+=Wide(visits)*visits;
            weighted+=Wide(a)*a;
            output+=Wide(b)*b;
            loss+=Wide(diff)*diff;
            used+=visits;
            weight+=a;
            children+=b;
            lo=std::min(lo,a);
            hi=std::max(hi,a);
            absent+=a==0;
        }
        hist.flush(power,h);
        if (!mass) mass=weight;
        assert(used==stop && weight==mass && children==mass);
        assert(weighted+2*final+2*u64(end!=m-1)==output+loss+2*initial);
        assert(sites==check && 2*fair_mass==size_at(h));
        assert(trit_l1<=full_l1 && trit<=2*full && desc<=3*full);
        file<<power<<','<<h<<','<<stop<<','<<mass<<','<<end<<','<<initial<<','<<final;
        for (Wide a:{raw,weighted,output,loss}) integer(a);
        file<<','<<lo<<','<<hi<<','<<absent;
        for (Wide a:{joint,Wide(sites),full,Wide(full_l1),trit,Wide(trit_l1),desc}) integer(a);
        file<<'\n';
        if (h>1) {
            contract(h);
            // After merging three levels the next wider array fits
            // alongside the original. Only widen, never narrow.
            if constexpr (sizeof(C)==1) {
                if (power-h>=6) halve<std::uint16_t>(h,freq);
                else halve<C>(h,freq);
            } else if constexpr (sizeof(C)==2) {
                if (power-h>=14) halve<u32>(h,freq);
                else halve<C>(h,freq);
            } else if constexpr (sizeof(C)==4) {
                if (power-h>=29) halve<u64>(h,freq);
                else halve<C>(h,freq);
            } else halve<C>(h,freq);
        }
    }

    void finish() {
        if (!stop) return;
        assert(!(end_phase&1));
        analyze(height,counts);
        file.close();
        if (hist.out.is_open()) hist.out.close();
    }
};
} // namespace kola
