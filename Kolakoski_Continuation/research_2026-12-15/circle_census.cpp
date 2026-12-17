// Sweep all aligned starting cuts in a canonical circle at the driver level.
// ./circle_census h d b_d [first_phase past_phase [stride]] [--other]
// ./circle_census --digits d [--other]
#include "circular.hpp"
#include <cstdio>
#include <ctime>
#include <limits>
#include <string>

using namespace kola;
using U = unsigned __int128;
using signed64 = std::int64_t;

static std::string decimal(U t) {
    std::string out;
    do { out+=char('0'+t%10); t/=10; } while (t);
    std::reverse(out.begin(),out.end());
    return out;
}

struct Extreme {
    u32 score, at=0, phase=0, span=0;
    explicit Extreme(u32 init): score(init) {}
    void save(u32 c,u32 i,u32 phi,u32 n) {
        score=c; at=i; phase=phi; span=n;
    }
    void report(const std::vector<u64>& word,u32 period) const {
        std::printf(",%u,%u,",score,phase);
        assert(span && at<period);
        for (u32 r=0; r<span; ++r) {
            const u32 k=(at+r)%period;
            std::putchar('1'+((word[k/64]>>(k%64))&1));
        }
    }
};

struct Row {
    u32 maxspan=0;
    U loss1=0, loss2=0, length=0;
    Extreme a{~u32(0)}, b{0}, c{~u32(0)}, e{0};
    void scan(int h,u32 width,u32 top,u32 maxdriver,u32 initial,
              const std::vector<u64>& word,const std::vector<Entry>& transitions) {
        const u32 count=2u<<h;
        struct Node { u64 last=0, old=0; };
        std::vector<Node> info(count);
        std::vector<u32> copies(count);
        u32 mask=1;
        while (mask<=maxdriver) mask*=2;
        std::vector<u32> queue(mask);
        --mask;
        u32 phase=2*initial, j=0, i=0, digit=0;
        u32 n1=0,n2=0,total=0;
        // Add width to every coordinate. Position 0 then means "absent".
        u64 position=width, border=std::numeric_limits<u64>::max();
        u64 cost1=0,cost2=0;
        while (i<top) {
            if (j==top) {
                border=position;
                digit=0;
            }
            const u32 key=phase | ((word[digit/64]>>(digit%64))&1);
            const auto tile=transitions[key];
            auto& akey=info[key];
            const u64 first=akey.last, second=akey.old;
            cost1+=(std::max(first+width,position)-position)*tile.length;
            cost2+=(std::max(second+width,position)-position)*tile.length;
            akey.old=first;
            // An extra site belongs to a new period and is not charged.
            akey.last=j<top ? position : 0;
            const u32 n=++copies[key];
            n1+=tile.length & -u32(n==1);
            n2+=tile.length & -u32(n<=2);
            total+=tile.length;
            while (total>=width && i<top) {
                assert(i<j && j-i+1<=maxdriver);
                // Remove the excess of the last tile only when its rank
                // (which can change after dropping a copy) fits under the cap.
                const u32 active=copies[key], spare=total-width;
                const u32 x=n1-(spare & -u32(active==1));
                const u32 y=n2-(spare & -u32(active<=2));
                const u32 left=queue[i&mask], span=j-i+1;
                maxspan=std::max(maxspan,span);
                if (x<a.score) a.save(x,i,left>>1,span);
                if (x>b.score) b.save(x,i,left>>1,span);
                if (y<c.score) c.save(y,i,left>>1,span);
                if (y>e.score) e.save(y,i,left>>1,span);
                const u32 l=transitions[left].length, r=--copies[left];
                n1-=l & -u32(r==0);
                n2-=l & -u32(r<2);
                total-=l;
                ++i;
            }
            assert(j-i<maxdriver);
            position+=tile.length;
            phase=tile.next;
            queue[j&mask]=key;
            ++j;
            ++digit;
        }
        assert(j>top && border>=width);
        length+=border-width;
        loss1+=cost1;
        loss2+=cost2;
    }
};

int main(int argc,char**argv) {
    const bool other=argc>1 && std::string(argv[argc-1])=="--other";
    if (other) --argc;
    if (argc==3 && std::string(argv[1])=="--digits") {
        const int d=std::stoi(argv[2]);
        if (d<1 || d>18) return 2;
        const auto bits=exact_circle(d,other);
        for (u32 i=0; i<size_at(d); ++i)
            std::putchar('1'+((bits[i/64]>>(i%64))&1));
        std::puts("");
        return 0;
    }
    if (argc!=4 && argc!=6 && argc!=7) return 2;
    const int h=std::stoi(argv[1]), d=std::stoi(argv[2]);
    const u32 maxdriver=std::stoul(argv[3]);
    if (h<1 || h>11 || d<1 || d>18 || maxdriver<2 || maxdriver>=size_at(d)) return 2;
    const u32 limit=1u<<(h-1);
    const u32 start=argc>=6?std::stoul(argv[4]):0;
    const u32 finish=argc>=6?std::stoul(argv[5]):limit;
    const u32 stride=argc==7?std::stoul(argv[6]):limit;
    if (start>=finish || finish>limit || !stride || stride>limit) return 2;
    const u32 width=u32(size_at(h)), period=u32(size_at(d));
    // Width times the greatest possible span of one physical pass fits u64.
    assert(U(width)*period*(1u<<h)<(U(1)<<64));
    const auto word=exact_circle(d,other);
    const Table table(h);
    std::vector<Entry> lookup(2u<<h);
    for (u32 i=0; i<lookup.size(); ++i) lookup[i]=table.lookup(i);
    std::puts("h,d,b,first,past,span,sites,loss1,loss2,min1,phase_a,driver_a,"
              "max1,phase_b,driver_b,min2,phase_c,driver_c,max2,phase_e,driver_e");
    for (u32 lo=start; lo<finish; lo+=stride) {
        Row row;
        const u32 hi=std::min(lo+stride,finish);
        for (u32 first=lo; first<hi; ++first) {
            row.scan(h,width,period,maxdriver,first,word,lookup);
            if (first%16==15 || d>=17)
                std::fprintf(stderr,"h=%d d=%d phase %u/%u CPU %.3f\n",h,d,
                             first+1,finish,double(std::clock())/CLOCKS_PER_SEC);
        }
        assert(row.loss2<=row.loss1 && row.loss1<=row.length*width);
        if (!lo && hi==limit) assert(row.length*2==size_at(h+d));
        std::printf("%d,%d,%u,%u,%u,%u,%s,%s,%s",h,d,maxdriver,lo,hi,
                    row.maxspan,decimal(row.length).c_str(),decimal(row.loss1).c_str(),
                    decimal(row.loss2).c_str());
        for (const auto* m:{&row.a,&row.b,&row.c,&row.e}) m->report(word,period);
        std::puts("");
        std::fflush(stdout);
    }
}
