// Compare f(p),g(p) with the three candidate integers and with the next
// value of the same function. The one exact tie g(1)=0 is separate.
// split_integers LIMIT H TABLE [cuts30 cuts31] >histogram.csv
// Any remaining questions are answered from increasing cut queries.
#include "sum_points.hpp"
#include <cstdio>
#include <string>
#include <algorithm>
#include <queue>
#include <tuple>

#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using namespace kola;

// Bits low to high, initial digit first, plus a terminating one.
// 0 and 1 are the two exits for length zero and length >= 4.
int step[16][2];
void prepare() {
    for (int w=2;w<=15;++w) for (int c=0;c<2;++c) {
        unsigned out=0,n=0;
        for (int x=w,i=c;x>1;x>>=1,i^=1) {
            out|=i<<n++;
            if (x&1) out|=i<<n++;
        }
        step[w][c]=(n<2 ? 0 : n>4 ? 1 : (out>>1)|(1u<<(n-1)));
    }
}
u64 colors(const Decoder& decoder,int h,u64 v) {
    u64 out=0;
    for (int j=0;j<h;++j) {
        out|=(v&1)<<j;
        v=decoder.step(h-j-1,v).second>>1;
    }
    return out;
}
struct Record {
    u64 count=0,total=0,first=0,last=0;
    void add(u64 p) {
        if (!count) first=p;
        first=std::min(first,p);last=std::max(last,p);
        ++count;total+=p;
    }
} row[2][4][96][2];
struct Task {
    u64 x,p;
    int r,l,j;
    unsigned w;
    bool operator<(const Task& a) const {
        return std::tie(x,p,l,r)>std::tie(a.x,a.p,a.l,a.r);
    }
};
unsigned one(unsigned w,int c,int r,int l) {
    if (l) return step[w][c];
    return c==r ? 0u : w;
}
}
int main(int argc,char** argv) {
    if (argc!=4 && argc!=6) return 2;
    const u64 n=std::stoull(argv[1]);
    const int h=std::stoi(argv[2]),d=std::stoi(argv[3]);
    assert(n>3 && n<=(1ull<<32) && h>=1 && h<=38);
    prepare();
    Decoder decoder(d);
    Checkpoints cp(decoder,argc==6?argv[4]:nullptr,argc==6?argv[5]:nullptr);
    std::priority_queue<Task> queue;
    int small=std::min(14,h);
    std::vector<u64> patterns(1<<small);
    for (u32 v=0;v<patterns.size();++v) patterns[v]=colors(decoder,small,v);
    u64 phase=(2ull<<h)-2;
    Driver driver;
    unsigned forward=0,back=0;
    for (int j=0;j<2;++j) forward|=driver[j]<<(j+1);
    u64 position=0;
    for (u64 p=0;p<n;++p) {
        forward=(forward>>1)|(driver[p+2]<<2);
        for (int r=0;r<=int(p>0);++r) {
            // In the backward direction, read the run before the cut.
            // Its orientation is opposite at every height.
            u64 v=(phase>>1)^(r?((1ull<<h)-1):0);
            u64 choices=patterns[v&(patterns.size()-1)];
            bool full=false;
            for (int l=0;l<=3;++l) {
                if (r && (u64(l)>p || (p==1 && l==1))) continue;
                unsigned w=((r?back:forward)&((1u<<l)-1))|(1u<<l);
                int j=0;
                // Type zero checks duplicated values. Need the digit at p
                // to be 1 and p even at each step, in both directions.
                if (!l) w=(forward&1)?0:2;
                for (;j<h && w>1;++j) {
                    if (j==small && !full) {
                        u64 all=colors(decoder,h,v);
                        assert((all&(patterns.size()-1))==choices);
                        choices=all;full=true;
                    }
                    int c=(choices>>j)&1;
                    w=one(w,c,r,l);
                }
                if (w>1) {
                    u64 off=0,z=v;
                    for (int k=h-1;k>=0;--k) {
                        auto part=decoder.step(k,z);
                        off+=part.first;z=part.second>>1;
                    }
                    assert(!r || position>off);
                    queue.push({r?position-off:position+off,p,r,l,j,w});
                } else row[r][l][j][w].add(p);
            }
        }
        auto part=decoder.step(h,phase|(forward&1));
        phase=part.second;
        position+=part.first;
        assert(((phase>>1)&1)==p%2);
        back=((back<<1)|(forward&1))&7;
    }
    while (!queue.empty()) {
        Task a=queue.top();
        queue.pop();
        assert(a.j+1<96);
        a.w=one(a.w,(1-(a.x%2))^a.r,a.r,a.l);
        ++a.j;
        if (a.w>1) {
            a.x=cp.sum(a.x)+1-2*a.r;
            queue.push(a);
        } else row[a.r][a.l][a.j][a.w].add(a.p);
    }
    std::puts("map,distance,exit_step,high,count,first,last,sum_starts");
    for (int r=0;r<=1;++r) for (int l=0;l<=3;++l) {
        u64 count=0,total=0;
        for (int j=0;j<96;++j) for (int k=0;k<=1;++k) {
            const auto& a=row[r][l][j][k];
            count+=a.count;total+=a.total;
            if (a.count) std::printf("%c,%d,%d,%d,%lu,%lu,%lu,%lu\n",
                                      "FG"[r],l,j,k,a.count,a.first,a.last,a.total);
        }
        u64 start=r?(l==1?2:std::max(1,l)):0;
        assert(count==n-start && total==n*(n-1)/2-start*(start-1)/2);
    }
}
