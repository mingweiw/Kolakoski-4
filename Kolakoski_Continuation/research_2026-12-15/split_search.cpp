// Follow p'=S(p)+1, q'=S(q)-1 for 0<=p<N, q=p+1,...,p+6 in W.
// Record first exit from 1<=q-p<=6. Use H levels of phase transport,
// then continue all survivors in increasing order of the left cut.
// split_search N H TABLE [cuts30 cuts31] >exits.csv 2>details.csv
#include "sum_points.hpp"
#include <queue>
#include <tuple>
#include <array>
#include <algorithm>

#ifdef NDEBUG
#error Keep all checks enabled
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
constexpr int width=6, bound=92, rare=30;

// Bit zero is the first digit minus one. The highest bit delimits the word.
// 0 means an exit through the left, 1 through the right.
Byte advance[128][2];
int length(unsigned w) {
    assert(w);
    return 31-__builtin_clz(w);
}
void transitions() {
    for (unsigned w=2;w<128;++w) for (unsigned c=0;c<2;++c) {
        unsigned z=0,m=0;
        for (int j=0;j<length(w);++j) {
            unsigned b=c^(j&1);
            z|=b<<m++;
            if ((w>>j)&1) z|=b<<m++;
        }
        if (m<=2) advance[w][c]=0;
        else if (m>width+2) advance[w][c]=1;
        else advance[w][c]=((z>>1)&((1u<<(m-2))-1))|(1u<<(m-2));
    }
}
struct Row {
    u64 count=0, total=0;
    u32 first=~0u,last=0;
    void add(u32 p) {
        ++count;
        total+=p;
        first=std::min(first,p); last=std::max(last,p);
    }
} rows[width+1][bound][2];

struct Task {
    u64 x;
    u32 start;
    int step;
    int distance;
    Byte w;
    bool operator<(const Task& q) const {
        return std::tie(x,start,step,distance)>std::tie(q.x,q.start,q.step,q.distance);
    }
};

u32 colors(const Decoder& decoder,int h,u64 v,u64* offset) {
    assert(h<=31 && v<(1ull<<h));
    u32 out=0;
    for (int j=0;j<h;++j) {
        out|=u32(v&1)<<j;
        auto part=decoder.step(h-j-1,v);
        *offset+=part.first;
        v=part.second>>1;
    }
    return out;
}
}

int main(int argc,char** argv) {
    if (argc!=4 && argc!=6) return 2;
    u64 n=std::stoull(argv[1]);
    int h=std::stoi(argv[2]),d=std::stoi(argv[3]);
    assert(0<n && n<=(1ull<<32) && h>=0 && h<=rare);
    transitions();
    Decoder decoder(d);
    Checkpoints cp(decoder,argc==6?argv[4]:nullptr,argc==6?argv[5]:nullptr);
    const int small=std::min(14,h);
    std::vector<u32> pattern(1u<<small);
    for (u32 v=0;v<pattern.size();++v) {
        u64 temp=0;
        pattern[v]=colors(decoder,small,v,&temp);
    }
    std::priority_queue<Task> queue;
    Driver word;
    u32 bits=0;
    for (int i=0;i<width-1;++i) bits|=word[i]<<(i+1);
    u64 phase=(2ull<<h)-2, position=0;
    for (u64 p=0;p<n;++p) {
        bits=(bits>>1)|(word[p+width-1]<<(width-1));
        u32 choices=pattern[(phase>>1)&(pattern.size()-1)];
        u64 offset=0;
        bool full=false;
        for (int l=1;l<=width;++l) {
            Byte w=(bits&((1u<<l)-1))|(1u<<l);
            int j=0;
            for (;j<h && w>1;++j) {
                if (j==small && !full) {
                    u32 all=colors(decoder,h,phase>>1,&offset);
                    assert((all&((1u<<small)-1))==choices);
                    choices=all;full=true;
                }
                w=advance[w][(choices>>j)&1];
            }
            if (w<=1) rows[l][j][w].add(p);
            else {
                if (!full) {
                    assert(choices==colors(decoder,h,phase>>1,&offset));
                    full=true;
                }
                queue.push({position+offset,u32(p),h,l,w});
            }
        }
        auto part=decoder.step(h,phase|word[p]);
        position+=part.first;
        phase=part.second;
        assert(!h || ((phase>>1)&1)==p%2);
    }
    std::fprintf(stderr,"start,distance,exit_step,high,last_left,last_word_code\n");
    while (!queue.empty()) {
        Task t=queue.top(); queue.pop();
        assert(t.step+1<bound);
        Byte w=advance[t.w][1-(t.x%2)];
        if (w<=1) {
            rows[t.distance][t.step+1][w].add(t.start);
            if (t.step+1>rare)
                std::fprintf(stderr,"%u,%d,%d,%d,%lu,%d\n",t.start,t.distance,
                             t.step+1,int(w),t.x,int(t.w));
        } else {
            t.w=w;
            t.x=cp.sum(t.x)+1;
            ++t.step;
            queue.push(t);
        }
    }
    std::puts("distance,exit_step,high,count,first,last,sum_starts");
    for (int l=1;l<=width;++l) {
        u64 count=0,s=0;
        for (int i=1;i<bound;++i) for (int tag=0;tag<2;++tag) {
            const Row& r=rows[l][i][tag];
            count+=r.count;s+=r.total;
            if (r.count)
                std::printf("%d,%d,%d,%lu,%u,%u,%lu\n",l,i,tag,r.count,r.first,r.last,r.total);
        }
        assert(n==count && n*(n-1)/2==s);
    }
}
