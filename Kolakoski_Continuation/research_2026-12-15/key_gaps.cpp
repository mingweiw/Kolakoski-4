// Gaps between equal keys around each missing padded interval.
#include <algorithm>
#include <utility>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <string>
#include <sstream>
#include <vector>
#include "walk_inverse.hpp"

using Word = std::vector<unsigned char>;

// Digits and colors are coded by 0 and 1. Track the ordinary
// image of a cut p through the integrations.
void lift(Word &w, unsigned &p,unsigned c,bool pad) {
    unsigned s=c^(p&1), q=pad;
    Word v;
    v.reserve(2*w.size()+2);
    if (pad) v.push_back(1-s);
    unsigned i=0;
    for (auto d:w) {
        v.push_back(s);
        if (d) v.push_back(s);
        if (i<p) q+=d+1;
        ++i;
        s=1-s;
    }
    if (pad) v.push_back(s);
    p=q;
    w.swap(v);
}
int length(I key,int h) {
    Word w{(unsigned char)(key&1)};
    unsigned p=0;
    for (int j=1;j<=h;++j) lift(w,p,(key>>j)&1,false);
    return w.size();
}
constexpr U perm(U x,int h,unsigned t) {
    return (x&((U(1)<<(h-3))-1))|(U(act(t,x>>(h-3)))<<(h-3));
}
struct Step { I next,prev; std::array<I,8> lengths; };
struct Jump {
    std::array<int,8> distance{};
    int offset=0;
};
struct Record {
    U f=0;
    I target=0;
    int gap=-1,l=0,r=0,from=0,to=0,ld=0,rd=0;
    void add(U input,I t,int a,int b,const Jump& left,const Jump& right,int s) {
        int u=left.distance[s],v=right.distance[s];
        if (gap<u+v) {
            gap=u+v; f=input; target=t; l=a; r=b;
            from=left.offset; to=right.offset; ld=u; rd=v;
        }
    }
    void print(int k,int n) const {
        if (gap<0) return;
        std::printf("%d,%d,%llu,%u,%d,%d,%d,%d,%d,%d,%d\n",k,n,
          (unsigned long long)f,target,gap,l,r,from,to,ld,rd);
    }
};
// Test all smooth words of seven digits to either side of a cut.
// Once a closer hit is known on one side, its distance is independent
// of all the unused digits on that side.
struct Scan {
    static constexpr int depth=7, width=1<<depth;
    int k,n;
    std::vector<std::pair<int,int>> contexts;
    std::array<bool,width> valid{};
    std::vector<Step> steps;
    std::vector<Record> result;
    U cases=0,again=0;
    Scan(int k,int n):k(k),n(n),steps(1u<<k),result(1u<<k) {
        for (int l=0;l<width;++l) for (int r=0;r<width;++r) {
            if (!smooth(l,r)) continue;
            contexts.push_back({l,r});
            valid[l]=valid[r]=true;
        }
        assert(!contexts.empty());
        PhaseMaps<11,true> forward;
        for (I t=0;t<steps.size();++t) {
            I d=t&1;
            I y=forward.apply(t>>1,d,k-1);
            steps[t].next=y;
            steps[2*y+d].prev=t>>1;
            for (unsigned s=0;s<8;++s) steps[t].lengths[s]=length(perm(t,k,s),k-1);
        }
    }
    bool one(U f,I t,int context,bool right,Jump& jump,int count) {
        Word w;
        for (int j=0;j<count;++j) w.push_back(((context>>(count-1-j))&1));
        unsigned p=right ? 0 : count;
        for (int j=0;j<n;++j) lift(w,p,(f>>j)&1,true);
        assert(p>0 && p<w.size());
        I y=f>>n;
        jump=Jump{};
        if (right) {
            for (unsigned i=p;i<w.size();++i) {
                I z=2*y+w[i];
                if (z==t) {jump.offset=i-p; return 1;}
                for (int k=0;k<8;++k) jump.distance[k]+=steps[z].lengths[k];
                y=steps[z].next;
            }
        } else {
            for (int i=int(p)-1;i>=0;--i) {
                y=steps[2*y+w[i]].prev;
                I z=2*y+w[i];
                for (int k=0;k<8;++k) jump.distance[k]+=steps[z].lengths[k];
                if (z==t) {jump.offset=int(p)-i; return 1;}
            }
        }
        return 0;
    }
    static bool smooth(int l,int r) {
        Word w;
        for (int j=2*depth-1;j>=0;--j) w.push_back(((l*width+r)>>j)&1);
        while (w.size()>1) {
            Word v;
            for (I i=0;i<w.size();) {
                I j=i+1;
                while (j<w.size() && w[j]==w[i]) ++j;
                if (j-i>2) return false;
                if (j-i==2 || (i!=0 && j!=w.size())) v.push_back(j-i-1);
                i=j;
            }
            w.swap(v);
        }
        return true;
    }
    using Banks=std::array<Jump,width>;
    void side(U f,I t,bool right,Banks& out,int code,int level) {
        Jump hit;
        if (level>1) ++again;
        const bool found=one(f,t,code,right,hit,level);
        if (!found) {
            assert(level<depth);
            for (int c=0;c<2;++c) {
                int next=right ? 2*code+c : code+(c<<level);
                bool allowed=false;
                for (int i=0;i<width;++i) {
                    int part=right ? i>>(depth-level-1) : i&((2<<level)-1);
                    if (valid[i] && part==next) allowed=true;
                }
                if (allowed) side(f,t,right,out,next,level+1);
            }
            return;
        }
        for (int i=0;i<width;++i) {
            int part=right ? i>>(depth-level) : i&((1<<level)-1);
            if (part==code) out[i]=hit;
        }
    }
    void visit(U f,I t) {
        assert(f<(U(1)<<(n+k-4)) && t<steps.size());
        ++cases;
        Banks left,right;
        for (int d=0;d<2;++d) {
            side(f,t,false,left,d,1);
            side(f,t,true,right,d,1);
        }
        for (auto [l,r]:contexts) {
            assert(left[l].offset>0 && right[r].offset>0);
            for (int s=0;s<8;++s) {
                I a=perm(t,k,s);
                result[a].add(perm(f,k+n-1,s),a,l,r,left[l],right[r],s);
            }
        }
    }
};
int main(int argc,char**argv) {
    if (argc!=4) return 2;
    int k=std::stoi(argv[1]),n=std::stoi(argv[2]);
    if (k<4 || k>11 || n<=0 || n>24) return 2;
    Scan scan(k,n);
    std::ifstream input(argv[3]);
    std::string line;
    assert(std::getline(input,line) && line=="k,steps,representative,target");
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream ss(line);
        int a,b;
        U f;
        I t;
        assert((ss>>a>>b>>f>>t) && a==k && b==n);
        scan.visit(f,t);
    }
    assert(input.eof() && scan.cases);
    std::fprintf(stderr,"%llu cases, %llu longer extensions\n",
                 (unsigned long long)scan.cases,(unsigned long long)scan.again);
    std::puts("k,steps,input,target,gap,left,right,before,after,first_distance,second_distance");
    Record best;
    for (const auto& r:scan.result) {
        r.print(k,n);
        if (best.gap<r.gap) best=r;
    }
    std::fprintf(stderr,"Best %d on target %u\n",best.gap,best.target);
}
