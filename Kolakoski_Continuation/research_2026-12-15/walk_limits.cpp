// Uniform entropy-rate bounds for every prescribed color column.
// walk_limits <number of initial colors> <final height> [--profiles | --dual <steps> | --ordered <steps>]
#include "walk_bits.hpp"
#include "walk_inverse.hpp"
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#include <limits>

using S = std::int64_t;
using Wide = __int128_t;
using Counts = std::array<I,2>;
using Profile = std::vector<Counts>;
using Word = std::vector<unsigned char>;
constexpr int precision=28;
constexpr S scale=S(1)<<precision;

struct Interval { int lo,hi; };

inline S down(Wide x, Wide d) {
    return x>=0 ? S(x/d) : -S((-x+d-1)/d);
}

inline Interval average(Interval a, Interval b) {
    return {int(down(S(a.lo)+b.lo,2)),int(-down(-S(a.hi)-b.hi,2))};
}

// Store t times a lower bound for log_2(t) at scale 2^40. Each
// calculated two-category entropy has error at most error*(x+y).
struct Logs {
    std::vector<S> r;
    S error=0;
    explicit Logs(int n) {
        I a=0,b=1;
        for (int i=0;i<n;++i) {
            I old=a; a=b; b+=old;
        }
        r.resize(2*b+1);
        for (I i=1;i<r.size();++i) {
            auto x=binary_log(i);
            assert(W(i)*x.u<W(1)<<60);
            r[i]=S(i*x.l);
            error=std::max(error,S(x.u-x.l));
        }
        assert(error>0 && error<4096);
    }

    inline S f(I x,I y) const {
        assert(x+y<r.size());
        return r[x+y]-r[x]-r[y];
    }

    // Unnormalised Jensen gap when the two sites are merged.
    inline S gap(Counts a,Counts b) const {
        if (U(a[0])*b[1]==U(a[1])*b[0]) return 0;
        return f(a[0]+a[1],b[0]+b[1])-f(a[0],b[0])-f(a[1],b[1]);
    }
};

struct Experiment {
    const int m;
    const bool verbose;
    const Logs cost;
    std::vector<Interval> values;
    explicit Experiment(int m,bool verbose)
        :m(m),verbose(verbose),cost(m+1),values(I(1)<<m) {}

    void finish(I index, const Profile& p, S merge) {
        Wide loss=0;
        U total=0;
        for (I j=0;j<p.size();++j) {
            total+=p[j][0]+p[j][1];
            if (j>0) loss+=cost.gap(p[j-1],p[j]);
            if (j>1) loss+=cost.gap(p[j-2],p[j]);
        }
        assert(total==(U(1)<<(m+1)));
        const Wide den=Wide(unit)*total;
        const Wide gain=den-merge, err=Wide(total)*cost.error;
        assert(gain>=-err && gain<=den+err && loss>=-8*err && loss<=4*den+8*err);
        const S lo=down(gain-loss-9*err,den/scale);
        const S hi=-down(-gain-err,den/scale);
        assert(-5*scale<=lo && lo<=hi && hi<=scale+1);
        values[index]={int(lo),int(hi)};
        if (verbose) {
            const S g=down(gain,den/scale),d=down(loss,den/scale);
            std::printf("%d,%u,%zu,%lld,%lld,%lld,%lld\n",m,index,p.size(),
                (long long)g,(long long)d,(long long)lo,(long long)hi);
        }
    }

    void generate(int h,I key,const Word& gaps,const Profile& paths) {
        assert(gaps.size()+1==paths.size());
        // Transport over the next two sides. The new sites and
        // their path counts do not depend on the new orientation.
        Profile next;
        next.reserve(2*paths.size());
        next.push_back(paths.front());
        S merge=0;
        for (I j=0;j<gaps.size();++j) {
            const auto a=paths[j], b=paths[j+1];
            if (gaps[j]==1) {
                next.push_back({a[0]+b[0],a[1]+b[1]});
                if (h==m) merge+=cost.f(a[0]+a[1],b[0]+b[1]);
            } else {
                next.push_back(a);
                next.push_back(b);
            }
        }
        next.push_back(paths.back());
        if (h==m) {
            finish(key,next,merge);
            return;
        }
        for (I bit=0;bit<2;++bit) {
            unsigned char c=1+(bit^(gaps.size()&1));
            Word w;
            w.reserve(next.size()-1);
            w.push_back(3-c);
            for (auto d:gaps) {
                w.push_back(c);
                if (d==2) w.push_back(c);
                c=3-c;
            }
            generate(h+1,key|(bit<<h),w,next);
        }
    }

    void build() {
        if (verbose)
            std::puts("m,input,sites,gain_x2p28,loss_x2p28,lower_x2p28,upper_x2p28");
        for (I bit=0;bit<2;++bit) {
            Word w(1,2-bit);
            generate(1,bit,w,Profile{{1,0},{0,1}});
        }
    }
};

struct Summary {
    S sumlo=0,sumhi=0;
    int low=std::numeric_limits<int>::max(),high=std::numeric_limits<int>::min();
    I left=0,right=0;
    void add(I index,Interval y) {
        if (low>y.lo) {low=y.lo;left=index;}
        if (high<y.hi) {high=y.hi;right=index;}
        sumlo+=y.lo;
        sumhi+=y.hi;
    }
    void report(int m,int h) const {
        std::printf("%d,%d,%u,%d,%d,%u,%u,%lld,%lld\n",m,h,I(1)<<h,low,high,
                    left,right,(long long)sumlo,(long long)sumhi);
        std::fflush(stdout);
        std::fprintf(stderr,"initial %d height %d CPU %.2f s\n",m,h,
                     double(std::clock())/CLOCKS_PER_SEC);
    }
};

void average_columns(std::vector<Interval>& v,int m,int last) {
    std::puts("m,height,inputs,lower_x2p28,upper_x2p28,first_lower,first_upper,sum_lower,sum_upper");
    Summary s;
    for (I i=0;i<v.size();++i) s.add(i,v[i]);
    s.report(m,m);
    if (m==last) return;
    const PhaseMaps<25> inv;
    for (int h=m;h<last;++h) {
        Summary t;
        std::vector<Interval> next;
        if (h+1<last) next.resize(2*v.size());
        for (I i=0;i<v.size();++i) {
            for (I bit=0;bit<2;++bit) {
                const I j=2*i+bit;
                const auto r=average(v[i],v[inv.apply(i,1-bit,h)]);
                t.add(j,r);
                if (!next.empty()) next[j]=r;
            }
        }
        v.swap(next);
        t.report(m,h+1);
    }
}

// Bellman inequalities on h colors. Given a state i and a choice
// of the next unseen bit, the successor pair is fixed. Minimise or
// maximise over the unseen bit for the two sides of the bound.
inline int checked(S x) {
    assert(x>=std::numeric_limits<int>::min() && x<=std::numeric_limits<int>::max());
    return int(x);
}
void dual(const std::vector<Interval>& reward,int m,int h,int times) {
    const I H=I(1)<<(h-1),mask=(I(1)<<m)-1;
    const PhaseMaps<22> inv;
    std::vector<Row> partner(H);
    for (I j=0;j<H;++j) {
        for (I c=0;c<2;++c) {
            const I k=inv.apply(j,1-c,h);
            assert(k<2*H && inv.apply(j+H,1-c,h)==(k^H));
            partner[j][c]=k;
        }
    }
    std::vector<Interval> v(2*H),y(2*H);
    std::puts("m,height,step,lower_x2p28,upper_x2p28,first_lower,first_upper,sum_lower,sum_upper");
    for (int iteration=1;iteration<=times;++iteration) {
        // Normalize the two potentials separately by subtracting
        // their value at zero. Restore the shifts in the residuals.
        const auto z=v.front();
        Summary t;
        for (I j=0;j<H;++j) {
            const auto l=v[j],u=v[j+H];
            for (I c=0;c<2;++c) {
                const I k=partner[j][c], i=2*j+c;
                const auto p=v[k],q=v[k^H],r=reward[i&mask];
                const S a=S(r.lo)+(std::min(S(l.lo)+p.lo,S(u.lo)+q.lo)>>1);
                const S b=S(r.hi)+((std::max(S(l.hi)+p.hi,S(u.hi)+q.hi)+1)>>1);
                y[i]={checked(a-z.lo),checked(b-z.hi)};
                t.add(i,{checked(a-v[i].lo),checked(b-v[i].hi)});
            }
        }
        v.swap(y);
        assert(t.low<=t.high);
        std::printf("%d,%d,%d,%d,%d,%u,%u,%lld,%lld\n",m,h,iteration,t.low,t.high,
            t.left,t.right,(long long)t.sumlo,(long long)t.sumhi);
        std::fflush(stdout);
        if ((iteration%8)==0 || iteration==times)
            std::fprintf(stderr,"m=%d h=%d step=%d bounds [%.9f,%.9f] CPU %.2f s\n",
                m,h,iteration,double(t.low)/scale,double(t.high)/scale,
                double(std::clock())/CLOCKS_PER_SEC);
    }
}

// Verify the same inequalities in lexicographic order. The two
// continuations then occupy consecutive slots and nearby prefixes
// still have nearby images. Build the inverse tables from scratch.
inline I reverse_bits(I v,int h) {
    v=((v&0x55555555u)<<1)|((v>>1)&0x55555555u);
    v=((v&0x33333333u)<<2)|((v>>2)&0x33333333u);
    v=((v&0x0f0f0f0fu)<<4)|((v>>4)&0x0f0f0f0fu);
    return __builtin_bswap32(v)>>(32-h);
}

std::vector<Row> lex_map(int h) {
    std::vector<Row> v(1,{1,1});
    for (int i=2;i<=h;++i) {
        I bit=1u<<(i-1), mask=bit-1;
        std::vector<Row> p(bit);
        for (I j=0;j<bit;++j) {
            const I f=2*j, b=1-(f>>(i-1));
            const I t=v[(f&mask)>>1][b];
            const I u=v[t>>1][b]^(t&1);
            assert(t<bit && u<bit);
            p[j]={b*bit+t,b*bit+u};
        }
        v.swap(p);
    }
    return v;
}

void ordered(const std::vector<Interval>& reward,int m,int h,int times) {
    const I H=I(1)<<(h-1);
    const auto partner=lex_map(h);
    std::vector<Interval> weights(reward.size());
    for (I i=0;i<weights.size();++i) weights[i]=reward[reverse_bits(i,m)];
    std::vector<Interval> v(2*H),y(2*H);
    std::puts("m,height,step,lower_x2p28,upper_x2p28,first_lower,first_upper,sum_lower,sum_upper");
    for (int iteration=1;iteration<=times;++iteration) {
        const auto z=v.front();
        Summary t;
        for (I j=0;j<H;++j) {
            const auto first=v[2*j], second=v[2*j+1];
            for (I c=0;c<2;++c) {
                const I k=partner[j][1-c], i=j+c*H;
                const auto p=v[k],q=v[k^1],r=weights[i>>(h-m)];
                const S lo=S(r.lo)+(std::min(S(first.lo)+p.lo,S(second.lo)+q.lo)>>1);
                const S hi=S(r.hi)+((std::max(S(first.hi)+p.hi,S(second.hi)+q.hi)+1)>>1);
                y[i]={checked(lo-z.lo),checked(hi-z.hi)};
                const int a=checked(lo-v[i].lo),b=checked(hi-v[i].hi);
                t.sumlo+=a;
                t.sumhi+=b;
                if (a<=t.low) {
                    const I u=reverse_bits(i,h);
                    if (a<t.low || u<t.left) {t.low=a; t.left=u;}
                }
                if (b>=t.high) {
                    const I u=reverse_bits(i,h);
                    if (b>t.high || u<t.right) {t.high=b; t.right=u;}
                }
            }
        }
        v.swap(y);
        assert(t.low<=t.high);
        std::printf("%d,%d,%d,%d,%d,%u,%u,%lld,%lld\n",m,h,iteration,t.low,t.high,
            t.left,t.right,(long long)t.sumlo,(long long)t.sumhi);
        std::fflush(stdout);
        if ((iteration%8)==0 || iteration==times)
            std::fprintf(stderr,"m=%d h=%d step=%d bounds [%.9f,%.9f] CPU %.2f s\n",
                m,h,iteration,double(t.low)/scale,double(t.high)/scale,
                double(std::clock())/CLOCKS_PER_SEC);
    }
}

int main(int argc,char** argv) {
    static_assert((-3>>1)==-2,"use arithmetic right shift");
    if (argc<3 || argc>5) return 2;
    const int m=std::stoi(argv[1]), h=std::stoi(argv[2]);
    const bool verbose=argc==4;
    if (m<3 || m>20 || h<m || h>29 || (verbose && std::string(argv[3])!="--profiles"))
        return 2;
    const int steps=argc==5 ? std::stoi(argv[4]) : 0;
    const bool lex=argc==5 && std::string(argv[3])=="--ordered";
    if (argc==5 && ((!lex && std::string(argv[3])!="--dual") || steps<1 ||
                    steps>10000 || h>(lex ? 28 : 26)))
        return 2;
    Experiment x(m,verbose);
    x.build();
    if (lex) ordered(x.values,m,h,steps);
    else if (steps) dual(x.values,m,h,steps);
    else if (!verbose) average_columns(x.values,m,h);
}
