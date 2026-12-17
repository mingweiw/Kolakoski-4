// Independent replay of four prefix samples from adjacent height-31 cuts.
// No header files or other research data. Build with GNU C++17 and -O3.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using U=std::uint64_t;
using V=std::vector<unsigned char>;
struct Block { unsigned len,sum,next; };

// State 2*v+(d-1) stores the top digit d and h colors minus one,
// with the first color in the low bit of v.
std::vector<Block> make_blocks(int h) {
    std::vector<Block> t={{1,1,0},{1,2,0}};
    for(int k=0;k<h;k++) {
        std::vector<Block> q(2*t.size());
        for(unsigned v=0;v<t.size();v++) {
            unsigned c=v&1;
            auto a=t[(v&~1u)+c], b=t[2*a.next+c];
            q[2*v]={a.len,a.sum,2*a.next+1-c};
            q[2*v+1]={a.len+b.len,a.sum+b.sum,2*b.next+1-c};
        }
        t.swap(q);
    }
    return t;
}

// Return actual digits and replace the entering colors by the exiting ones.
V expand(V a,int n,unsigned &v) {
    V b;
    for(int j=0;j<n;j++) {
        unsigned c=(v>>j)&1;
        v^=unsigned(a.size()&1)<<j;
        b.clear();
        b.reserve(2*a.size());
        for(auto x:a) {
            assert(x==1 || x==2);
            b.push_back(c+1);
            if(x==2) b.push_back(c+1);
            c^=1;
        }
        a.swap(b);
    }
    return a;
}

struct Sample {
    U mark,pass,step,t,x,phase,u,y,end_t,end_x,end_phase,end_u,end_y,a,b;
    std::string window;
    V driver;
};

using List=std::vector<Sample>;

// Generate W by its run recurrence. Expand this much shorter prefix
// through h levels from the origin. Keep only the required intervals.
void drivers(List &rows,int h,const std::vector<Block> &tab) {
    V w={2,2};
    const U stop=rows.back().end_t;
    U x=0,y=0;
    unsigned f=(1u<<h)-1;
    std::size_t ix=0;
    for(std::size_t i=0;x<stop;i++) {
        assert(i<w.size());
        const auto digit=w[i];
        if(i) {
            w.push_back(2-i%2);
            if(digit==2) w.push_back(2-i%2);
        }
        Block r=tab[2*f+digit-1];
        auto &s=rows[ix];
        if(x+r.len>s.t) {
            unsigned g=f;
            V a=expand({digit},h,g);
            assert(a.size()==r.len && g==r.next);
            assert(std::accumulate(a.begin(),a.end(),0u)==r.sum);
            if(x<=s.t)
                assert(y+std::accumulate(a.begin(),a.begin()+(s.t-x),0u)==s.u);
            U l=std::max(x,s.t)-x, u=std::min(x+r.len,s.end_t)-x;
            assert(l<u);
            s.driver.insert(s.driver.end(),a.begin()+l,a.begin()+u);
            if(x+r.len>=s.end_t) {
                assert(y+std::accumulate(a.begin(),a.begin()+u,0u)==s.end_u);
                assert(s.driver.size()==s.end_t-s.t);
                ix++;
                if(ix<rows.size()) assert(rows[ix].t>=x+r.len);
            }
        }
        x+=r.len;
        y+=r.sum;
        f=r.next;
    }
    assert(ix==rows.size());
    std::cerr<<"First pass through "<<x<<" digits, CPU "<<double(std::clock())/CLOCKS_PER_SEC<<"\n";
}

void replay(const Sample &s,int h,const std::vector<Block> &tab) {
    auto f=unsigned(s.phase>>1);
    const unsigned top=31-h;
    V driver=expand(s.driver,top,f);
    const unsigned mask=(1u<<top)-1;
    assert((f&mask)==((s.end_phase>>1)&mask));
    U x=s.x,y=s.y;
    unsigned v=f>>top;
    std::string seen;
    U total=0;
    for(unsigned d:driver) {
        const auto block=tab[v*2+d-1];
        if(x+block.len>s.mark-1 && x<s.mark+32) {
            auto g=v;
            V a=expand({static_cast<unsigned char>(d)},h,g);
            assert(a.size()==block.len && g==block.next);
            assert(std::accumulate(a.begin(),a.end(),0u)==block.sum);
            U z=y;
            for(unsigned j=0;j<a.size();j++) {
                if(x+j==s.mark) total=z;
                if(x+j>=s.mark-1 && x+j<s.mark+32) seen+=char('0'+a[j]);
                z+=a[j];
            }
        }
        x+=block.len;
        y+=block.sum;
        v=block.next;
    }
    assert(x==s.end_x && y==s.end_y && v==s.end_phase>>(top+1));
    assert(seen==s.window && total==s.a);
    const U classical=total+1-(seen.front()-'0');
    assert(classical==s.b);
    std::cout<<s.mark<<','<<total<<','<<classical<<','<<2*total-3*s.mark<<','
             <<2*classical-3*s.mark<<','<<seen<<std::endl;
}

int main(int argc,char **argv) {
    const int h=argc==2 ? std::stoi(argv[1]):21;
    if(argc>2 || h<19 || h>23) return 2;
    List r;
    std::string line;
    std::getline(std::cin,line);
    while(std::getline(std::cin,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream in(line);
        Sample s{};
        in>>s.mark>>s.pass>>s.step>>s.t>>s.x>>s.phase>>s.u>>s.y>>s.end_t>>s.end_x>>
              s.end_phase>>s.end_u>>s.end_y>>s.a>>s.b>>s.window;
        assert(in && s.window.size()==33 && s.x<s.mark && s.mark+32<=s.end_x);
        assert(s.phase<(1ULL<<32) && s.end_phase<(1ULL<<32));
        assert(s.phase%4==2*(1-s.t%2) && s.end_phase%4==2*(1-s.end_t%2));
        assert(s.t<s.end_t && s.end_t<400000000000ULL);
        assert(r.empty() || s.t>r.back().end_t);
        r.push_back(s);
    }
    assert(r.size()==4);
    const auto table=make_blocks(h);
    drivers(r,h,table);
    std::cout<<"length,w_sum,k_sum,w_excess,k_excess,window\n";
    for(const auto &a:r) replay(a,h,table);
    std::cerr<<"Height "<<h<<", CPU "<<double(std::clock())/CLOCKS_PER_SEC<<"\n";
}
