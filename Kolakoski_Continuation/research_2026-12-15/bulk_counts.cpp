// Total adjacent changes in every word of each requested length.
// bulk_counts cut n1 [n2 ...] < data/strong_levels.csv
// Select increasing lengths. The cut only affects memory and speed.
#include "table_memory.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using namespace std;
using U=uint32_t;
using W=uint64_t;
using I=__int128;
string dec(I a) {
    if(a<0)return "-"+dec(-a);
    if(!a)return "0";
    string r;
    while(a) {
        r.push_back('0'+int(a%10));
        a/=10;
    }
    reverse(r.begin(),r.end());
    return r;
}

// Prefix sums are taken before each site of a shifted tile.
// The phase is stored shifted left to leave space for a digit bit.
struct Tile {
    W mass;
    U size,sum,exit;
};
struct Tape {U size,sum;};
struct Score {
    W count=0;
    I total=0;
};
struct Table {
    vector<LargeTable<Tile>> data;
    vector<LargeTable<Tape>> tail;
    Table() {
        data.emplace_back(2);
        data[0][0]={0,1,1,0};
        data[0][1]={0,1,2,0};
        tail.emplace_back(1,Tape{0,0});
    }
    // A digit at entering bit c first emits 1-c. A double also emits c.
    Tile form(int h,U key) const {
        U c=(key>>1)&1;
        Tile a=get(h-1,((key>>1)&~1u)|(1-c));
        if(key&1) {
            Tile b=get(h-1,a.exit|c);
            a.mass+=b.mass+W(a.sum)*b.size;
            a.sum+=b.sum;
            a.size+=b.size;
            a.exit=b.exit;
        }
        a.exit=(a.exit<<1)|((1-c)<<1);
        return a;
    }
    Tile get(int h,U key) const {
        return h<int(data.size())?data[h][key]:form(h,key);
    }
    // A padded integration is the shifted image followed by the
    // final run color, then its opposite, recursively integrated.
    Tape ends(int h,U phase) const {
        if(h<int(tail.size()))return tail[h][phase>>1];
        U c=(phase>>1)&1;
        auto a=get(h-1,((phase>>1)&~1u)|(1-c));
        auto b=get(h-1,a.exit|c);
        auto q=ends(h-1,b.exit);
        return {a.size+b.size+q.size,a.sum+b.sum+q.sum};
    }
    void grow() {
        int h=int(data.size());
        LargeTable<Tile> a(2u<<h);
        LargeTable<Tape> b(1u<<h);
        for(U x=0;x<a.size();++x)a[x]=form(h,x);
        for(U p=0;p<b.size();++p)b[p]=ends(h,2*p);
        data.push_back(move(a));
        tail.push_back(move(b));
    }
    // Sum (n-2-total+prefix)_+ over all starts inside one tile.
    // rem is (n-2-total), including all previous tiles.
    Score piece(int h,U key,const Tile& u,int rem) const {
        if(rem>0)return {u.size,I(rem)*u.size+u.mass};
        if(rem+int(u.sum)<=1 || h==0)return {};
        U c=(key>>1)&1;
        U v=((key>>1)&~1u)|(1-c);
        Tile a=get(h-1,v);
        Score result=piece(h-1,v,a,rem);
        if(key&1) {
            U w=a.exit|c;
            auto more=piece(h-1,w,get(h-1,w),rem+int(a.sum));
            result.count+=more.count;
            result.total+=more.total;
        }
        return result;
    }
};
struct Totals {
    I right=0, strong=0, pairs=0;
    W x=0, y=0;
};
struct Batch {
    const vector<int> n;
    vector<Totals> a;
    Table t;
    explicit Batch(vector<int> q):n(move(q)),a(n.size()) {}
    void group(int h,U key,Tile u,bool pair) {
        U size=u.size,sum=u.sum,exit=u.exit;
        if(pair) {
            Tile b=t.get(h,exit|((key^1)&1));
            size+=b.size; sum+=b.sum; exit=b.exit;
        }
        auto end=t.ends(h,exit);
        size+=end.size;
        sum+=end.sum;
        int threshold=int(sum)-int(u.sum)+3;
        if(threshold>n.back())return;
        // Only the offsets in the image of the initial digit are starts.
        auto begin=upper_bound(n.begin(),n.end(),threshold);
        for(int j=int(begin-n.begin());j<int(n.size());++j) {
            int rem=n[j]-2-int(sum);
            auto z=t.piece(h,key,u,rem);
            a[j].right+=z.total;
            a[j].x+=z.count;
            if(pair && rem>1) {
                a[j].pairs+=rem-1;
                a[j].strong+=I(1+size)*(rem-1);
                ++a[j].y;
            }
        }
    }
    void level(int h,int cut,int previous,int current) {
        if(h>0 && h<=cut)t.grow();
        // Every singleton family has height h. Every pair family
        // has height h+1. Use the lower bound on the sum of a smooth word.
        auto lower=[](int m)->int {
            return int(max({(4ll*m)/3,(719ll*m-23971+479)/480,
                            (24575ll*m-25151710+16383)/16384}));
        };
        if(2+lower(h?previous+2:1)>=n.back())return;
        bool pairs=2+lower(current+2)<n.back();
        for(U k=0;k<(2u<<h);++k) {
            auto u=t.get(h,k);
            group(h,k,u,false);
            if(pairs)group(h,k,u,true);
        }
        cerr<<"height "<<h<<" pairs "<<pairs<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    void out() const {
        cout<<"n,words,changes,residual,right_term,strong_term,right_short,strong_short\n";
        for(size_t i=0;i<n.size();++i) {
            I k=n[i],z=max(0,n[i]-3);
            auto b=a[i];
            I words=2*k+2*z+2*b.pairs;
            I changes=2*(k-1)+4*max(0,n[i]-2)+2*z+4*b.right+2*b.strong;
            I residual=3*changes-2*(k-1)*words;
            assert(changes>=0 && changes<=words*(k-1));
            cout<<n[i]<<','<<dec(words)<<','<<dec(changes)<<','<<dec(residual)<<','
                <<dec(b.right)<<','<<dec(b.strong)<<','<<b.x<<','<<b.y<<'\n';
        }
        assert(cout.flush());
    }
};
}
int main(int argc,char** argv) {
    if(argc<3)return 2;
    const int cut=stoi(argv[1]);
    if(cut<1 || cut>25)return 2;
    vector<int> n;
    for(int i=2;i<argc;++i) {
        int x=stoi(argv[i]);
        if(x<1 || x>1000000 || (!n.empty() && n.back()>=x))return 2;
        n.push_back(x);
    }
    Batch sample(move(n));
    string line;
    assert(getline(cin,line) && line.substr(0,25)=="j,words,minimum,maximum,d");
    int prev=0;
    sample.level(0,cut,0,0);
    for(int h=1;h<=30;++h) {
        assert(getline(cin,line));
        replace(line.begin(),line.end(),',',' ');
        istringstream f(line);
        int j,m;
        W count;
        assert(f>>j>>count>>m);
        assert(j==h-1 && count==(1ull<<h) && m>prev);
        if(prev+2>sample.n.back())break;
        sample.level(h,cut,prev,m);
        prev=m;
    }
    // A later group has minimum length at least b_30+2.
    assert((24575ll*667954-25151710)/16384+2>1000000);
    sample.out();
}
