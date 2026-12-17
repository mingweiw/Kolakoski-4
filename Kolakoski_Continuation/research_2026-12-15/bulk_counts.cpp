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

    // At a fixed height the paired root also represents both singleton
    // classes. The possible right-special suffix lengths are exactly
    // |A|+1,...,|F|. F is a padded pair, A the padded empty remainder.
    struct Row {
        W count;
        int lo,hi;
        I mass,squares;
    };
    static int lower(int m) {
        return int(max({(4ll*m)/3,(719ll*m-23971+479)/480,
                        (24575ll*m-25151710+16383)/16384}));
    }
    // The full levels use only sums of first and second moments.
    void full(size_t i,const Row& prev,const Row& row) {
        I diff=row.mass-2*prev.mass;
        I lengths=(row.squares-2*prev.squares+diff)/2;
        I k=n[i];
        assert(diff>=0 && (lengths%2)==0 && !(row.mass%2) && !(row.squares%2));
        a[i].x+=W(diff);
        a[i].y+=row.count;
        a[i].right+=(k-2)*diff-3*(lengths/2);
        a[i].pairs+=(k-3)*row.count-3*(row.mass/2);
        a[i].strong+=(k-3)*(row.count+row.mass)-3*((row.mass+row.squares)/2);
    }
    struct Seed {
        string word;
        size_t split;
        explicit Seed(U digit):word{char(digit),char(1-digit)},split(2) {}
        void pad(U c) {
            string z(1,char(1-c));
            size_t p=0;
            for(size_t i=0;i<word.size();++i) {
                z.append(1+word[i],char(c));
                if(i+1==split)p=z.size()-1;
                c^=1;
            }
            z.push_back(char(c));
            word.swap(z);
            split=p;
            assert(split>0 && split<word.size());
        }
    };
    // One entry per small tile in the image of the top pair.
    // The topmost input bit indicates the complement on the final row.
    static Tile complement(Tile u) {
        u.mass=3ull*u.size*(u.size-1)/2-u.mass;
        u.sum=3*u.size-u.sum;
        return u;
    }
    struct Part { U key; Tile tile; };
    void evaluate(int d,const Part* path,size_t m,Tile u,int size,int sum,
                  size_t limit,U mask) {
        // Even the last eligible suffix has the last digit of U.
        int threshold=sum-int(u.sum)+3;
        if(threshold>=n[limit-1])return;
        size_t start=upper_bound(n.begin(),n.begin()+limit,threshold)-n.begin();
        for(size_t j=start;j<limit;++j) {
            int rem=n[j]-2-sum;
            auto& b=a[j];
            if(rem>0) {
                b.right+=I(rem)*u.size+u.mass;
                b.x+=u.size;
                if(rem>1) {
                    b.pairs+=rem-1;
                    b.strong+=I(1+size)*(rem-1);
                    ++b.y;
                }
                continue;
            }
            // Only one tile can straddle the threshold.
            int z=rem;
            for(size_t i=0;i<m;++i) {
                const Part& p=path[i];
                auto q=mask?complement(p.tile):p.tile;
                if(z>0) {
                    b.x+=q.size;
                    b.right+=I(z)*q.size+q.mass;
                } else if(z+int(q.sum)>1) {
                    auto r=t.piece(d,p.key^mask,q,z);
                    b.x+=r.count;
                    b.right+=r.total;
                }
                z+=int(q.sum);
            }
            assert(z==rem+int(u.sum));
        }
    }
    void run(int d,const Seed& seed,size_t limit) {
        constexpr U lanes=32;
        const auto& dict=t.data[d];
        const auto& suffix=t.tail[d];
        const U half=1u<<(d-1);
        const U size=min(lanes,half);
        const size_t m=seed.split;
        vector<Part> pieces(lanes*m);
        array<U,lanes> lengths,sums,states;
        array<Tile,lanes> u;
        for(U start=0;start<half;start+=size) {
            for(U k=0;k<size;++k) {
                u[k]={0,0,0,0};
                states[k]=2*(k+start);
                lengths[k]=sums[k]=0;
            }
            for(size_t i=0;i<m;++i) {
                for(U k=0;k<size;++k) {
                    U key=states[k]|seed.word[i];
                    Tile r=dict[key];
                    pieces[k*m+i]={key,r};
                    u[k].mass+=r.mass+W(sums[k])*r.size;
                    lengths[k]+=r.size;
                    sums[k]+=r.sum;
                    states[k]=r.exit;
                }
            }
            for(U k=0;k<size;++k) {
                u[k].size=lengths[k];
                u[k].sum=sums[k];
            }
            for(size_t i=m;i<seed.word.size();++i) {
                for(U k=0;k<size;++k) {
                    const Tile& r=dict[states[k]|seed.word[i]];
                    lengths[k]+=r.size;
                    sums[k]+=r.sum;
                    states[k]=r.exit;
                }
            }
            for(U k=0;k<size;++k) {
                auto end=suffix[states[k]>>1];
                int total=lengths[k]+end.size, sum=sums[k]+end.sum;
                const Part* path=pieces.data()+k*m;
                evaluate(d,path,m,u[k],total,sum,limit,0);
                evaluate(d,path,m,complement(u[k]),total,3*total-sum,limit,1u<<d);
            }
        }
    }
    void paired(int h,int cut,Row prev,Row row) {
        assert(row.count==2*prev.count);
        if(2+lower(prev.lo+1)>=n.back())return;
        auto limit=n.size();
        while(limit && n[limit-1]>3+3*row.hi-lower(row.hi))
            full(--limit,prev,row);
        if(!limit)return;
        assert(h>=1);
        int d=min(h,cut);
        while(int(t.data.size())<=d)t.grow();
        for(U key=0;key<(2u<<(h-d));++key) {
            Seed v(key&1);
            for(int i=1;i<=h-d;++i)v.pad((key>>i)&1);
            run(d,v,limit);
        }
        cerr<<"paired "<<h<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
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
    const bool raw=string(argv[1])=="--raw";
    if(raw && argc<4)return 2;
    const int cut=stoi(argv[1+raw]);
    if(cut<1 || cut>25)return 2;
    vector<int> n;
    for(int i=2+raw;i<argc;++i) {
        int x=stoi(argv[i]);
        if(x<1 || x>1000000 || (!n.empty() && n.back()>=x))return 2;
        n.push_back(x);
    }
    Batch sample(move(n));
    string line;
    assert(getline(cin,line) && line.substr(0,25)=="j,words,minimum,maximum,d");
    auto number=[](string a) {
        I v=0;
        for(char c:a) {
            assert(c>='0'&&c<='9');
            v=v*10+(c-'0');
        }
        return v;
    };
    int prev=0;
    sample.level(0,cut,0,0);
    Batch::Row last{2,2,2,4,8};
    for(int j=0;j<=30;++j) {
        assert(getline(cin,line));
        replace(line.begin(),line.end(),',',' ');
        istringstream f(line);
        int h,m,M,distinct;
        W count;
        string sum,squares;
        assert(f>>h>>count>>m>>M>>distinct>>sum>>squares);
        assert(j==h && count==(2ull<<h) && m>prev && M>=m);
        Batch::Row row{count,m,M,number(sum),number(squares)};
        if(raw) {
            if(h==30 || prev+2>sample.n.back())break;
            sample.level(h+1,cut,prev,m);
        } else if(h) {
            if(Batch::lower(last.lo+1)+2>=sample.n.back())break;
            // Keep the literal upper part small even on a tiny table.
            if(h-cut>12)return 2;
            sample.paired(h,cut,last,row);
        }
        last=row;
        prev=m;
    }
    // The shortest suffix at height 30 has length at least b_29+1.
    assert(Batch::lower(667953)+2>1000000);
    sample.out();
}
