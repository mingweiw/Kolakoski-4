// Self-contained check of the three-halves classification through 10^100.
// c++ -std=c++17 -O3 period_certificate.cpp -o periods && ./periods
// No input files or external libraries. Keep assertions on.
// Output columns are the same as in data/three_halves.csv.
#ifdef NDEBUG
#error Assertions are part of this proof
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace std;
using U=uint64_t;

// All rows in this file use the ordinary characters '1' and '2'.
char flip(char a) { return a=='1'?'2':'1'; }
string other(string w) {
    for (char& a:w) a=flip(a);
    return w;
}
int weight(const string& w,int n) {
    assert(n>=0 && n<=int(w.size()));
    return n+count(w.begin(),w.begin()+n,'2');
}
struct Rows {
    array<string,40> row;
    // Append a letter. The returned index is the last row changed.
    // A failed trial changes nothing. A double at the exposed end
    // is already in the trimmed derivative. A singleton is not.
    int push(char a,int h=0) {
        assert(h<int(row.size()));
        string& w=row[h];
        int n=w.size(), k=h;
        if (n && w.back()==a) {
            if (n>=2 && w[n-2]==a) return -1;
            k=push('2',h+1);
        } else if (n>=2 && w[n-2]!=w[n-1]) {
            k=push('1',h+1);
        }
        if (k>=0) w+=a;
        return k;
    }
    void undo(int k) {
        for (;k>=0;--k) row[k].pop_back();
    }
};

// First letter and entering colors, from top to bottom, low bits first.
// Each bit is the corresponding digit minus one.
struct Image { int length,bias,next; };
using Dict=vector<Image>;
Dict refine(const Dict& t) {
    Dict a(2*t.size());
    for (int k=0;k<int(t.size());++k) {
        Image x=t[k];
        Image y=t[x.next|(k&1)];
        int phase=(1-(k&1))<<1;
        a[2*k]={x.length,x.bias,phase|(x.next<<1)};
        a[2*k+1]={x.length+y.length,x.bias+y.bias,phase|(y.next<<1)};
    }
    return a;
}
struct Edge { int prev,bit,length; };
struct Result { int n=0; set<string> examples; };
map<int,Result> half;
vector<Edge> tree{{0,0,0}};
map<string,int> exceptional;
Rows r;
int best[257]{},squares[257]{};

void save(const string& w,int n) {
    int p=w.size();
    if (p>=28) assert(57*n<=32*p && (57*n!=32*p || p==57));
    if (2*n<p) return;
    Result& b=half[p];
    if (n>b.n) {
        b.examples.clear();
        b.n=n;
    }
    if (n==b.n) b.examples.insert(w);
}

void enumerate(int parent=0) {
    string& w=r.row[0];
    int p=w.size();
    if (p) {
        // Direct test on the entire periodic extension. Bounds on
        // trial length and derivative depth abort instead of pruning.
        int n=0,trail[1024];
        while (true) {
            int j=r.push(w[n]);
            if (j<0) break;
            assert(n<1024);
            trail[n++]=j;
        }
        for (int i=n-1;i>=0;--i) r.undo(trail[i]);
        best[p]=max(best[p],n);
        if (n>=p) ++squares[p];
        save(w,n);
        if (p==180 && n>=58) exceptional[w]=n;
    }
    if (p==256) return;
    for (int b=0;b<2;++b) {
        int k=r.push('1'+b);
        if (k<0) continue;
        int node=0;
        if (p<55) {
            node=tree.size();
            tree.push_back({parent,b,p+1});
        }
        enumerate(node);
        r.undo(k);
    }
}

void lift() {
    enumerate();
    assert(tree.size()==48709 && exceptional.size()==972);
    for (int p=1;p<=256;++p) {
        int want=p==1 || p==2 ? 2 : p==3 ? 6 : p==9 ? 12 : p==27 ? 24 : 0;
        assert(squares[p]==want && 3*best[p]<=5*p);
        if (154<=p && p%2==0 && p!=180) assert(20*(best[p]+6)<=7*p);
    }
    assert(best[3]==5 && best[57]==32);
    // Trimmed derivative descent can be reversed with both guards.
    // Even displacement is required to continue. The next period word
    // is a rotation of the run expansion, independent of the match length.
    int depth=0;
    while (!exceptional.empty()) {
        assert(depth++<11);
        map<string,int> next;
        for (auto& [w,n]:exceptional) {
            int p=w.size();
            assert(n<p && p<=10389);
            save(w,n);
            if (p%2 || 20*(n+6)<=7*p) continue;
            for (char c: {'1','2'}) {
                string v(1,flip(c));
                for (char a:w) {
                    v.append(a-'0',c);
                    c=flip(c);
                }
                assert(v.front()==v.back());
                v.pop_back();
                next[v]=max(next[v],2+weight(w,n));
            }
        }
        exceptional.swap(next);
    }
    assert(depth==11 && half.size()==75 && half.rbegin()->first==4633);
    assert(half.at(4633).n==2513);
}

// Check the constants for the expansion of a match and of its gap.
// For large lengths, partition into pieces of 28..55 or 37..55.
void lengths(const Dict& t,int h) {
    vector<Image> tmp(tree.size());
    int a=1,b=1;
    for (int i=0;i<h;++i) { a*=3; b*=2; }
    int lo[56],hi[56]{};
    fill(lo,lo+56,1000000);
    for (int phase=0;phase<int(t.size());phase+=2) {
        tmp[0]={0,0,phase};
        for (int i=1;i<int(tree.size());++i) {
            auto [parent,bit,m]=tree[i];
            Image v=tmp[parent],y=t[v.next|bit];
            y.length+=v.length;
            tmp[i]=y;
            lo[m]=min(lo[m],y.length);
            hi[m]=max(hi[m],y.length);
        }
    }
    for (int m=28;m<=55;++m) {
        if (m>=37) assert(1000LL*lo[m]*b>=925LL*m*a);
        assert(1000LL*hi[m]*b<=1094LL*m*a);
    }
}

// All-positive-prefix search for Q * (#2 - #1) - length.
// A nonpositive prefix can always be discarded. Its suffix is a
// smooth driver with some new entering colors, all tested here.
// Both signs are covered by flipping the bottom entering color.
int peak=0;
void score(const Dict& t,int phase,int q,int s) {
    assert(r.row[0].size()<400);
    for (int b=0;b<2;++b) {
        auto [len,bias,next]=t[phase|b];
        int v=s+q*bias-len;
        if (v<=0) continue;
        int k=r.push('1'+b);
        if (k<0) continue;
        peak=max(peak,v);
        score(t,next,q,v);
        r.undo(k);
    }
}
void check_slope(const Dict& t,int q,int cap) {
    peak=0;
    for (int i=0;i<int(t.size());i+=2) score(t,i,q,0);
    cerr<<"Q = "<<q<<", maximum score = "<<peak<<'\n';
    assert(peak<=cap);
}

void arithmetic() {
    // For lengths G>=100 and M>=53, bound L(G)*100/G below
    // and L(M)*53/M above. Initial height 12. Work in whole units.
    int64_t x=925LL*100*531441/(1000*4096);
    int64_t y=1094LL*53*531441/(1000*4096)+1;
    for (int h=12;h<=20;++h) {
        assert(13*x*53>7*y*100);
        if (h<20) {
            x=(719*x-4291)/480;
            y=(721*y+4291+479)/480;
        }
    }
    // Beyond height 20, the additive loss per step is at most
    // 214063/2900. The geometric series costs less than 150.
    assert(214063<150*(1450-1));
    x-=150;
    y+=150;
    // g/n >= (13*53*x)/(7*100*y) * (4349/4351)^t.
    // Bernoulli's inequality gives a strict gap through t=600.
    assert(13*53*x*(4351-1200)>7*100*y*4351);
    // From t=600 on, g >= x*(4349/2900)^t > 10^100.
    assert(x>1 && 4349*100>149*2900);
    assert(149LL*149*149*149*149*149>10000000000000LL);
}

// Terminal cut of a prescribed word. Colors are measured at the
// iterated image of the cut, not at the child's padded left edge.
struct Query {
    int h,phase,seed,gap,p;
    U first=~U(0);
};
Query identify(string w,int p) {
    struct Step { int bit,left; string core; };
    vector<Step> path;
    while (w.size()>1) {
        string d;
        for (size_t i=0;i<w.size();) {
            size_t j=i+1;
            while (j<w.size() && w[j]==w[i]) ++j;
            assert(j-i<=2);
            d+=char('0'+(j-i));
            i=j;
        }
        int l=d.front()=='1';
        int end=int(d.size())-(d.back()=='1');
        d=d.substr(l,end-l);
        path.push_back({w[l]-'1',l,d});
        w=d;
    }
    Query v{0,0,w.empty()?0:w[0]-'0',0,p};
    while (!path.empty()) {
        auto u=path.back();
        path.pop_back();
        v.phase|=(u.bit^(v.gap&1))<<(++v.h);
        v.gap=u.left+weight(u.core,v.gap);
    }
    assert(v.h<=20);
    return v;
}

// Walk actual W sites in order. The physical position at height h
// increases by the h-image length of each successive driver digit.
void locate(const Dict& t,int h,vector<Query>& queries) {
    vector<int> head(t.size(),-1);
    vector<pair<int,int>> links;
    int left=0;
    for (int i=0;i<int(queries.size());++i) {
        auto& v=queries[i];
        if (v.h!=h) continue;
        ++left;
        for (int b=0;b<2;++b) if (!v.seed || b+1==v.seed) {
            auto& k=head[v.phase|b];
            links.emplace_back(i,k);
            k=int(links.size())-1;
        }
    }
    string W="22";
    size_t run=1;
    int phase=int(t.size())-2;
    U cut=0;
    for (size_t i=0;left;++i) {
        assert(i<(1U<<28));
        if (i==W.size()) {
            assert(run<i);
            W.append(W[run]-'0',(run%2==0?'2':'1'));
            ++run;
        }
        int key=phase|(W[i]-'1');
        for (int j=head[key];j>=0;j=links[j].second) {
            Query& v=queries[links[j].first];
            if (v.first==~U(0) && cut>=U(v.gap)) {
                v.first=cut-v.gap;
                --left;
            }
        }
        cut+=t[key].length;
        phase=t[key].next;
    }
}

int main() {
    lift();
    vector<Query> q;
    for (auto& [p,b]:half)
        for (auto& w:b.examples) {
            string v=w;
            for (int j=0;j<b.n;++j) v+=w[j%p];
            q.push_back(identify(v,p));
        }
    Dict t{{1,-1,0},{1,1,0}};
    for (int h=0;h<=20;++h) {
        if (h) t=refine(t);
        if (h<=12) lengths(t,h);
        if (h==12) check_slope(t,240,4291);
        if (h==20) check_slope(t,1450,214063);
        locate(t,h,q);
    }
    arithmetic();
    string K="122";
    for (int j=2;K.size()<8000;++j) K.append(K[j]-'0',j%2?'2':'1');
    cout<<"lag,max_match,attaining,first_W,first_K,last_W\n";
    for (auto& [p,b]:half) {
        set<U> hits;
        for (auto& v:q) if (v.p==p) hits.insert(v.first);
        assert(hits.size()==b.examples.size() && *hits.rbegin()!=~U(0));
        U a=*hits.begin(),k=K.compare(0,b.n,K,p,b.n) ? a+1 : 0;
        cout<<p<<','<<b.n<<','<<hits.size()<<','<<a<<','<<k<<','<<*hits.rbegin()<<'\n';
    }
    cout.flush();
    return cout?0:1;
}
