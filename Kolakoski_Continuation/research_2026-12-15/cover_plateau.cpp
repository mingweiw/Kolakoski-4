// Compact test for the upper part of each canonical length range.
// cover_plateau [last_height [first_height]] < strong_levels.csv
// cover_plateau --faces height order   prints the non-cubic components
// of the optimal face and a histogram for all remaining swap pairs.
// Exact integer shortest paths. Bits of the phase act low to high.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using namespace std;
using I=int64_t;
using Vec=vector<int>;

struct State {
    int len,change,back,limit,delta;
};
struct Edge {
    int to,cost,charge;
};
struct Stats {
    int dim,swaps,biased;
};
struct Graph {
    int N=2;
    vector<State> a={{1,1,1,3,-1},{1,0,0,3,1}};
    Vec guard={0};
    I total=6;

    void next() {
        vector<State> b(2*N);
        Vec r(N);
        for (int i=0;i<N;++i) {
            const auto& u=a[i];
            int v=(u.change&~1)+(i&1);
            const auto& w=a[v];
            r[i]=u.len+guard[v/2];
            b[2*i]={u.len,4*(v/2)+2*(1-(i&1))+1,-1,0,u.delta};
            b[2*i+1]={u.len+w.len,4*(w.change/2)+2*(1-(i&1)),-1,0,u.delta+w.delta};
        }
        I sum=0,bias=0;
        for(int v=0;v<2*N;++v) {
            auto& t=b[v];
            assert(b[t.change].back<0);
            b[t.change].back=v;
            t.limit=2+t.len+r[(N-1)^(v/2)]+r[t.change/2];
            sum+=t.len;
            bias+=t.delta;
        }
        total*=3;
        assert(!bias && 3*sum==total);
        N*=2;
        swap(guard,r);
        swap(a,b);
    }
    // D, S (followed by D if forced), and the reverse of D where slack permits.
    Edge link(int v,int k,int n) const {
        const auto& x=a[v];
        if(k==0)return {x.change,x.len,x.delta};
        if(k==1) {
            int s=x.change^1;
            const auto& y=a[s];
            if(y.limit>n)return {s,x.len,x.delta};
            return {y.change,x.len+y.len,x.delta+y.delta};
        }
        assert(k==2);
        const auto& y=a[x.back];
        return {y.limit>n?x.back:-1,-y.len,-y.delta};
    }
    int bound(int y) const {
        return min({a[y].limit,a[y+1].limit,a[a[y].back].limit,a[a[y+1].back].limit});
    }

    // All vertices are initial sources. Check predecessor cycles only
    // from the active frontier. A strict last relaxation on a cycle
    // implies a strictly negative sum around that cycle.
    int negative(const Vec& p,const Vec& q,int n) const {
        Vec label(N,-1);
        for(int s:q) {
            int x=s;
            while(x>=0 && label[x]<0) {
                label[x]=s;
                x=p[x]<0?-1:p[x]/4;
            }
            if(x<0 || label[x]!=s)continue;
            int y=x;
            I cost=0;
            do {
                auto z=link(p[y]/4,p[y]%4,n);
                assert(z.to==y);
                cost+=z.cost;
                y=p[y]/4;
            }while(y!=x);
            assert(cost<0);
            return x;
        }
        return -1;
    }
    bool exact(int n,vector<I>& d,Vec& witness) const {
        d.assign(N,0);
        witness.clear();
        Vec q,next,p(N,-1);
        vector<uint8_t> queued(N);
        for(int v=0;v<N;++v)if(a[v].limit>n)q.push_back(a[v].change);
        for(int depth=0;!q.empty();++depth) {
            next.clear();
            for(int v:q)for(int k=0;k<3;++k) {
                auto z=link(v,k,n);
                int t=z.to;
                if(t<0 || d[v]+z.cost>=d[t])continue;
                d[t]=d[v]+z.cost;
                p[t]=4*v+k;
                if(!queued[t]) {
                    queued[t]=1;
                    next.push_back(t);
                }
            }
            q.swap(next);
            for(int v:q)queued[v]=0;
            if(depth==7 || depth%32==31) {
                int x=negative(p,q,n);
                if(x<0)continue;
                int y=x;
                do {
                    witness.push_back(p[y]);
                    y=p[y]/4;
                }while(y!=x);
                reverse(witness.begin(),witness.end());
                return false;
            }
        }
        for(int v=0;v<N;++v)for(int k=0;k<3;++k) {
            auto z=link(v,k,n);
            if(z.to>=0)assert(d[z.to]<=d[v]+z.cost);
        }
        return true;
    }
    // Count independent variations and test whether digit excess can
    // vary. Check conservation of signed digit charge on tight SCCs.
    Stats stats(int n,const vector<I>& d,bool faces=false) const {
        auto tight=[&](int v,int k) {
            auto z=link(v,k,n);
            return z.to>=0 && d[z.to]==d[v]+z.cost?z.to:-1;
        };
        Vec order;
        order.reserve(N);
        {
            vector<uint8_t> used(N);
            Vec todo;
            for(int s=0;s<N;++s) {
                if(used[s])continue;
                todo.push_back(s);
                used[s]=1;
                while(!todo.empty()) {
                    int x=todo.back();
                    if(used[x]>3) {
                        order.push_back(x);
                        todo.pop_back();
                    } else {
                        int y=tight(x,used[x]++-1);
                        if(y>=0 && !used[y]) {
                            todo.push_back(y);
                            used[y]=1;
                        }
                    }
                }
            }
        }
        int dim=0,biased=0,swaps=0,exception=0;
        Vec count;
        if(faces)count.resize(1+max_element(a.begin(),a.end(),
           [](const State& x,const State& y){return x.limit<y.limit;})->limit);
        Vec comp(N,-1),q;
        vector<I> charge(N);
        for(auto it=order.rbegin();it!=order.rend();++it) {
            int s=*it;
            if(comp[s]>=0)continue;
            comp[s]=s;
            q.clear();
            q.push_back(s);
            for(size_t i=0;i<q.size();++i) {
                int v=q[i],u=a[v].back;
                auto add=[&](int x,int k) {
                    if(tight(x,k)!=v)return;
                    I y=charge[v]-link(x,k,n).charge;
                    if(comp[x]<0) {
                        comp[x]=s;
                        q.push_back(x);
                        charge[x]=y;
                    }
                    if(comp[x]==s && charge[x]!=y)biased=1;
                };
                add(u,0);
                if(a[v].limit>n)add(a[v^1].back,1);
                if(a[u].limit<=n)add(a[u^1].back,1);
                add(a[v].change,2);
            }
            int size=1-int(q.size());
            for(int x:q)for(int k=0;k<2;++k) {
                int y=tight(x,k);
                if(y>=0 && comp[y]==s)++size;
            }
            assert(size>=0);
            dim+=size;
            if(!faces || !size)continue;
            int pairs=0;
            for(int y:q)if(!(y&1) && bound(y)>n)++pairs;
            assert(size>=pairs);
            if(size==pairs) {
                for(int y:q)if(!(y&1) && bound(y)>n)++count[bound(y)];
                continue;
            }
            ++exception;
            cout<<"C "<<size<<' '<<pairs<<' '<<q.size()<<'\n';
            for(int x:q)for(int k=0;k<2;++k) {
                int y=tight(x,k);
                if(y<0 || comp[y]!=s)continue;
                auto e=link(x,k,n);
                int center=(k==1?(a[x].change^1):x);
                cout<<"E "<<x<<' '<<k<<' '<<y<<' '<<e.cost<<' '<<e.charge<<' '
                    <<center<<' '<<a[center].limit<<' '<<d[x]<<'\n';
            }
        }
        for(int y=0;y<N;y+=2)if(bound(y)>n) {
            ++swaps;
            int x=a[y].back,u=a[y+1].back;
            assert(tight(x,1)==y+1 && tight(u,1)==y);
            assert(comp[x]==comp[y] && comp[u]==comp[y] && comp[y+1]==comp[y]);
        }
        assert(dim>=swaps && (!biased || dim>swaps));
        if(faces) {
            for(size_t i=0;i<count.size();++i)if(count[i])cout<<"B "<<i<<' '<<count[i]<<'\n';
            cout<<"T "<<n<<' '<<total<<' '<<dim<<' '<<swaps<<' '<<biased<<' '<<exception<<endl;
        }
        return {dim,swaps,biased};
    }
    void analyze(int h,int lo,int hi) const {
        vector<I> d;
        Vec cycle,w;
        int left=lo-1,right=hi+1;
        while(left+1<right) {
            int mid=(left+right)/2;
            if(exact(mid,d,w))right=mid;
            else {
                left=mid;
                cycle=w;
            }
        }
        const int r=right;
        assert(r<=hi);
        I saving=0;
        for(int i=0;i<int(cycle.size());++i) {
            int c=cycle[i];
            auto e=link(c/4,c%4,left);
            assert(e.to==cycle[(i+1)%cycle.size()]/4);
            saving-=e.cost;
        }
        assert((lo==r && cycle.empty()) || saving>0);
        assert(exact(r,d,w));
        auto info=stats(r,d);
        int swap_end=0;
        for(int y=0;y<N;y+=2)swap_end=max(swap_end,bound(y));
        auto first=[&](auto pred,int a,int b) {
            while(b-a>1) {
                int n=(a+b)/2;
                assert(exact(n,d,w));
                if(pred(stats(n,d)))b=n;else a=n;
            }
            return b;
        };
        int swap_only=r;
        if(info.dim>info.swaps)swap_only=first([](Stats v){return v.dim==v.swaps;},r,hi+1);
        int balanced=r;
        if(info.biased)balanced=first([](Stats v){return !v.biased;},r,swap_only);
        int unique=max(swap_only,swap_end);
        assert(balanced<=swap_only && swap_only<=unique && unique<=hi);
        cout<<h<<','<<lo<<','<<hi<<','<<total<<','<<r<<','<<balanced<<','
            <<swap_only<<','<<unique<<','<<info.dim<<','<<info.swaps<<','
            <<saving<<','<<cycle.size()<<',';
        for(size_t j=0;j<cycle.size();++j)cout<<(j?" ":"")<<cycle[j];
        cout<<endl;
        cerr<<"h="<<h<<" n="<<r<<" balanced="<<balanced<<" paired="<<swap_only
            <<" unique="<<unique<<" dim="<<info.dim<<" swaps="<<info.swaps
            <<" CPU="<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
};
}

int main(int argc,char** argv) {
    if(argc==4 && string(argv[1])=="--faces") {
        int h=stoi(argv[2]),n=stoi(argv[3]);
        if(h<1 || h>26 || n<1)return 2;
        Graph g;
        for(int j=1;j<h;++j)g.next();
        vector<I> d;
        Vec witness;
        if(!g.exact(n,d,witness))return 1;
        g.stats(n,d,true);
        return 0;
    }
    int last=argc>1?stoi(argv[1]):16;
    int first=argc>2?stoi(argv[2]):1;
    if(argc>3 || first<1 || first>last || last>26)return 2;
    string line;
    assert(getline(cin,line) && line.substr(0,25)=="j,words,minimum,maximum,d");
    cout<<"h,begin,end,period,full_cost,balanced,swaps_only,unique,dimension,swaps,saving,edges,witness\n";
    Graph g;
    int prev=0;
    for(int h=1;h<=last;++h) {
        assert(getline(cin,line));
        replace(line.begin(),line.end(),',',' ');
        istringstream f(line);
        int j,words,lo,hi;
        assert(f>>j>>words>>lo>>hi);
        assert(j==h-1 && words==g.N && prev+2<=lo+1);
        if(h>=first)g.analyze(h,prev+2,lo+1);
        if(h!=last)g.next();
        prev=hi;
    }
}
