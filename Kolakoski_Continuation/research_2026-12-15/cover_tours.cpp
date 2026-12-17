// Minimum lengths for containing every smooth n-word.
// Usage: cover_tours nmax [certificates.txt [nmin]]
// Exact integer calculations. The letters on the tape are 1 and 2.
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using namespace std;
using Vec=vector<int>;
using Adj=vector<array<int,2>>;
constexpr int inf=1<<28;

bool smooth(string w) {
    while (w.size()>1) {
        size_t i=0,k=0;
        while (i<w.size()) {
            size_t j=i+1;
            while(j<w.size() && w[j]==w[i]) ++j;
            if(j-i>2) return false;
            if(j-i==2 || (i && j<w.size())) w[k++]='0'+int(j-i);
            i=j;
        }
        w.resize(k);
    }
    return true;
}

struct Graph {
    vector<string> v;
    Adj adj;
    Vec in,out,head,A,B;
    int edges=0;
    Graph():v{""},adj{{{0,0}}},in{2},out{2},head{0},edges(2) {}
    int size() const {return (int)v.size();}
    int length() const {return (int)v.front().size();}
    char letter(int i,int j) const {
        return length()?v[adj[i][j]].back():char('1'+j);
    }
    // Vertices at the next order are precisely the current edges.
    // With a unique extension on either side, every pair is legal.
    explicit Graph(const Graph& g,int):adj(g.edges),in(g.edges),out(g.edges),head(g.edges) {
        v.reserve(g.edges);
        for(int i=0;i<g.size();++i) for(int j=0;j<g.out[i];++j) {
            int r=size();
            assert(r==g.head[i]+j);
            v.push_back(g.v[i]+g.letter(i,j));
            head[r]=edges;
            int t=g.adj[i][j];
            for(int d=0;d<g.out[t];++d) {
                if(g.in[t]==2 && g.out[t]==2 && !smooth(v.back()+g.letter(t,d))) continue;
                int s=g.head[t]+d;
                adj[r][out[r]++]=s;
                ++in[s];
                ++edges;
            }
        }
        assert(size()==g.edges && is_sorted(v.begin(),v.end()));
        for(int i=0;i<size();++i) {
            assert(in[i] && out[i] && in[i]<=2 && out[i]<=2);
            if(in[i]>out[i]) A.push_back(i);
            if(in[i]<out[i]) B.push_back(i);
        }
        assert(A.size()==B.size() && A.size()%2==0);
        int k=(int)A.size();
        for(int j=0;j<k;++j) {
            assert(A[j]+A[k-1-j]==size()-1);
            assert(B[j]+B[k-1-j]==size()-1);
        }
    }
};

// Each source supplies at most one extra path. The target numbers
// are indices in B. Open trails leave one source and target unused.
struct Links {
    Vec target;
    vector<string> append;
    explicit Links(int k):target(k,-1),append(k) {}
    int cost() const {
        int answer=0;
        for(auto& r:append) answer+=(int)r.size();
        return answer;
    }
    void add(int i,int j,string label) {
        assert(target[i]==-1 && j>=0 && !label.empty());
        target[i]=j;
        append[i]=move(label);
    }
    void erase(int i) {target[i]=-1;append[i].clear();}
};

string spell(const Graph& g,const Links& s,bool line) {
    int k=(int)g.A.size(),source=0,sink=0;
    Vec used(k),extra(g.size(),-1),out=g.out;
    for(int i=0;i<k;++i) {
        int t=s.target[i];
        if(t<0) {sink=g.A[i];continue;}
        assert(!used[t]);
        used[t]=1;
        extra[g.A[i]]=i;
        out[g.A[i]]++;
    }
    assert(count(used.begin(),used.end(),0)==int(line && k));
    for(int j=0;j<k;++j) if(!used[j]) source=g.B[j];
    // Keep one arc for each extra path, including a path whose
    // intermediate vertices may not be smooth.
    Vec trail{source},index;
    string w;
    w.reserve(g.edges+s.cost()+g.length());
    while(!trail.empty()) {
        int x=trail.back();
        if(out[x]) {
            int d=--out[x];
            index.push_back(d);
            trail.push_back(d<g.out[x]?g.adj[x][d]:g.B[s.target[extra[x]]]);
        } else {
            trail.pop_back();
            if(trail.empty()) break;
            if(w.empty()) assert(x==sink);
            int y=trail.back(),d=index.back();
            index.pop_back();
            if(d<g.out[y]) w+=g.letter(y,d);
            else {
                auto& a=s.append[extra[y]];
                w.append(a.rbegin(),a.rend());
            }
        }
    }
    assert((int)w.size()==g.edges+s.cost());
    if(line) w.append(g.v[source].rbegin(),g.v[source].rend());
    reverse(w.begin(),w.end());
    return w;
}

struct Free {
    Links ring,line;
    explicit Free(const Graph& g):ring(g.A.size()),line(g.A.size()) {
        int k=(int)g.A.size(),last=-1,m=g.length();
        Vec used(k);
        for(int d=1;d<=m;++d) {
            unordered_map<string_view,Vec> prefixes;
            for(int j=k-1;j>=0;--j) if(!used[j])
                prefixes[string_view(g.v[g.B[j]]).substr(0,m-d)].push_back(j);
            for(int i=0;i<k;++i) if(ring.target[i]<0) {
                auto p=prefixes.find(string_view(g.v[g.A[i]]).substr(d));
                if(p!=prefixes.end() && !p->second.empty()) {
                    int j=p->second.back();
                    p->second.pop_back();
                    used[j]=1;
                    ring.add(i,j,g.v[g.B[j]].substr(m-d));
                    last=i;
                }
            }
        }
        assert(count(used.begin(),used.end(),0)==0);
        line=ring;
        if(k) line.erase(last);
    }
};

// Hungarian assignment with row and column dual variables.
struct Plan {
    Vec col,u,v;
    explicit Plan(const vector<Vec>& cost) {
        int k=(int)cost.size();
        Vec a(k+1),b(k+1),p(k+1),via(k+1);
        for(int i=1;i<=k;++i) {
            p[0]=i;
            int j=0;
            Vec dist(k+1,inf);
            vector<char> seen(k+1);
            do {
                seen[j]=true;
                int now=p[j],delta=inf,next=-1;
                for(int t=1;t<=k;++t) if(!seen[t]) {
                    int slack=cost[now-1][t-1]-a[now]-b[t];
                    if(slack<dist[t]) {dist[t]=slack;via[t]=j;}
                    if(dist[t]<delta) {delta=dist[t];next=t;}
                }
                assert(next>0 && delta>=0);
                for(int t=0;t<=k;++t) {
                    if(seen[t]) {a[p[t]]+=delta;b[t]-=delta;}
                    else dist[t]-=delta;
                }
                j=next;
            } while(p[j]);
            do {
                int prev=via[j];
                p[j]=p[prev];
                j=prev;
            } while(j);
        }
        col.resize(k);
        for(int j=1;j<=k;++j) col[p[j]-1]=j-1;
        u.assign(a.begin()+1,a.end());
        v.assign(b.begin()+1,b.end());
        for(int i=0;i<k;++i) {
            assert(u[i]+v[col[i]]==cost[i][col[i]]);
            for(int j=0;j<k;++j) assert(u[i]+v[j]<=cost[i][j]);
        }
    }

    // Column j=col[i] is matched to row i. The length along an
    // alternating path is its total slack, with initial cost -v[j].
    Vec drop(const vector<Vec>& cost) {
        int k=(int)col.size();
        if(!k) return {};
        Vec d(k),from(k,-1);
        vector<char> seen(k);
        for(int i=0;i<k;++i) d[i]=-v[col[i]];
        for(int t=0;t<k;++t) {
            int i=-1;
            for(int j=0;j<k;++j)
                if(!seen[j] && (i==-1 || d[j]<d[i])) i=j;
            seen[i]=true;
            for(int j=0;j<k;++j) if(!seen[j]) {
                int y=d[i]+cost[i][col[j]]-u[i]-v[col[j]];
                if(d[j]>y) {d[j]=y;from[j]=i;}
            }
        }
        for(int i=0;i<k;++i) {u[i]-=d[i];v[col[i]]+=d[i];}
        assert(*max_element(v.begin(),v.end())==0);
        Vec path;
        int t=int(max_element(u.begin(),u.end())-u.begin());
        for(;t!=-1;t=from[t]) path.push_back(t);
        reverse(path.begin(),path.end());
        assert(v[col[path.front()]]==0);
        for(int i=0;i<k;++i) for(int j=0;j<k;++j) assert(u[i]+v[j]<=cost[i][j]);
        return path;
    }
};

// A second construction for a single, possibly much larger, order.
// Avoid every minimal forbidden word by failure links. For each word
// maintain in parallel the automaton states with 1 or 2 prepended.
struct Avoid {
    struct Node {int edge[2]{},fail=0;};
    vector<Node> trie{1};
    void add(const string& s,int n) {
        int p=0;
        for(size_t j=0;j<s.size();++j) {
            int d=s[j]-'1';
            int t=trie[p].edge[d];
            if(j+1==s.size()) {assert(!t);trie[p].edge[d]=-1;}
            else {
                if(!t) {
                    t=int(trie.size());
                    trie[p].edge[d]=t;
                    trie.emplace_back();
                }
                assert(t>0);
                p=t;
            }
        }
        string u;
        int d=0;
        if(s.front()=='1') {u+='1';d=1;}
        for(char c:s) {u.append(c-'0',char('1'+d));d^=1;}
        if(s.back()=='1')u+=char('1'+d);
        assert(u.size()>s.size());
        if(int(u.size())<=n) {
            add(u,n);
            for(auto& c:u)c='1'+'2'-c;
            add(u,n);
        }
    }
    explicit Avoid(int n) {
        add("111",n);
        add("222",n);
        Vec queue{0};
        for(size_t i=0;i<queue.size();++i) {
            int p=queue[i];
            for(int d=0;d<2;++d) {
                int v=trie[p].edge[d];
                int z=p?trie[trie[p].fail].edge[d]:0;
                if(!v) trie[p].edge[d]=z;
                if(v>0) {
                    assert(z>=0);
                    trie[v].fail=z;
                    queue.push_back(v);
                }
            }
        }
        assert(queue.size()==trie.size());
    }
    int step(int x,int d) const {return x<0?-1:trie[x].edge[d];}
};
Graph single(int n) {
    assert(n>=3);
    Avoid a(n);
    struct State {int f,l,r,last;};
    vector<State> cur{{0,a.step(0,0),a.step(0,1),0}},next;
    for(int j=0;j<n-1;++j) {
        next.clear();
        next.reserve(cur.size()+cur.size()/16+256);
        for(auto s:cur) for(int d=0;d<2;++d) {
            int b=a.step(s.f,d);
            if(b>=0) next.push_back({b,a.step(s.l,d),a.step(s.r,d),d});
        }
        cur.swap(next);
    }
    int count=int(cur.size());
    Graph g;
    g.adj.resize(count);
    g.v.resize(count);
    g.out.resize(count);
    g.in.resize(count);
    g.head.resize(count);
    g.edges=0;
    Vec targets[2];
    for(int i=0;i<count;++i) {
        auto s=cur[i];
        g.in[i]=(s.l>=0)+(s.r>=0);
        g.out[i]=(a.step(s.f,0)>=0)+(a.step(s.f,1)>=0);
        g.head[i]=g.edges;
        g.edges+=g.out[i];
        if(s.l>=0) targets[0].push_back(i);
        if(s.r>=0) targets[1].push_back(i);
        assert(g.in[i] && g.out[i]);
        if(g.in[i]>g.out[i])g.A.push_back(i);
        if(g.in[i]<g.out[i])g.B.push_back(i);
    }
    assert(g.A.size()==g.B.size() && g.A.size()%2==0);
    assert(int(targets[0].size())==g.edges/2 && targets[0].size()==targets[1].size());
    Vec prev(count,-1);
    for(int i=0;i<count;++i) for(int j=0;j<g.out[i];++j) {
        int rank=g.head[i]+j;
        int y=targets[rank>=g.edges/2][rank%(g.edges/2)];
        g.adj[i][j]=y;
        prev[y]=i;
    }
    for(int i=0;i<count;++i) {
        // Long labels are needed only at endpoints of extra paths,
        // plus vertex zero for a balanced open tour.
        int m=(g.in[i]!=g.out[i] || !i)?n-1:1;
        int x=i;
        g.v[i].resize(m);
        while(m) {assert(x>=0);g.v[i][--m]=char('1'+cur[x].last);x=prev[x];}
    }
    cerr<<"Independent graph, "<<count<<" vertices, "<<g.A.size()<<" sources, CPU "
        <<double(clock())/CLOCKS_PER_SEC<<endl;
    return g;
}

// Compress the segments with unique incoming and outgoing edges.
// Run integer shortest paths on this graph for each complement pair.
struct Branch {
    struct Arc {int head,weight;};
    vector<array<Arc,2>> adj;
    Vec rank,out;
    explicit Branch(const Graph& g):rank(g.size(),-1) {
        for(int i=0;i<g.size();++i) if(g.in[i]==2 || g.out[i]==2) {
            rank[i]=int(out.size());
            out.push_back(g.out[i]);
        }
        adj.resize(out.size());
        int used=0;
        for(int i=0;i<g.size();++i) if(rank[i]>=0) for(int j=0;j<g.out[i];++j) {
            int x=g.adj[i][j],steps=1;
            while(rank[x]<0) {x=g.adj[x][0];++steps;}
            used+=steps;
            adj[rank[i]][j]={rank[x],steps};
        }
        assert(used==g.edges);
    }
    Vec search(int source) const {
        Vec d(out.size(),inf);
        int s=rank[source];
        d[s]=0;
        vector<Vec> bucket(1);
        bucket[0].push_back(s);
        for(int t=0;t<(int)bucket.size();++t) {
            for(size_t i=0;i<bucket[t].size();++i) {
                int x=bucket[t][i];
                if(d[x]<t)continue;
                for(int j=0;j<out[x];++j) {
                    auto a=adj[x][j];
                    int v=t+a.weight;
                    if(d[a.head]>v) {
                        d[a.head]=v;
                        if(v>=(int)bucket.size())bucket.resize(max((int)bucket.size()*2,v+1));
                        bucket[v].push_back(a.head);
                    }
                }
            }
        }
        return d;
    }
};

struct Paths {
    Vec q,d,pred;
    const Graph& g;
    explicit Paths(const Graph& graph):q(graph.size()),d(graph.size()),pred(graph.size()),g(graph) {}
    void search(int a,int stop=-1) {
        fill(d.begin(),d.end(),-1);
        int tail=1;
        q[0]=a;
        d[a]=0;
        for(int p=0;p<tail;++p) {
            int x=q[p];
            if(x==stop) return;
            for(int j=0;j<g.out[x];++j) {
                int y=g.adj[x][j];
                if(d[y]>=0) continue;
                d[y]=d[x]+1;
                pred[y]=x;
                q[tail++]=y;
            }
        }
        assert(tail==g.size());
    }
    string path(int x,int y) {
        search(x,y);
        string a;
        for(int t=y;t!=x;t=pred[t]) a+=g.v[t].back();
        reverse(a.begin(),a.end());
        return a;
    }
};

struct Local {
    Links ring,line;
    Vec u,v;
    explicit Local(const Graph& g):ring(g.A.size()),line(g.A.size()) {
        int k=(int)g.A.size(),l=k/2;
        if(!l) return;
        Paths bfs(g);
        vector<Vec> cost(l,Vec(l)),flip(l,Vec(l));
        bool small=g.size()<=18000;
        Branch branches(g);
        for(int i=0;i<l;++i) {
            Vec z;
            if(small)bfs.search(g.A[i]);
            else z=branches.search(g.A[i]);
            auto dist=[&](int j) {
                int x=g.B[j];
                return small?bfs.d[x]:z[branches.rank[x]];
            };
            for(int j=0;j<l;++j) {
                int a=dist(j),b=dist(k-j-1);
                assert(a>0 && b>0 && a<inf && b<inf);
                cost[i][j]=min(a,b);
                flip[i][j]=int(b<a);
            }
        }
        Plan opt(cost);
        Vec path=opt.drop(cost);
        for(int i=0;i<k;++i) {
            int r=min(i,k-1-i);
            u.push_back(opt.u[r]);
            v.push_back(opt.v[r]);
        }
        for(int i=0;i<l;++i) {
            int j=opt.col[i],t=flip[i][j]?k-1-j:j;
            string a=bfs.path(g.A[i],g.B[t]);
            assert((int)a.size()==cost[i][j]);
            ring.add(i,t,a);
            for(char& c:a) c='1'+'2'-c;
            ring.add(k-1-i,k-1-t,a);
        }
        assert(ring.cost()==accumulate(u.begin(),u.end(),0)+accumulate(v.begin(),v.end(),0));
        line=ring;
        // Lift the alternating path in the complement quotient.
        int a=path.front();
        for(size_t p=0;p<path.size();++p) {
            line.erase(a);
            if(p+1==path.size()) break;
            int r=path[p],s=path[p+1],j=opt.col[s];
            int t=((a!=r)^flip[r][j])?k-1-j:j;
            line.add(a,t,bfs.path(g.A[a],g.B[t]));
            a=(ring.target[s]==t)?s:k-1-s;
            assert(ring.target[a]==t);
        }
        assert(line.cost()==ring.cost()-*max_element(u.begin(),u.end()));
    }
};

void writevec(ostream& f,const Vec& a) {
    for(size_t i=0;i<a.size();++i) f<<(i?" ":"")<<a[i];
    f<<'\n';
}

void run(const Graph& g,ofstream& file) {
    Free a(g);
    Local b(g);
    int n=g.length()+1;
    string s=to_string(n)+","+to_string(g.edges)+","+to_string(g.A.size());
    for(bool line:{false,true}) for(auto* x:line?array<Links*,2>{&a.line,&b.line}:array<Links*,2>{&a.ring,&b.ring})
        s+=","+to_string(g.edges+x->cost()+(line?n-1:0));
    cout<<s<<endl;
    if(file.is_open()) {
        file<<s<<'\n';
        writevec(file,b.u);
        writevec(file,b.v);
        file<<spell(g,a.ring,false)<<'\n'<<spell(g,b.ring,false)<<'\n';
        file<<spell(g,a.line,true)<<'\n'<<spell(g,b.line,true)<<'\n';
        file.flush();
        assert(file.good());
    }
}
}

int main(int argc,char** argv) {
    if(argc<2 || argc>4) return 2;
    int last=stoi(argv[1]),first=argc>=4?stoi(argv[3]):1;
    if(first<1 || first>last || last>1050 || (last>400 && first!=last)) return 2;
    ofstream file;
    if(argc>=3) {file.open(argv[2]);assert(file.is_open());}
    Graph g;
    cout<<"n,words,imbalances,free_circle,smooth_circle,free_line,smooth_line\n";
    if(first==last && first>=3) {
        run(single(last),file);
        return 0;
    }
    for(int n=1;n<=last;++n) {
        if(n>=first) run(g,file);
        if(n%10==0) cerr<<"n="<<n<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
        if(n<last) g=Graph(g,0);
    }
}
