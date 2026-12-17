// Shortest unrestricted covering circle from left and right extension masks.
// Usage: cover_tree N [n1 n2 ...].  Default computes just length N.
// With N --check instead, audit one seven-line certificate on stdin.
// Keeps sparse checkpoints and regenerates the layers inside each block.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <numeric>
#include <queue>
#include <sstream>
#include <iostream>
#include <string_view>
#include <unordered_map>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using namespace std;
using Byte=uint8_t;
using U=uint32_t;
using Long=uint64_t;
using Masks=vector<Byte>;
using Counts=vector<U>;
struct Conflict { string center; int a,b; U index; };
struct Hole { U i; int a,b; };
using Holes=vector<Hole>;

// Minimal nonsmooth words form the tree of the two triples and all
// shortest guarded primitives. Only their middle words need tracking.
void forbid(const string& s,int n,vector<Conflict>& bad) {
    if(int(s.size())>n) return;
    bad.push_back({s.substr(1,s.size()-2),s.front()-'1',s.back()-'1',0});
    string w;
    int d=0;
    if(s.front()=='1') {w+='1';d=1;}
    for(char a:s) {w.append(a-'0',char('1'+d));d^=1;}
    if(s.back()=='1') w+=char('1'+d);
    if(w.size()>s.size() && int(w.size())<=n) {
        forbid(w,n,bad);
        for(char& c:w)c='1'+'2'-c;
        forbid(w,n,bad);
    }
}

// For each word w in lexicographic order, store its left mask L(w)
// and right mask R(w). The left mask of wb and the right mask of aw
// can be read off at w. Only the missing pairs need special treatment.
Masks advance_masks(const Masks& cur,U total,const Holes& holes) {
    Masks next(total,0);
    U first=0,second=total/2,k=0;
    size_t z=0;
    for(U i=0;i<cur.size();++i) {
        int left=cur[i]&3,right=cur[i]>>2;
        if(z<holes.size() && i==holes[z].i) {
            auto h=holes[z++];
            assert(left==3 && right==3);
            next[k++]|=h.b==0?3-(1<<h.a):3;
            next[k++]|=h.b==1?3-(1<<h.a):3;
            next[first++]|=(h.a==0?3-(1<<h.b):3)<<2;
            next[second++]|=(h.a==1?3-(1<<h.b):3)<<2;
        } else {
            next[k++]|=left;
            if(right==3) next[k++]|=left;
            if(left&1)next[first++]|=right<<2;
            if(left&2)next[second++]|=right<<2;
        }
    }
    assert(z==holes.size() && k==total && first==total/2 && second==total);
    return next;
}

Counts previous(const Masks& cur,const Counts& upper,Long& left_wins,Long& ties) {
    Counts lower(cur.size());
    U first=0,second=U(upper.size()/2),k=0;
    for(U i=0;i<cur.size();++i) {
        int left=cur[i]&3,right=cur[i]>>2;
        U a=0,b=upper[k++];
        if(left&1) a+=upper[first++];
        if(left&2) a+=upper[second++];
        if(right==3) b+=upper[k++];
        left_wins+=(a>b);
        ties+=(a==b);
        lower[i]=max(a,b);
    }
    assert(k==upper.size() && first==upper.size()/2 && second==upper.size());
    return lower;
}

struct Engine {
    const int length,width;
    vector<Masks> checkpoint;
    vector<U> sizes;
    vector<Holes> holes;
    explicit Engine(int n):length(n),width(max(1,int(__builtin_sqrt(double(n))/2))),
        checkpoint(n),sizes(n+1),holes(n) {
        vector<Conflict> bad;
        forbid("111",n,bad);
        forbid("222",n,bad);
        Masks cur{15};
        for(int j=0;j<n;++j) {
            sizes[j]=cur.size();
            if(j%width==0) checkpoint[j]=cur;
            vector<pair<U,size_t>> ids;
            for(size_t a=0;a<bad.size();++a) {
                auto& b=bad[a];
                if(int(b.center.size())==j) holes[j].push_back({b.index,b.a,b.b});
                if(int(b.center.size())>j) ids.emplace_back(b.index,a);
            }
            sort(holes[j].begin(),holes[j].end(),[](auto a,auto b){return a.i<b.i;});
            sort(ids.begin(),ids.end());
            size_t z=0;
            U total=0;
            for(U i=0;i<cur.size();++i) {
                U mask=cur[i]>>2;
                assert((cur[i]&3) && mask);
                while(z<ids.size() && ids[z].first==i) {
                    auto& b=bad[ids[z++].second];
                    int ch=b.center[j]-'1';
                    assert(mask&(1<<ch));
                    b.index=total+(ch && (mask&1));
                }
                total+=1+(mask==3);
            }
            assert(z==ids.size() && !(total&1));
            sizes[j+1]=total;
            if(j+1<n) cur=advance_masks(cur,total,holes[j]);
        }
        fprintf(stderr,"level %d, %u words, %zu forbidden, checkpoint stride %d, CPU %.3f\n",
                n,sizes[n],bad.size(),width,double(clock())/CLOCKS_PER_SEC);
    }
    void evaluate(int n) {
        assert(0<n && n<=length);
        Counts cost(sizes[n],1);
        Long wins=0,ties=0;
        for(int j=n;j>0;) {
            int a=((j-1)/width)*width;
            vector<Masks> rows(j-a);
            rows[0]=checkpoint[a];
            for(int b=a+1;b<j;++b)
                rows[b-a]=advance_masks(rows[b-1-a],sizes[b],holes[b-1]);
            while(j>a) {
                --j;
                cost=previous(rows[j-a],cost,wins,ties);
                rows[j-a].clear();
            }
        }
        assert(cost.size()==1 && cost[0]>=sizes[n]);
        assert(accumulate(sizes.begin(),sizes.begin()+n,Long(0))==2*wins+ties);
        printf("%d,%u,%u,%lu,%lu\n",n,sizes[n],cost[0],wins,ties);
        fflush(stdout);
    }
};

// Audit a supplied tape from cover_tours. A compressed prefix tree
// selects one candidate vertex for each restart. Every forced bit
// omitted by the tree is checked by reading a full predecessor path.
// Between restarts the de Bruijn graph advances deterministically.
using Ints=vector<int>;
struct Split {int offset,child[2];};
struct Proof {
    int n,m,V,E;
    vector<Split> trie;
    vector<array<int,2>> edge;
    Ints dest,prev,A,B;
    string last;
    const Engine& e;

    explicit Proof(const Engine& engine):n(engine.length),m(n-1),
        V(engine.sizes[m]),E(engine.sizes[n]),e(engine) {
        assert(n>=2);
        trie.reserve(V+1);
        trie.push_back({0,{0,0}});
        Ints slots(1,0);
        Masks masks{15};
        for(int j=0;j<m;++j) {
            Ints next;
            next.reserve(e.sizes[j+1]);
            assert(slots.size()==masks.size());
            for(size_t i=0;i<slots.size();++i) {
                int s=slots[i];
                if((masks[i]>>2)==3) {
                    int p=trie.size();
                    trie[s/2].child[s%2]=p;
                    next.push_back(2*p);
                    next.push_back(2*p+1);
                    trie.push_back({j,{0,0}});
                } else next.push_back(s);
            }
            if(j+1==m) {
                last.reserve(V);
                for(Byte c:masks) {
                    if(c&4) last.push_back('1');
                    if(c&8) last.push_back('2');
                }
            }
            slots.swap(next);
            masks=advance_masks(masks,e.sizes[j+1],e.holes[j]);
        }
        assert((int)trie.size()==V && (int)last.size()==V);
        edge.resize(V,{-1,-1});
        dest.resize(E);
        prev.resize(V,-1);
        int f=0,s=E/2,r=0;
        for(int i=0;i<V;++i) {
            trie[slots[i]/2].child[slots[i]%2]=~i;
            int c=masks[i];
            if(c&1) dest[f++]=i;
            if(c&2) dest[s++]=i;
            if(c&4) edge[i][0]=r++;
            if(c&8) edge[i][1]=r++;
            if((c&3)==3 && (c>>2)!=3)A.push_back(i);
            if((c&3)!=3 && (c>>2)==3)B.push_back(i);
        }
        assert(f==E/2 && s==E && r==E && A.size()==B.size());
        for(int i=0;i<V;++i)for(int d=0;d<2;++d) {
            int t=edge[i][d];
            if(t>=0) {
                assert(last[dest[t]]=='1'+d);
                prev[dest[t]]=i;
            }
        }
        assert(*min_element(prev.begin(),prev.end())>=0);
    }
    string label(int v) const {
        string w(m,'1');
        for(int i=m;i-->0;) {w[i]=last[v];v=prev[v];}
        return w;
    }
    int restart(const char* t) const {
        int p=trie[0].child[0];
        while(p>=0) p=trie[p].child[t[trie[p].offset]-'1'];
        int v=~p;
        for(int i=m;i-->0;) {
            if(t[i]!=last[v])return -1;
            v=prev[v];
        }
        return ~p;
    }
    int test(string w,bool line,bool local) const {
        assert(w.find_first_not_of("12")==string::npos);
        if(!line)w+=w.substr(0,m);
        Masks seen(E);
        int x=-1,extra=0;
        for(size_t i=0;i+m<w.size();++i) {
            if(x<0)x=restart(w.data()+i);
            int t=x<0?-1:edge[x][w[i+m]-'1'];
            if(t<0) {
                assert(!local);
                x=-1;
                ++extra;
            } else {x=dest[t];seen[t]=1;}
        }
        assert(*min_element(seen.begin(),seen.end())==1);
        return extra;
    }

    // Check the dual on the full graph without symmetry reduction.
    // Each edge must separately obey the potential inequality.
    pair<int,int> local_bound(const Ints& u,const Ints& v) const {
        if(u.empty())return {E,E+m};
        priority_queue<pair<int,int>> todo;
        Ints phi(V,1<<29);
        for(size_t t=0;t<A.size();++t)todo.emplace(u[t],A[t]);
        while(!todo.empty()) {
            auto [z,x]=todo.top();
            todo.pop();
            if(phi[x]<=-z)continue;
            phi[x]=-z;
            for(int k:edge[x])if(k>=0 && phi[dest[k]]>1-z)todo.emplace(z-1,dest[k]);
        }
        for(int x=0;x<V;++x) {
            assert(phi[x]<(1<<29));
            for(int k:edge[x])if(k>=0)assert(phi[dest[k]]<=phi[x]+1);
        }
        int total=E;
        for(size_t i=0;i<A.size();++i) {
            assert(phi[A[i]]<=-u[i] && phi[B[i]]>=v[i]);
            total+=u[i]+v[i];
        }
        return {total,total+m-*max_element(u.begin(),u.end())-*max_element(v.begin(),v.end())};
    }
    pair<int,int> free_bound() const {
        // Cost of an optimal perfect matching by the tree recurrence.
        Counts cost(E,1);
        Long a=0,b=0;
        for(int j=n;j>0;) {
            int p=((j-1)/e.width)*e.width;
            vector<Masks> layers(j-p);
            layers[0]=e.checkpoint[p];
            for(int k=p+1;k<j;++k)
                layers[k-p]=advance_masks(layers[k-1-p],e.sizes[k],e.holes[k-1]);
            while(j>p) {--j;cost=previous(layers[j-p],cost,a,b);}
        }
        // Greedy overlap, with opposite tie order.
        vector<string> src,dst;
        for(int x:A)src.push_back(label(x));
        for(int x:B)dst.push_back(label(x));
        Masks done(src.size()),used(dst.size());
        int total=E,drop=0;
        for(int d=1;d<=m;++d) {
            unordered_map<string_view,Ints> ids;
            for(int t=0;t<int(B.size());++t)if(!used[t])
                ids[string_view(dst[t]).substr(0,m-d)].push_back(t);
            for(int i=int(A.size());i-->0;)if(!done[i]) {
                auto it=ids.find(string_view(src[i]).substr(d));
                if(it==ids.end() || it->second.empty())continue;
                done[i]=1;
                used[it->second.back()]=1;
                it->second.pop_back();
                total+=d;
                drop=d;
            }
        }
        assert(count(done.begin(),done.end(),0)==0);
        assert(int(cost.at(0))==total);
        return {total,total+m-drop};
    }
    void audit() const {
        string line;
        getline(cin,line);
        int len,edges,k,free_len,local,open,smooth;
        assert(sscanf(line.c_str(),"%d,%d,%d,%d,%d,%d,%d",&len,&edges,&k,&free_len,&local,
                      &open,&smooth)==7);
        assert(n==len && E==edges && k==(int)A.size());
        Ints u(k),v(k);
        for(auto* a:{&u,&v}) {
            getline(cin,line);
            istringstream s(line);
            for(auto& x:*a)assert(s>>x);
            string z;
            assert(!(s>>z));
        }
        assert(local_bound(u,v)==make_pair(local,smooth));
        fprintf(stderr,"Verified local lower bounds, CPU %.3f\n",double(clock())/CLOCKS_PER_SEC);
        assert(free_bound()==make_pair(free_len,open));
        fprintf(stderr,"Tree and opposite tie order agree, CPU %.3f\n",double(clock())/CLOCKS_PER_SEC);
        int j=0;
        for(int z:{free_len,local,open,smooth}) {
            getline(cin,line);
            assert(int(line.size())==z);
            int r=test(move(line),j>=2,j%2);
            printf("%d,%d,%d,%d,%d,%d\n",n,E,j,z,E,r);
            fflush(stdout);
            ++j;
        }
        assert(!getline(cin,line));
    }
};
}

int main(int argc,char** argv) {
    if(argc<2)return 2;
    int n=stoi(argv[1]);
    if(n<1 || n>2500)return 2;
    Engine e(n);
    if(argc==3 && string(argv[2])=="--check") {
        puts("n,words,variant,sites,covered,extra_starts");
        Proof(e).audit();
        return 0;
    }
    puts("n,words,free_circle,left_strict,ties");
    if(argc==2) e.evaluate(n);
    for(int i=2;i<argc;++i)e.evaluate(stoi(argv[i]));
    fprintf(stderr,"CPU %.3f\n",double(clock())/CLOCKS_PER_SEC);
}
