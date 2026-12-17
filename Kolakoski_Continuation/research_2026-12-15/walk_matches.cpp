// Phase matches at distinct sites reached by one column of fair walks.
// c++ -O3 -std=c++17 -Wall -Wextra walk_matches.cpp -o walk_matches
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using U=std::uint64_t;
using V=std::vector<int>;
using Input=std::array<int,2>;
using Graph=std::vector<Input>;

// Low bit is the first color minus one. After digit d, flip the
// first bit i and move d times by digit i+1 on the shorter graph.
Graph make_graph(int m) {
    Graph p(1);
    for(int j=1;j<=m;++j) {
        Graph q(1<<j);
        for(int z=0;z<(1<<j);++z) {
            const int c=z&1,x=p[z>>1][c], y=p[x][c];
            q[z]={(x<<1)+(1-c),(y<<1)+(1-c)};
        }
        p.swap(q);
    }
    return p;
}

struct Profile {
    V gaps,paths,second;
    int one;
    Profile() :paths{1},second{2},one(1) {}
    Profile(const Profile &p,int c) {
        int t=c;
        for(int d:p.gaps) {
            gaps.push_back(3-t);
            if(d==2) gaps.push_back(t);
            t=3-t;
        }
        gaps.push_back(3-t);
        paths.push_back(p.paths[0]);
        for(int j=0;j<int(p.gaps.size());++j) {
            if(p.gaps[j]==1) paths.push_back(p.paths[j]+p.paths[j+1]);
            else {
                paths.push_back(p.paths[j]);
                paths.push_back(p.paths[j+1]);
            }
        }
        paths.push_back(p.paths.back());
        // The seed-1 shifted tile is a prefix of the seed-2 tile
        // from the first integration onwards.
        one=1;
        t=c;
        for(int i=0;i<int(p.second.size());i++) {
            second.push_back(3-t);
            if(p.second[i]==2) second.push_back(t);
            if(!p.gaps.empty() && i+1==p.one) one=int(second.size());
            t=3-t;
        }
        assert(0<one && one<=int(second.size()));
        assert(gaps.size()+1==paths.size() && second.size()<=paths.size());
        for(int j=0;j<std::min(int(second.size()),int(gaps.size()));++j)
            assert(second[j]==gaps[j]);
    }
};

// Each bucket is used once per suffix. A stamp avoids clearing the
// whole array for each start. Flipping either of the last two colors
// commutes with every transition, so one suffix per orbit is enough.
struct Bucket {int stamp=-1,count=0,weight=0;};

struct Totals {
    const int n,m;
    Graph g;
    std::vector<Bucket> track;
    U sites=0,tile_sites=0,tile_squares=0,diagonal=0;
    U pairs=0,tile_pairs=0;
    int best=0,peak_group=0;
    Totals(int n,int m) :n(n),m(m),g(make_graph(m)),track(1<<m) {}

    void add(int id,const Profile &p) {
        const int width=int(p.paths.size());
        const int l=p.one,k=int(p.second.size());
        sites+=width;
        tile_sites+=l+k;
        tile_squares+=U(l)*l+U(k)*k;
        int mass=0;
        for(int x:p.paths) {
            mass+=x;
            diagonal+=U(x)*x;
        }
        assert(mass==(1<<n));
        const int skip=std::min(2,m);
        for(int s=0;s<(1<<(m-skip));++s) {
            int z=s;
            const int stamp=(id<<(m-skip))|s;
            int a=0,b=0;
            for(int j=0;j<width;++j) {
                Bucket &q=track[z];
                if(q.stamp!=stamp) q={stamp,0,0};
                const int w=p.paths[j];
                a+=q.weight*w;
                b+=q.count*((j<l)+(j<k));
                ++q.count;
                q.weight+=w;
                if(q.count>peak_group) peak_group=q.count;
                if(j+1<width) z=g[z][p.gaps[j]-1];
            }
            // Factor two for ordered pairs and 2^skip for the suffix.
            pairs+=U(a)<<(1+skip);
            tile_pairs+=U(b)<<(1+skip);
            if(2*a>best) best=2*a;
        }
    }
    void visit(int d,int id,const Profile &p) {
        if(d==n) {add(id,p);return;}
        for(int c=1;c<=2;c++)
            visit(d+1,2*id+c-1,Profile(p,c));
    }
    void report(U expected) {
        visit(0,0,Profile());
        U p3=1;
        for(int j=0;j<n;++j) p3*=3;
        assert(diagonal==expected);
        assert(sites==2*p3-(1ULL<<n));
        assert(tile_sites==2*p3);
        assert((diagonal<<m)+pairs<=(1ULL<<(3*n+m)));
        assert(tile_pairs<=((tile_squares-tile_sites)<<m));
        std::printf("%d,%d,%lu,%lu,%lu,%lu,%lu,%lu,%d,%d\n",n,m,sites,tile_sites,
                    tile_squares,diagonal,pairs,tile_pairs,best,peak_group);
        std::fflush(stdout);
        std::fprintf(stderr,"depth %d colors %d CPU %.3f\n",n,m,double(std::clock())/CLOCKS_PER_SEC);
    }
};

int main(int argc,char **argv) {
    if(argc<2 || argc>3) return 2;
    const int stop=std::stoi(argv[1]);
    const int delta=argc==3?std::stoi(argv[2]):0;
    if(stop<1||stop>15||delta<0||stop+delta>16) return 2;
    std::puts("steps,colors,sites,tile_sites,tile_squares,coincident,distinct_paths,"
              "distinct_sites,max_distinct_paths,max_group");
    U a=1,b=0,c=0;
    for(int n=1;n<=stop;++n) {
        const U x=4*a+b,y=4*a+3*b+c,z=b+2*c;
        a=x;b=y;c=z;
        Totals(n,n+delta).report(a);
    }
}
