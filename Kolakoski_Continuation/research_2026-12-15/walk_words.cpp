// Forward-string detection of a site sampled by the boundary walk.
// c++ -std=c++17 -O3 walk_words.cpp -o walk_words
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

using U=std::uint64_t;
// Ceilings of (2000/1481)^h. Independently checked by the Python verifier.
constexpr U threshold[]={
    1, 2, 2, 3, 4, 5, 7, 9, 12, 15,
    21, 28, 37, 50, 68, 91, 123, 166, 224, 302,
    407, 550, 743, 1003, 1354, 1828, 2469, 3333, 4501, 6079,
    8209, 11085, 14970, 20215, 27300, 36866, 49785, 67232, 90793, 122610,
    165577, 223601, 301959
};

struct Counts {
    int first,second;  // the two previous letters, nearest first
    U v[3];           // arriving paths at distances 0,1,2 to the left

    Counts step(int color,int left) const {
        // The last three digits before the run, read backwards.
        // If first=second=1 we only need the first digit of the third run.
        int x=3-color;
        int y=first==1?color:x;
        int z=first==1 && second==2?color:first==2?color:x;
        Counts child{left?y:x,left?z:y,{0,0,0}};
        int len=0;
        for (int d=0;d<3;++d) {
            const int j=len-left;
            if (j>=0 && j<=2) child.v[j]+=v[d];
            if (j>=-1 && j<2) child.v[j+1]+=v[d];
            len+=d==0?first:second;
        }
        return child;
    }
};

struct Detector {
    std::array<Counts,4> a;
    Detector step(int color,int left) const {
        Detector t;
        for (int i=0;i<4;i++) t.a[i]=a[i].step(color,left);
        return t;
    }
    U score() const {
        U z=0;
        for (const Counts& t:a) z=std::max(z,t.v[0]);
        return z;
    }
};

struct Row {
    U slots=0,peak=0,score_sum=0,above=0;
    U support=0,marked=0,paths=0,marked_paths=0,path_peak=0;
    U heavy=0,heavy_paths=0;
    bool passed=false;

    void add(int h,U z,U w) {
        assert(z>=1 && z>=w);
        ++slots;
        peak=std::max(peak,z);
        score_sum+=z;
        above+=z>=threshold[h];
        if (!w) {passed=true;return;}
        assert(!passed);
        ++support;
        paths+=w;
        path_peak=std::max(path_peak,w);
        if(z>=threshold[h]) {++marked;marked_paths+=w;}
        if(w>=threshold[h]) {++heavy;heavy_paths+=w;}
    }
};

struct Search {
    bool all;
    int last;
    Row row[43];
    U next[43];
    Search(bool a,int n):all(a),last(n) {
        std::fill(next,next+43,U(2));
    }

    // Visit all shifted tile positions in order, or branch over both
    // orientations at every integration to count the entire code space.
    void visit(int h,U i,int seed,const Detector& t,const Counts& real) {
        row[h].add(h,t.score(),real.v[0]);
        if(h==last) return;
        U s=next[h];
        next[h]+=seed;
        for (int c=all?1:2-int(i&1); c<=int(all?2:2-(i&1)); ++c)
            for (int left=1;left>=2-seed;--left)
                visit(h+1,s-left,left?3-c:c,t.step(c,left),real.step(c,left));
    }

    void run() {
        Detector t;
        for (int j=0;j<4;++j) t.a[j]={1+(j&1),1+(j>>1),{1,1,1}};
        if (all) {
            for(int d=1;d<=2;++d) visit(0,1,d,t,{1,1,{0,0,0}});
        } else {
            // First three shifted tiles, in W. The actual starting site
            // is 1, so its distances to these three roots are 0,1,2.
            visit(0,1,2,t,{2,2,{1,0,0}});
            visit(0,2,1,t,{2,2,{0,1,0}});
            visit(0,3,1,t,{1,2,{0,0,1}});
        }
        std::printf("h,threshold,slots,peak,score_sum,above");
        if(!all) std::printf(",support,marked,paths,marked_paths,path_peak,heavy,heavy_paths");
        std::puts("");
        U slots=2;
        for(int h=0;h<=last;h++) {
            const Row& r=row[h];
            const U M=U(1)<<h;
            std::printf("%d,%lu,%lu,%lu,%lu,%lu",h,threshold[h],r.slots,r.peak,r.score_sum,r.above);
            if(all) {
                assert(r.slots==slots && r.score_sum<=24*M*M);
                slots*=3;
            } else {
                assert(r.paths==M && r.score_sum<=36*M);
                std::printf(",%lu,%lu,%lu,%lu,%lu,%lu,%lu",r.support,r.marked,r.paths,
                            r.marked_paths,r.path_peak,r.heavy,r.heavy_paths);
            }
            std::puts("");
        }
        std::fprintf(stderr,"height %d slots %lu CPU %.3f\n",last,row[last].slots,
                     double(std::clock())/CLOCKS_PER_SEC);
    }
};

int main(int argc,char** argv) {
    const bool all=argc==3 && std::string(argv[2])=="--all";
    if(argc!=2 && !all) return 2;
    int h=std::stoi(argv[1]);
    if(h<0 || h>(all?18:42)) return 2;
    Search(all,h).run();
}
