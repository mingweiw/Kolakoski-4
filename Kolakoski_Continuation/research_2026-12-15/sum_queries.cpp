// Evaluate S(x) = sum of W[0:x] for increasing targets x.
// Before a query use a paired checkpoint at t, giving both S^h(t)
// and S^(h+1)(t). Input: x,h,t,start,image,phase (including h+1 colors).
// ./sum_queries 22 <queries.csv >answers.csv
// ./sum_queries 22 17 --powers 9007199254740992 32.cuts 33.cuts
// The second form starts at powers of two and twice powers of three.
// Each answer not past the cutoff becomes a new query.
// Replace --powers by --trajectories to request x,shift,steps on stdin.
// Each row follows x -> S(x)+shift for at most that many steps.
#include "sum_index.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <map>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This calculation needs assertions.
#endif

namespace {
using namespace kola;
// In this mode the target is a *driver ordinal*, and one checkpoint
// suffices to evaluate its cut and key. Checkpoints may be repeated.
int orbits(Decoder& read,Jump& word) {
    char header[256];
    assert(std::fgets(header,sizeof(header),stdin));
    assert(std::string(header)=="ordinal,height,checkpoint,position,phase\n");
    std::puts("ordinal,height,position,key");
    u64 count=0,t=0,start=0,enter=0,at=0,pos=0,phase=0;
    int depth=0;
    for (;;) {
        u64 n,a,x,p;
        int h;
        const int rc=std::scanf("%lu,%d,%lu,%lu,%lu",&n,&h,&a,&x,&p);
        if (rc==EOF) break;
        assert(rc==5 && a<=n && n-a<=32768 && (!count || n>at));
        assert(h>=1 && h<=38 && (!depth || depth==h));
        depth=h;
        assert(!(p&1) && p<(2ull<<h) && ((p>>1)&1)==1-(a&1));
        if (!count || a!=t) {
            assert(!count || (t<a && at<=a && pos<=x));
            at=t=a;
            pos=start=x;
            phase=enter=p;
        } else assert(start==x && enter==p);
        while (at<n) {
            auto r=read.step(h,phase|word.get(at));
            pos+=r.first;
            phase=r.second;
            ++at;
        }
        assert(((phase>>1)&1)==1-(n&1));
        std::printf("%lu,%d,%lu,%lu\n",n,h,pos,phase|word.get(n));
        ++count;
    }
    assert(count);
    std::fprintf(stderr,"%lu cut positions, CPU %.2fs\n",count,double(std::clock())/CLOCKS_PER_SEC);
    return 0;
}
} // namespace

int main(int argc,char** argv) {
    if (argc<2 || (argc>4 && argc!=7)) return 2;
    Decoder decoder(std::stoi(argv[1]));
    Jump word(argc>=3?std::stoi(argv[2]):16);
    if (argc==4) {
        if (std::string(argv[3])!="--cuts") return 2;
        return orbits(decoder,word);
    }
    char header[256];
    const bool adaptive=argc==7;
    const bool tracks=adaptive && std::string(argv[3])=="--trajectories";
    u64 cap=0;
    std::map<u64,std::array<int,3>> todo;
    std::array<int,3> current{};
    FILE *first=nullptr,*second=nullptr;
    if (adaptive) {
        if (!tracks && std::string(argv[3])!="--powers") return 2;
        cap=std::stoull(argv[4]);
        assert(cap>0 && cap<=size_at(36));
        if (!tracks) {
            for (u64 x=1;x<=cap;x*=2) todo[x][1]=1;
            for (u64 x=2;x<=cap;x*=3) todo[x][1]=1;
        } else {
            assert(std::fgets(header,sizeof(header),stdin));
            assert(std::string(header)=="x,shift,steps\n");
            u64 x;
            int s,n;
            for (;;) {
                int rc=std::scanf("%lu,%d,%d",&x,&s,&n);
                if (rc==EOF) break;
                assert(rc==3 && x && x<=cap && s>=-1 && s<=1 && n>0);
                todo[x][s+1]=std::max(n,todo[x][s+1]);
            }
        }
        first=std::fopen(argv[5],"r");
        second=std::fopen(argv[6],"r");
        for (auto f:{first,second}) {
            assert(f && std::fgets(header,sizeof(header),f));
            assert(std::string(header)=="height,ordinal,position,phase\n");
        }
    } else {
        assert(std::fgets(header,sizeof(header),stdin));
        assert(std::string(header)=="x,h,t,start,image,phase\n");
    }
    u64 x=0,t=0,u=0,v=0,p=0;
    int nh=-1;
    u64 nt=0,nu=0,nv=0,np=0;
    int h=-1,depth=-1;
    u64 previous=0,ordinal=0,start=0,image=0,phase=0;
    u64 prior_t=~u64(0),prior_u=0,prior_v=0,prior_p=0;
    u64 count=0,groups=0,tiles=0;
    std::puts(adaptive?"x,Sx,h,t,start,image,phase":"x,Sx");
    for (;;) {
        if (adaptive) {
            if (todo.empty()) break;
            x=todo.begin()->first;
            current=todo.begin()->second;
            todo.erase(todo.begin());
            while (nh<0 || nu<=x) {
                h=nh; t=nt; u=nu; v=nv; p=np;
                int top;
                u64 key,phase0;
                assert(std::fscanf(first,"%d,%lu,%lu,%lu",&nh,&nt,&nu,&phase0)==4);
                assert(std::fscanf(second,"%d,%lu,%lu,%lu",&top,&key,&nv,&np)==4);
                assert(1<=nh && nh<=38 && nh+1==top && nt==key);
                assert((np&((2ull<<nh)-1))==phase0 && np<(4ull<<nh));
                if (h<0) assert(!nt && !nu && !nv);
                else assert(h==nh && t<nt && nt-t<=32768 && u<nu && v<nv);
            }
        } else {
            int rc=std::scanf("%lu,%d,%lu,%lu,%lu,%lu",&x,&h,&t,&u,&v,&p);
            if (rc==EOF) break;
            assert(rc==6);
        }
        assert(!count || previous<x);
        if (depth==-1) depth=h;
        assert(depth==h && 1<=h && h<=38 && u<=x && v>=u && v<=2*u);
        assert((p&1)==0 && p<(4ull<<h) && ((p>>1)&1)==1-(t&1));
        assert(((p>>(h+1))&1)==1-(u&1));
        if (t!=prior_t) {
            assert(!count || (prior_t<t && ordinal<=t && start<=u && image<=v));
            prior_t=ordinal=t;
            prior_u=start=u;
            prior_v=image=v;
            prior_p=phase=p;
            ++groups;
        } else {
            assert(u==prior_u && v==prior_v && p==prior_p);
        }
        u64 result=image;
        while (x>start) {
            assert(ordinal-t<=32768);
            const u64 key=phase|word.get(ordinal);
            const auto a=decoder.whole(h,key);
            assert(a.length<=a.sum && a.sum<=2*a.length);
            if (x<start+a.length) {
                result=image+decoder.rank(h,key,x-start);
                break;
            }
            ++ordinal;
            ++tiles;
            start+=a.length;
            result=image+=a.sum;
            phase=a.next;
            assert(((phase>>(h+1))&1)==1-(start&1));
        }
        if (adaptive) {
            assert(x<result && result<=2*x && x<nu && result<nv);
            std::printf("%lu,%lu,%d,%lu,%lu,%lu,%lu\n",x,result,h,t,u,v,p);
            if (!tracks) {
                if (result<=cap) todo[result][1]=1;
            } else for (int i=0;i<3;++i) if (current[i]>1) {
                u64 y=result+i-1;
                if (y>x && y<=cap) todo[y][i]=std::max(current[i]-1,todo[y][i]);
            }
        } else std::printf("%lu,%lu\n",x,result);
        previous=x;
        ++count;
    }
    assert(count);
    if (adaptive) {std::fclose(first);std::fclose(second);}
    std::fprintf(stderr,"%lu sums, %lu checkpoints, %lu complete tiles, CPU %.2fs\n",
                 count,groups,tiles,double(std::clock())/CLOCKS_PER_SEC);
}
