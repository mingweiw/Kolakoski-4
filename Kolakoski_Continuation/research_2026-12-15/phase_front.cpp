// Find all phase coincidences before a driver cutoff, and continue just
// those coincident positions to greater heights using the cut directory.
// phase_front base H count depth INDEX [main_bits] >front.txt
// phase_front extend last depth INDEX front.txt >pairs.csv
#include "directory.hpp"
#include "two_flips.hpp"
#include <array>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <tuple>
#ifdef NDEBUG
#error Assertions are required.
#endif

namespace {
using namespace kola;
using namespace kola::directory;
double cpu() {return double(std::clock())/CLOCKS_PER_SEC;}
u64 mask(int n) {return (2ull<<n)-2;}
struct Packet {
    u32 out;
    Buffer digits;
};
struct Deck {
    std::vector<Packet> v;
    explicit Deck(int m) {
        if (m<0 || m>13) throw std::invalid_argument("choose a table within 13 levels");
        for (u32 k=0;k<(2u<<m);++k) {
            Packet x{0,Buffer{Byte(k&1)}};
            for (int j=1;j<=m;++j) {
                u32 c=(k>>j)&1;
                Buffer out;
                out.reserve(2*x.digits.size());
                for (auto a:x.digits) {
                    out.push_back(c);
                    if (a) out.push_back(c);
                    c^=1;
                }
                x.out|=c<<j;
                x.digits.swap(out);
            }
            assert(x.digits.size()<65536);
            v.push_back(std::move(x));
        }
    }
};

struct Task {
    u64 begin,end,image,phase;
    std::size_t cursor=0;
};
struct Active {
    u64 at=0, end=0, x=0;
    u32 lo=0, hi=0;
    std::size_t id=0,cursor=0;
    const Byte *data=nullptr,*last=nullptr;
    Buffer driver;
    u64 phase(int m) const {return (u64(hi)<<m)|lo;}
};
struct Point {u64 p,phase,q=0,x=0;};
struct Front {
    static constexpr int lanes=24;
    Index idx;
    Dictionary tab;
    int d;
    Front(const char* file,int depth):idx(file,std::min(19,depth)),tab(depth),d(depth) {
        if (d>idx.h || d<1 || d<idx.h-13) throw std::invalid_argument("invalid directory depth");
    }
    // At p combine a short phase at p with the directory phase at its image.
    Task start(u64 p,u64 end,int H) {
        u64 t=p,f=0;
        for (int j=0;j<H-idx.h;++j) {
            if (t>idx.top) throw std::out_of_range("driver too short");
            f|=(1-t%2)<<(1+j);
            t=idx.rank_small(t);
        }
        if (t>idx.top) throw std::out_of_range("driver too short");
        auto it=std::upper_bound(idx.table.begin(),idx.table.end(),t,
                             [](u64 a,const Cut& b){return a<b.t;});
        Cut e=*--it;
        for (Byte b:idx.driver(e.t,t)) {
            auto z=idx.dec.step(idx.h,e.phase|b);
            e.x+=z.first; e.phase=z.second;
        }
        f|=e.phase<<(H-idx.h);
        assert((f&3)==2*(1-p%2));
        return {p,end,e.x,f};
    }
    // Walk independent stretches. One iteration advances one letter of
    // the intermediate row in every active stretch. A packet can end
    // at a different time in each lane.
    template<class Input,class Emit,class Close>
    void scan(int H,const std::vector<Task>& todo,Input input,Emit emit,Close finish) {
        const int m=H-d;
        Deck deck(m);
        std::size_t used=0;
        std::array<Active,lanes> a;
        int active=0;
        auto restart=[&](int k) {
            auto& l=a[k];
            while (used<todo.size()) {
                l.id=used++;
                auto v=todo[l.id];
                assert(v.end>=v.begin);
                l.at=v.begin;l.end=v.end;
                l.x=v.image;l.cursor=v.cursor;
                l.lo=v.phase&mask(m);l.hi=v.phase>>m&mask(d);
                assert(l.phase(m)==v.phase);
                input(l);
                assert(l.driver.size()==l.end-l.at);
                if (l.at<l.end) return true;
                finish(l,m);
            }
            return false;
        };
        auto refill=[&](Active& z) {
            const auto& t=todo[z.id];
            assert(z.at<z.end);
            const Byte b=z.driver[z.at-t.begin];
            emit(z,m,b);
            const auto& card=deck.v[z.lo|b];
            z.lo=card.out;
            z.data=card.digits.data();
            z.last=z.data+card.digits.size();
            ++z.at;
        };
        while (active<lanes && restart(active)) {
            refill(a[active]);++active;
        }
        u64 steps=0;
        while (active) {
            for (int i=0;i<active;++i) tab.prepare(a[i].hi|*a[i].data);
            steps+=active;
            for (int i=active-1;i>=0;--i) {
                auto& z=a[i];
                auto e=tab.get(z.hi|*z.data++);
                z.x+=e.length;z.hi=e.next;
                if (z.data!=z.last) continue;
                if (z.at==z.end) {
                    finish(z,m);
                    if (!restart(i)) {
                        --active;
                        if (i!=active) z=std::move(a[active]);
                        continue;
                    }
                }
                refill(z);
            }
            if ((steps>>30)!=((steps-active)>>30))
                std::cerr<<"transitions "<<steps<<", CPU "<<cpu()<<"\n";
        }
        std::cerr<<"finished "<<steps<<" transitions, CPU "<<cpu()<<"\n";
    }

    void base(int h,u64 count,int bits) {
        if (h<idx.h || h>d+13 || h>49 || count<2 || count>(1ull<<32))
            throw std::invalid_argument("invalid height or count");
        std::vector<Task> task;
        for (int k=0;k<lanes;++k) {
            u64 p=count*k/lanes, q=count*(k+1)/lanes;
            if (p<q) task.push_back(start(p,q,h));
        }
        Task end=start(count,count,h);
        Driver word;
        if (!bits) {
            bits=h;
            while (bits>2 && count>(1ull<<(65-bits))) --bits;
        }
        if (bits<2 || bits>h || bits<h-8 || count>(1ull<<(65-bits)))
            throw std::invalid_argument("cannot pack this phase and ordinal");
        const int shift=64-bits;
        std::vector<u64> v(count);
        // If the complete key and the half-ordinal do not fit together
        // in 64 bits, save the remaining colors by driver position.
        Buffer more(bits==h?0:count);
        scan(h,task,[&](Active& z) {
            z.driver.clear();z.driver.reserve(z.end-z.at);
            for (u64 p=z.at;p<z.end;++p) z.driver.push_back(word[p]);
        },[&](Active& z,int m,Byte) {
            const u64 f=z.phase(m);
            assert((f&3)==2*(1-z.at%2));
            // The low phase bit already determines the ordinal parity.
            v[z.at]=((f>>1)<<shift)|(z.at>>1);
            if (!more.empty()) more[z.at]=Byte(f>>(bits+1));
        },[&](Active& z,int m) {
            const auto& nx=z.id+1==task.size()?end:task[z.id+1];
            assert(z.at==nx.begin && z.x==nx.image && z.phase(m)==nx.phase);
        });
        std::sort(v.begin(),v.end());
        std::cout<<h<<" "<<count<<" "<<end.image<<" "<<end.phase<<"\n";
        u64 pairs=0,kept=0,first=count;
        std::vector<std::pair<Byte,u64>> bucket;
        for (u64 i=0,j;i<count;i=j) {
            for (j=i+1;j<count && (v[j]>>shift)==(v[i]>>shift);++j) {}
            if (j==i+1) continue;
            const u64 b=v[i]>>shift;
            bucket.clear();
            for (u64 k=i;k<j;++k) {
                u64 p=2*(v[k]&((1ull<<shift)-1))+1-(b&1);
                assert(p<count);
                bucket.emplace_back(more.empty()?0:more[p],p);
            }
            if (!more.empty()) std::sort(bucket.begin(),bucket.end());
            for (u64 a=0,c;a<bucket.size();a=c) {
                const u64 tag=bucket[a].first;
                for (c=a+1;c<bucket.size() && bucket[c].first==tag;++c) {}
                if (c==a+1) continue;
                pairs+=(c-a)*(c-a-1)/2;
                kept+=c-a;
                first=std::min(first,bucket[a+1].second);
                const u64 phase=((tag<<bits)|b)<<1;
                for (u64 k=a;k<c;++k)
                    std::cout<<bucket[k].second<<" "<<phase<<"\n";
            }
        }
        std::cerr<<"height "<<h<<", first "<<first<<", kept "<<kept
                 <<", pairs "<<pairs<<", CPU "<<cpu()<<"\n";
        std::cout<<"end "<<kept<<" "<<pairs<<"\n";
        if (!std::cout) throw std::runtime_error("failed writing base stream");
    }

    // q=S^(h-idx.h)(p). Each query needs just one interval, and
    // several queries in the same interval share the whole traversal.
    void project(int h,std::vector<Point>& v) {
        std::sort(v.begin(),v.end(),[](const Point& a,const Point& b){return a.p<b.p;});
        std::vector<Task> todo;
        std::size_t prev=idx.table.size();
        for (std::size_t i=0;i<v.size();++i) {
            const auto& a=v[i];
            assert(a.q<=idx.top && (!i || (v[i-1].p<a.p && v[i-1].q<a.q)));
            auto it=std::upper_bound(idx.table.begin(),idx.table.end(),a.q,
                                  [](u64 t,const Cut& c){return t<c.t;});
            const auto& e=*--it;
            auto n=std::size_t(it-idx.table.begin());
            if (n!=prev) todo.push_back({e.t,a.q,e.x,e.phase,i});
            else todo.back().end=a.q;
            prev=n;
        }
        auto query=[&](Active& z,int m) {
            if (z.cursor<v.size() && v[z.cursor].q==z.at) {
                auto& a=v[z.cursor++];
                assert(z.phase(m)==((a.phase>>(h-idx.h))&mask(idx.h)));
                a.x=z.x;
            }
        };
        scan(idx.h,todo,[&](Active& z){z.driver=idx.driver(z.at,z.end);},
             [&](Active& z,int m,Byte){query(z,m);},
             [&](Active& z,int m){query(z,m);assert(v[z.cursor-1].q==z.end);});
    }

    u64 lift(u64 p,int k) {
        while (k-- && p<=idx.top) p=idx.rank_small(p);
        return p;
    }
    u64 prefix(u64 limit,int k) {
        if (lift(limit-1,k)<=idx.top) return limit;
        u64 lo=0,hi=limit-1;
        while (lo+1<hi) {
            u64 mid=(lo+hi)/2;
            if (lift(mid,k)<=idx.top) lo=mid;else hi=mid;
        }
        return hi;
    }
    void extend(int last,const char* path) {
        int first;
        u64 count,image,f,p,n,pairs;
        std::ifstream input(path);
        if (!(input>>first>>count>>image>>f) || first<idx.h || first>d+13 ||
             first>last || last>61 || count<2) throw std::runtime_error("bad input");
        auto end=start(count,count,first);
        assert(end.image==image && end.phase==f);
        std::vector<Point> v;
        std::string tag,extra;
        while ((input>>std::ws) && input.peek()!='e') {
            if (!(input>>p>>f) || p>=count || (f&~mask(first)) || (f&3)!=2*(1-p%2))
                throw std::runtime_error("bad point");
            v.push_back({p,f,lift(p,first-idx.h),0});
        }
        if (!(input>>tag>>n>>pairs) || tag!="end" || n!=v.size() || (input>>extra))
            throw std::runtime_error("bad end");
        std::cout<<"h,t,p,seed_t,seed_p,phase,cut_t,cut_p\n";
        Driver w;
        for (int h=first;h<=last;++h) {
            count=prefix(count,h-idx.h);
            v.erase(std::remove_if(v.begin(),v.end(),
                                   [&](Point a){return a.p>=count;}),v.end());
            project(h,v);
            std::sort(v.begin(),v.end(),[](Point a,Point b) {
                return std::tie(a.phase,a.p)<std::tie(b.phase,b.p);
            });
            const u64 head=(2ull<<h),size=v.size();
            std::vector<Point> next;
            u64 marks=0,first_p=count;
            for (u64 i=0,j;i<size;i=j) {
                for (j=i+1;j<size && v[j].phase==v[i].phase;++j) {}
                if (j==i+1) continue;
                std::array<std::size_t,2> same{};
                for (u64 k=i;k<j;++k) ++same[v[k].x%2];
                for (u64 k=i;k<j;++k) {
                    auto a=v[k];
                    if (same[a.x%2]>=2 && h<last) {
                        a.phase|=(1-a.x%2)*head;
                        a.q=idx.rank_small(a.q);
                        next.push_back(a);
                    }
                    for (u64 l=i;l<k;++l) {
                        const auto& b=v[l];
                        assert(b.p<a.p && b.x<a.x);
                        ++marks;
                        first_p=std::min(first_p,a.p);
                        std::cout<<h<<','<<b.p<<','<<a.p<<','<<w[b.p]+1<<','<<w[a.p]+1<<','
                                 <<b.phase<<','<<b.x<<','<<a.x<<"\n";
                    }
                }
            }
            if (h==first) assert(marks==pairs);
            // count is an exclusive cutoff. A zero-pair row still
            // certifies that all larger depths are empty below it.
            std::cout<<h<<",0,0,0,0,"<<count<<','<<marks<<','<<first_p<<"\n"<<std::flush;
            if (!std::cout) throw std::runtime_error("failed writing pairs");
            std::cerr<<"height "<<h<<" count "<<count<<" kept "<<size
                     <<" pairs "<<marks<<" first "<<first_p<<" CPU "<<cpu()<<"\n";
            v.swap(next);
        }
    }
};
}

int main(int argc,char** argv) try {
    std::cerr<<std::fixed<<std::setprecision(3);
    if ((argc==6 || argc==7) && std::string(argv[1])=="base") {
        Front a(argv[5],std::stoi(argv[4]));
        a.base(std::stoi(argv[2]),number(argv[3]),argc==7?std::stoi(argv[6]):0);
    } else if (argc==6 && std::string(argv[1])=="extend") {
        Front a(argv[4],std::stoi(argv[3]));
        a.extend(std::stoi(argv[2]),argv[5]);
    } else {
        std::cerr<<"phase_front base H count depth INDEX [main_bits]\n"
                 <<"phase_front extend last depth INDEX markers\n";
        return 2;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"phase_front: "<<e.what()<<"\n";return 1;
}
