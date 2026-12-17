// ./coverage N h cuts.csv missing.csv edges.csv > coverage.csv
// ./coverage N h higher-cuts.csv missing.csv edges.csv --project count
// Add --counts path.bin to either form to save interior multiplicities.
// The cuts can be discarded after this scan. Their positions and phases
// are all rechecked, up to and including the tile containing site D_N.
#include "checkpoints.hpp"
#include "coverage.hpp"
#include "two_flips.hpp"

#include <array>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <iostream>
#include <tuple>

#ifdef NDEBUG
#error Keep assertions for the census.
#endif

namespace {
using namespace kola;

std::vector<Cut> read_index(const char* path,int n,u64 stop) {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input,line) || line!="height,ordinal,position,phase")
        throw std::runtime_error("missing cuts file or wrong header");
    std::vector<Cut> cuts;
    int h;
    int original=0;
    char a,b,d;
    Cut c{};
    while (input>>h>>a>>c.ordinal>>b>>c.position>>d>>c.phase) {
        assert(a==',' && b==',' && d==',' && n<=h && h<=33);
        if (!original) original=h;
        assert(original==h && (stop || n==h));
        assert(c.phase<(u64(2)<<h) && !(c.phase&1));
        if (stop) {
            // Same driver. Erase colors below the target height and
            // reconstruct physical positions by adding all segment widths.
            c.phase&=(u64(2)<<n)-2;
            c.position=c.ordinal;
            if (c.ordinal>=stop) {
                assert(!cuts.empty() && stop-cuts.back().ordinal<=32768);
                if (c.ordinal==stop) cuts.push_back(c);
                else cuts.push_back({stop,stop,~u64(0)});
                return cuts;
            }
        }
        if (cuts.empty()) {
            assert(c.ordinal==0 && c.position==0 && c.phase==(u64(2)<<n)-2);
        } else {
            assert(cuts.back().ordinal<c.ordinal &&
                   c.ordinal-cuts.back().ordinal<=32768 &&
                   cuts.back().position<c.position &&
                   (stop || cuts.back().position<size_at(n)));
        }
        cuts.push_back(c);
    }
    if (stop || !input.eof() || cuts.size()<2 || cuts.back().position<size_at(n))
        throw std::runtime_error("incomplete cut table");
    return cuts;
}

struct Edge {
    u64 p, position;
    u32 key, width;
    bool operator<(const Edge& b) const { return p<b.p; }
};

// Explicit zero, one or two upper integrations. At most four bytes
// of output. No packed tile transitions are used for these levels.
struct Tiny {
    std::array<std::uint8_t,4> digits{};
    u32 next=0, width=1;
    Tiny() = default;
    Tiny(int d,u32 key) {
        digits[0]=key&1;
        for (int j=1; j<=d; ++j) {
            auto old = digits;
            auto length = width;
            width=0;
            u32 color=(key>>j)&1;
            for (u32 k=0; k<length; ++k) {
                digits.at(width++)=color;
                if (old[k]) digits.at(width++)=color;
                color^=1;
            }
            next |= color<<j;
        }
    }
};

constexpr int lanes=24;
struct Lane {
    std::vector<std::uint8_t> data;
    u32 length, phase, last;
    u64 start, position;
};
struct Census {
    int n,h,d;
    const bool project;
    std::vector<Cut> cuts;
    u64 sites, driver=0, top=0, bits=0, last_begin=0;
    ByteStream source;
    std::array<Tiny,8> small;
    Dictionary table;
    LargeTable<u64> mark;
    LargeTable<std::uint8_t> freq;
    Lane lane[lanes+1];
    std::vector<Edge> edge;

    Census(int N,int H,const char* file,u64 stop)
        : n(N),h(H),d(N-H),project(stop!=0),cuts(read_index(file,n,stop)),sites(size_at(n)),
          table(h) {
        for (u32 k=0; k<(2u<<d); ++k) small[k]=Tiny(d,k);
    }

    u32 lower(u64 phase) const { return u32(phase>>d)&~1u; }
    bool seen(u32 k) const { return (mark[k/64]>>(k&63))&1; }
    void flag(u32 k) { mark[k/64] |= u64(1)<<(k&63); }

    template<bool count> void prepare(u32 key) const {
        table.prepare(key);
        if constexpr (count) __builtin_prefetch(&freq[key],1,1);
        else __builtin_prefetch(&mark[key/64],1,1);
    }

    template<bool count> void see(u32 key) {
        if constexpr (count) {
            assert(freq[key]<255);
            ++freq[key];
        } else flag(key);
    }

    void save(const char* path) {
        // Reconstruct the ordinary bit vector from the counters.
        mark.resize((freq.size()+63)/64);
        u64 sum=0;
        u32 peak=0;
        for (u64 i=0;i<freq.size();++i) {
            if (freq[i]) flag(i);
            sum+=freq[i];
            peak=std::max(peak,u32(freq[i]));
        }
        assert(sum+edge.size()==driver);
        std::ofstream out(path,std::ios::binary);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.write(reinterpret_cast<const char*>(freq.data()),freq.size());
        out.close();
        LargeTable<std::uint8_t>().swap(freq);
        std::fprintf(stderr,"saved %lu interior visits, peak %u\n",sum,peak);
    }

    void expand(Lane& l,const Cut& a,const Cut& b) {
        assert(top==a.ordinal);
        l.phase=lower(a.phase);
        l.start=driver;
        l.position=project ? 0 : a.position;
        l.data.resize((b.ordinal-top)*4+4);
        u32 upper=a.phase&phases(d);
        l.length=0;
        for (;top<b.ordinal;++top) {
            if (!(top&63)) bits=source.chunk(top);
            const auto& part=small[upper|(bits&1)];
            bits>>=1;
            std::memcpy(&l.data[l.length],part.digits.data(),4);
            upper=part.next;
            l.last=l.length;
            l.length+=part.width;
        }
        assert(b.phase==~u64(0) || upper==(b.phase&phases(d)));
        driver+=l.length;
    }

    // Independent walks hide the latency of the table and bitmap.
    // No concurrent writes to the bitmap. All endpoints are checked.
    template<bool count> void fast(u32 end) {
        u32 key[lanes];
        const std::uint8_t* digit[lanes];
        u64 pos[lanes];
        for (int j=0;j<lanes;++j) {
            digit[j]=lane[j].data.data();
            pos[j]=lane[j].position;
            key[j]=lane[j].phase|digit[j][0];
            prepare<count>(key[j]);
        }
        for (u32 i=1;i<=end;++i)
            for (int j=0;j<lanes;++j) {
                const u32 k=key[j];
                const auto a=table.get(k);
                const u32 next=a.next|digit[j][i];
                prepare<count>(next);
                key[j]=next;
                pos[j]+=a.length;
                see<count>(k);
            }
        for (int j=0;j<lanes;++j) {
            lane[j].phase=key[j]&~1u;
            lane[j].position=pos[j];
        }
    }

    template<bool frequencies> void walk() {
        if constexpr (frequencies) freq.resize(u64(2)<<h);
        else mark.resize(((u64(2)<<h)+63)/64);
        u64 report=1ull<<30;
        const u32 count=cuts.size()-1;
        for (u32 base=0;base<count;) {
            // Keep the final pair of segments together in case
            // the last segment has fewer than eight driver letters.
            const int group=count-base==lanes+1 ? lanes+1 :
                            std::min(u32(lanes),count-base);
            bool last=base+group==count;
            u32 end=~0u;
            for (int j=0;j<group;++j) {
                expand(lane[j],cuts[base+j],cuts[base+j+1]);
                end=std::min(end,lane[j].length);
            }
            if (last) assert(driver-lane[0].start>=8);
            if (!last) assert(cuts.back().ordinal-cuts[base+group].ordinal>=8);
            if (base && !last && group==lanes) fast<frequencies>(end);
            else end=0;
            for (int j=0;j<group;++j) {
                auto& l=lane[j];
                if (project) l.position+=cuts[base+j].position;
                for (u32 i=end;i<l.length;++i) {
                    const u64 p=l.start+i;
                    const u32 k=l.phase|l.data[i];
                    const auto a=table.get(k);
                    if (p<3 || (last && p+8>=driver))
                        edge.push_back({p,l.position,k,a.length});
                    else see<frequencies>(k);
                    if (last && j==group-1 && i==l.last) last_begin=l.position;
                    l.position+=a.length;
                    l.phase=a.next;
                }
                auto& b=cuts[base+j+1];
                if (project) b.position=l.position;
                assert(l.position==b.position &&
                       (b.phase==~u64(0) || l.phase==lower(b.phase)));
            }
            base+=group;
            if (driver>=report || last) {
                std::fprintf(stderr,"%lu driver letters, %lu sites, CPU %.1fs\n",
                             driver,cuts[base].position,double(std::clock())/CLOCKS_PER_SEC);
                report+=1ull<<30;
            }
        }
        assert(edge.size()==11 && last_begin>0 && last_begin<=sites && sites<cuts.back().position);
        std::sort(edge.begin(),edge.end());
    }

    // If both parents miss a first child, check the unique possible
    // second-child parent by reversing the previous tile. The remaining
    // list is exactly the missing keys one level lower.
    void report(const char* missing,const char* boundaries) {
        std::ofstream bad(missing), border(boundaries);
        bad.exceptions(std::ios::failbit|std::ios::badbit);
        border.exceptions(std::ios::failbit|std::ios::badbit);
        border<<"ordinal,position,key,width,interior\n";
        for (auto x:edge)
            border<<x.p<<','<<x.position<<','<<x.key<<','<<x.width<<','<<seen(x.key)<<'\n';
        border.close();
        bad<<"height,phase,seed,minimum,left,right\n";
        Pile pile(h,22);
        std::vector<u32> gaps;
        const u64 keys=u64(2)<<h;
        for (u64 j=0;j<mark.size();++j) {
            u64 left=~mark[j];
            while (left) {
                const u64 k=j*64+__builtin_ctzll(left);
                if (k<keys) gaps.push_back(u32(k));
                left&=left-1;
            }
        }
        std::printf("N,sites,top,driver,last_begin,cover,height,missing_seeds,missing_cuts,minimum,phase,seed,ties\n");
        for (int level=h;level>0;--level) {
            std::vector<u32> lower_missing;
            u64 both=0,ties=0;
            u32 lo=0,phase=0,seed=0;
            auto record=[&](u32 p,int s) {
                const auto a=pile.get(level,p,s);
                bad<<level<<','<<p<<','<<s<<','<<a.minimum<<','<<a.left<<','<<a.right<<'\n';
                if (!lo || a.minimum<lo) {
                    lo=a.minimum; phase=p; seed=s; ties=0;
                }
                if (a.minimum==lo) ++ties;
            };
            for (size_t j=0;j<gaps.size();++j) {
                const auto k=gaps[j];
                if (!(k&1) && j+1<gaps.size() && gaps[j+1]==k+1) {
                    ++both;
                    record(k,0);
                    const auto child=k>>1;
                    const auto previous=pile.back(level-1,child).next|(child&1);
                    const auto parent=2*previous+1;
                    if (std::binary_search(gaps.begin(),gaps.end(),parent))
                        lower_missing.push_back(child);
                }
                record(k&~1u,1+(k&1));
            }
            std::printf("%d,%lu,%lu,%lu,%lu,%lu,%d,%lu,%lu,%u,%u,%u,%lu\n",
                        n,sites,top,driver,last_begin,cuts.back().position,
                        level,gaps.size(),both,lo,phase,seed,ties);
            std::fflush(stdout);
            if (gaps.empty()) break;
            gaps.swap(lower_missing);
        }
        assert(gaps.empty());
        bad.close();
    }
};
} // namespace

int main(int argc,char** argv) {
    const char* counts=nullptr;
    if (argc>=8 && std::string(argv[argc-2])=="--counts") {
        counts=argv[argc-1];
        argc-=2;
    }
    if (argc!=6 && (argc!=8 || std::string(argv[6])!="--project")) return 2;
    const int n=std::stoi(argv[1]), h=std::stoi(argv[2]);
    if (n<5 || n>33 || h<2 || h>31 || h>n || n-h>2) return 2;
    Census c(n,h,argv[3],argc==8 ? std::stoull(argv[7]) : 0);
    if (counts) {
        c.walk<true>();
        c.save(counts);
    } else c.walk<false>();
    c.report(argv[4],argv[5]);
}
