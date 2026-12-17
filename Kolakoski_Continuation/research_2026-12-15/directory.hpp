#pragma once
// Read the regular or irregular index, including its driver directory.
#include "sum_index.hpp"
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <stdexcept>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace kola::directory {
using namespace kola;
using Byte=unsigned char;
using Buffer=std::vector<Byte>;
struct Cut {
    u64 t,x,phase;
    u64 image=0;
};
inline u64 number(const std::string& s) {
    if (s.empty() || s.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected a nonnegative decimal integer");
    return std::stoull(s);
}
inline u64 read(std::ifstream& f, int n) {
    unsigned char b[8];
    f.read(reinterpret_cast<char*>(b),n);
    if (!f) throw std::runtime_error("truncated index");
    u64 z=0;
    for (int j=n-1;j>=0;--j) z=(z<<8)|b[j];
    return z;
}
inline std::size_t before(const std::vector<Cut>& cuts, u64 x) {
    auto it=std::upper_bound(cuts.begin(),cuts.end(),x,
                     [](u64 y,const Cut& e){return y<e.x;});
    assert(it!=cuts.begin());
    return (it-cuts.begin())-1;
}

struct Index {
    int h;
    bool irregular=false;
    u64 step=0,top=0,cap=0,rank_end=0;
    std::vector<Cut> table,small;
    Driver direct;
    Decoder dec;
    Buffer a,b;
    Index(std::string path, int depth):dec(depth) {
        std::ifstream f(path,std::ios::binary);
        if (!f) throw std::runtime_error("cannot open index "+path);
        char tag[8];
        f.read(tag,8);
        if (!f) throw std::runtime_error("short index");
        irregular=std::string(tag,8)=="KOLWIDX2";
        if (!irregular && std::string(tag,8)!="KOLWIDX1")
            throw std::runtime_error("bad index version");
        h=read(f,4);
        step=read(f,4); top=read(f,8);
        if (h<2 || h>31 || !step || step>(1u<<21) || !top || top>(1ull<<44))
            throw std::runtime_error("invalid index dimensions");
        u64 phase0=(2ull<<h)-2;
        for (u64 t=0;;) {
            if (irregular) {
                const u64 delta=read(f,4);
                if (table.empty() ? delta!=0 : delta==0 || delta>step || t+delta>top)
                    throw std::runtime_error("invalid driver increment");
                t+=delta;
            }
            u64 x=read(f,8),phase=read(f,4);
            if ((t==0 && (x!=0 || phase!=phase0)) ||
                (t>0 && (x<=table.back().x || x<t || x>=(1ull<<61))) ||
                phase>phase0 || (phase&1) || (((phase>>1)&1)==t%2))
                throw std::runtime_error("invalid cut");
            table.push_back({t,x,phase});
            if (t==top) break;
            if (!irregular) t=std::min(t+step,top);
        }
        cap=table.back().x;
        // A much smaller directory covers all needed DRIVER ordinals.
        // An index without this optional trailer is enough to generate it.
        if (f.peek()==std::char_traits<char>::eof()) {
            u64 t=0,x=0,y=0,v=(4ull<<h)-2;
            std::size_t seen=0;
            while (x<top || t%64) {
                if (!(t%64)) small.push_back({t,x,v,y});
                if (seen<table.size() && table[seen].t==t) {
                    const auto& e=table[seen++];
                    if (e.x!=x || e.phase!=(v&phase0))
                        throw std::runtime_error("index disagrees with direct construction");
                }
                auto part=dec.whole(h,v|direct[t]);
                v=part.next;x+=part.length;y+=part.sum;++t;
                assert((v>>(h+1))==1-x%2);
            }
            small.push_back({t,x,v,y});
        } else {
            f.read(tag,8);
            if (!f || std::string(tag,8)!="KOLWDRV1")
                throw std::runtime_error("bad driver directory version");
            for (u64 t=0;;t+=64) {
                u64 x=read(f,8),v=read(f,8),y=read(f,8);
                if ((t==0 && (x || y || v!=(4ull<<h)-2)) ||
                    (t && (x<=small.back().x || y<=small.back().image)) ||
                    (v&3)!=2 || (v>>(h+1))!=1-x%2 || y<x || y>2*x || x<t)
                    throw std::runtime_error("invalid driver directory record");
                small.push_back({t,x,v,y});
                if (x>=top) break;
            }
            if (f.get()!=std::char_traits<char>::eof())
                throw std::runtime_error("trailing bytes in index");
        }
        // The last full block with a known initial image can be used
        // through its right endpoint.
        std::size_t low=0,high=table.size()-1;
        while (low+1<high) {
            auto m=(low+high)/2;
            if (rank_small(table[m].t)<=top) low=m;
            else high=m;
        }
        rank_end=table[high].x;
    }

    u64 rank_small(u64 x) {
        assert(x<=top);
        Cut e=small[before(small,x)];
        while (e.x<x) {
            u64 key=e.phase|direct[e.t];
            auto r=dec.whole(h,key);
            if (x<e.x+r.length) return e.image+dec.rank(h,key,x-e.x);
            e.x+=r.length;e.image+=r.sum;e.phase=r.next;++e.t;
        }
        return e.image;
    }
    // Expand a single tile literally into the two scratch rows.
    const Buffer& expand(u64 key) {
        a.assign(1,key&1);
        for (int j=1;j<=h;++j) {
            Byte c=(key>>j)&1;
            b.resize(2*a.size());
            std::size_t size=0;
            for (auto digit:a) {
                b[size]=c;b[size+1]=c;
                size+=digit+1;
                c^=1;
            }
            b.resize(size);
            a.swap(b);
        }
        return a;
    }

    Buffer driver(u64 start,u64 end) {
        assert(start<=end && end<=top);
        Buffer out;
        out.reserve(end-start);
        Cut e=small[before(small,start)];
        while (e.x<end) {
            const u64 key=(e.phase&((2ull<<h)-1))|direct[e.t];
            auto r=dec.step(h,key);
            if (e.x+r.first>start) {
                const Buffer& z=expand(key);
                assert(z.size()==r.first);
                auto lo=std::max(start,e.x)-e.x;
                auto hi=std::min(end,e.x+r.first)-e.x;
                out.insert(out.end(),z.begin()+lo,z.begin()+hi);
            }
            e.x+=r.first;e.phase=r.second;++e.t;
        }
        assert(out.size()==end-start);
        return out;
    }

    // S^h(t) and its phase, by direct search on the top ordinal.
    Cut at_cut(u64 t) {
        assert(t<=top);
        if (t==top) return table.back();
        const auto i=irregular ? std::size_t(std::upper_bound(table.begin(),table.end(),t,
              [](u64 a,const Cut& b){return a<b.t;})-table.begin()-1) : t/step;
        Cut e=table[i];
        for (Byte d:driver(e.t,t)) {
            auto r=dec.step(h,e.phase|d);
            e.x+=r.first;e.phase=r.second;
        }
        e.t=t;
        return e;
    }
    u64 cut(u64 t) { return at_cut(t).x; }

    // Back up to the last (h-r)-tile boundary at or before p.
    // Its r-fold image is one full-height cut in the existing index.
    Cut image(u64 p,int r) {
        assert(0<=r && r<=h && p<=top);
        if (!r) return {p,p,0};
        if (r==h) return at_cut(p);
        const int up=h-r;
        u64 t=p;
        for(int j=0;j<up && t;++j) {
            u64 lo=0,hi=t+1;
            while(lo+1<hi) {
                const u64 mid=(lo+hi)/2;
                if(rank_small(mid)<=t) lo=mid;
                else hi=mid;
            }
            t=lo;
        }
        u64 y=t;
        for(int j=0;j<up;++j) y=rank_small(y);
        assert(y<=p && p-y<(1ull<<up));
        auto e=at_cut(t);
        e.phase=(e.phase>>up)&((2ull<<r)-2);
        for(Byte d:driver(y,p)) {
            auto val=dec.step(r,e.phase|d);
            e.x+=val.first;
            e.phase=val.second;
        }
        e.t=p;
        return e;
    }

    // Iterate the same increasing map in either order:
    // S(S^h(t))=S^h(S(t)). No second list of checkpoints is necessary.
    u64 sum(u64 x) {
        if (x>rank_end) throw std::out_of_range("sum exceeds limit, see bounds");
        if (x<=top) return rank_small(x);
        std::size_t i=before(table,x==rank_end?x-1:x);
        Cut e=table[i];
        e.image=cut(rank_small(e.t));
        e.phase|=(1-e.x%2)<<(h+1);
        if (e.x==x) return e.image;
        auto end=table[i+1].t;
        for (Byte d:driver(e.t,end)) {
            u64 key=e.phase|d;
            auto r=dec.whole(h,key);
            if (e.x+r.length>=x) {
                if (e.x+r.length==x) return e.image+r.sum;
                return e.image+dec.rank(h,key,x-e.x);
            }
            e.x+=r.length;e.image+=r.sum;e.phase=r.next;
        }
        throw std::runtime_error("index span too short");
    }
    std::string digits(u64 start,u64 n) {
        if (start>cap || n>cap-start)
            throw std::out_of_range("word exceeds limit, see bounds");
        if (!n) return {};
        std::string out;
        out.reserve(n);
        const u64 end=start+n;
        const auto i=before(table,start);
        if (end<=top) {
            for (auto d:driver(start,end)) out.push_back('1'+d);
            return out;
        }
        Cut e=table[i];
        u64 stop=table[before(table,end-1)+1].t;
        for (Byte d:driver(e.t,stop)) {
            auto key=e.phase|d;
            auto r=dec.step(h,key);
            if (e.x+r.first>start) {
                const Buffer& z=expand(key);
                assert(z.size()==r.first);
                auto lo=std::max(start,e.x)-e.x;
                auto hi=std::min(end,e.x+r.first)-e.x;
                for (u64 j=lo;j<hi;++j) out.push_back('1'+z[j]);
            }
            e.x+=r.first;e.phase=r.second;
            if (e.x>=end) break;
        }
        if (out.size()!=n) throw std::runtime_error("index span too short");
        return out;
    }
};
} // namespace kola::directory
