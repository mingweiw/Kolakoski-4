// For each remaining list length find the first time every input can
// reach every output. Earliest color is the low bit. Store omitted sets.
#include <array>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include <cassert>
#include <algorithm>
#ifdef NDEBUG
#error Assertions required
#endif

using u32=std::uint32_t;
using u64=std::uint64_t;
using Pred=std::array<u32,2>;
using Table=std::vector<Pred>;

// p[i][a-1] undoes the action of reading digit a on list i.
Table grow(const Table& p) {
    Table t(2*p.size());
    for (u32 i=0;i<t.size();++i) {
        const u32 c=1-(i&1), j=p[i>>1][c];
        t[i]={2*j+c,2*p[j][c]+c};
    }
    return t;
}

template<unsigned N>
void run(unsigned k,unsigned last) {
    using Mask=std::array<u64,N>;
    const u32 outputs=1u<<k;
    const u64 all=k<6 ? (u64(1)<<outputs)-1 : ~u64(0);
    Table p(1);
    for (unsigned j=0; j<k; ++j) p=grow(p);
    std::vector<Mask> missing(outputs);
    for (u32 i=0; i<outputs; ++i) {
        missing[i].fill(all);
        missing[i][i/64] ^= u64(1)<<(i%64);
    }
    for (unsigned h=k; ; ++h) {
        const u32 size=1u<<h;
        assert((h==last || p.size()==size) && missing.size()==size);
        u32 bad=0,maxmiss=0,witness=0,target=0;
        u64 total=0;
        for (u32 i=0; i<size; ++i) {
            u32 n=0;
            for (auto word:missing[i]) n+=__builtin_popcountll(word);
            total+=n;
            bad+=n!=0;
            if (n>maxmiss) {
                maxmiss=n;
                witness=i;
                unsigned j=0;
                while (!missing[i][j]) ++j;
                target=64*j+__builtin_ctzll(missing[i][j]);
            }
        }
        std::printf("%u,%u,%u,%u,%llu,%u,%u,%u\n",k,h-k,size,bad,
                    (unsigned long long)total,outputs-maxmiss,witness,target);
        std::fflush(stdout);
        if (!bad || h==last) break;
        std::vector<Mask> next(2*size);
        for (u32 v=0; v<size; ++v) {
            for (unsigned j=0; j<N; ++j) {
                next[2*v][j]=missing[v][j]&missing[p[v][1]][j];
                next[2*v+1][j]=missing[v][j]&missing[p[v][0]][j];
            }
        }
        missing.swap(next);
        if (h+1<last) p=grow(p);

    }
}

// For k >= 2 toggling either of the last two colors commutes with
// both digit actions. Keep the domain with both bits zero. The four
// possible final bit pairs of a missing target occupy separate words.
struct Inverse {
    static constexpr unsigned cap=25;
    std::array<Table,cap+1> t;

    Inverse() {
        t[2].push_back(grow(grow(Table(1)))[0]);
        for (unsigned h=3; h<=cap; ++h) {
            Table& q=t[h];
            q.resize(1u<<(h-2));
            for (u64 i=0; i<q.size(); ++i) {
                const u32 c=1-(i&1), j=undo(i>>1,c,h-1);
                q[i]={2*j+c,u32(2*undo(j,c,h-1)+c)};
            }
        }
    }
    u64 undo(u64 i, u32 a, unsigned h) const {
        if (h<=cap) {
            const u32 mask=(1u<<(h-2))-1;
            return t[h][i&mask][a] ^ (i&~u64(mask));
        }
        const u32 c=1-(i&1);
        const u64 j=undo(i>>1,c,h-1);
        return 2*(a ? undo(j,c,h-1) : j) + c;
    }
};

// In a batched run each machine word tests a range of low target bits.
// A common high-bit flip stays within a batch.
template<class Word=u64>
void compact(unsigned k,unsigned last,const Inverse& inv,u32 offset=0,bool parts=false,bool keys=false) {
    using Four=std::array<Word,4>;
    struct Record { u64 key; Four miss; };
    auto any=[](const Four& m) {return m[0]|m[1]|m[2]|m[3];};
    assert(k>=2 && k<=10);
    const u32 group=1u<<(k-2);
    const u32 chunk=std::min(group,u32(8*sizeof(Word)));
    assert(offset+chunk<=group);
    const u64 all=chunk==64 ? ~u64(0) : (u64(1)<<chunk)-1;
    std::vector<Four> dense(group);
    std::vector<Record> rare;
    for (u64 i=0;i<group;++i) {
        dense[i].fill(Word(all));
        auto mark=[&](u32 x) {
            const u32 low=x&(group-1);
            if (low>=offset && low<offset+chunk) dense[i][x/group]&=~(u64(1)<<(low-offset));
        };
        mark(i);
        if (keys) {
            assert(k>=3);
            const u32 c=1-(i&1);
            mark(c+2*u32(inv.undo(i>>1,c,k-1)));
        }
    }
    for (unsigned h=k; ; ++h) {
        const u64 count=u64(1)<<(h-2);
        u64 bad=0,witness=0;
        u32 maxmiss=0,target=0;
        u64 total=0;
        auto inspect=[&](u64 i,const Four& m) {
            u32 n=0;
            for (u64 w:m) n+=__builtin_popcountll(w);
            total+=n;
            bad+=n!=0;
            if (n>maxmiss) {
                maxmiss=n;
                witness=i;
                unsigned j=0;
                while (!m[j]) ++j;
                target=offset+j*group+__builtin_ctzll(m[j]);
            }
        };
        if (!dense.empty()) {
            assert(dense.size()==count);
            for (u64 i=0; i<count; ++i) inspect(i,dense[i]);
        } else for (const auto& r:rare) inspect(r.key,r.miss);
        if (parts) std::printf("%u,%u,",offset,chunk);
        std::printf("%u,%u,%llu,%llu,%llu,%u,%llu,%u\n",k,h-k+unsigned(keys),
                    4ull*count,4ull*bad,4ull*total,4*chunk-maxmiss,
                    (unsigned long long)witness,target);
        std::fflush(stdout);
        if (!bad || h==last) break;
        if (!dense.empty() && bad<=count/6) {
            rare.reserve(bad);
            for (u64 i=0;i<count;++i) if (any(dense[i])) rare.push_back({i,dense[i]});
            std::vector<Four>().swap(dense);
        }
        auto advance=[&](u64 i,unsigned c,const Four& m) {
            const u64 j=inv.undo(i,1-c,h),low=j&(count-1),top=j>>(h-2);
            Four out{};
            const Four* p;
            if (!dense.empty()) p=&dense[low];
            else {
                auto it=std::lower_bound(rare.begin(),rare.end(),low,
                    [](const Record& r,u64 t){return r.key<t;});
                if (it==rare.end() || it->key!=low) return out;
                p=&it->miss;
            }
            for (unsigned r=0; r<4; ++r) out[r]=m[r]&(*p)[r^top];
            return out;
        };
        if (!dense.empty()) {
            std::vector<Four> next(2*count);
            for (u64 i=0;i<count;++i) if (any(dense[i]))
                for (u32 c=0; c<2; ++c) next[2*i+c]=advance(i,c,dense[i]);
            dense.swap(next);
        } else {
            std::vector<Record> next;
            for (const auto& r:rare) for (u32 c=0; c<2; ++c) {
                const auto m=advance(r.key,c,r.miss);
                if (any(m)) next.push_back({2*r.key+c,m});
            }
            rare.swap(next);
        }
    }
}

int main(int argc,char** argv) {
    const bool splitkeys=argc==4 && std::string(argv[3])=="--key-parts";
    const bool keys=splitkeys || (argc==4 && std::string(argv[3])=="--keys");
    const bool parts=splitkeys || (argc==4 && std::string(argv[3])=="--parts");
    const bool direct=argc==4 && std::string(argv[3])=="--direct";
    if (argc!=3 && !direct && !parts && !keys) return 2;
    const int K=std::stoi(argv[1]), h=std::stoi(argv[2]);
    if (parts) {
        if (K<6 || K>9 || h<K || h>38) return 2;
        Inverse inv;
        std::puts("low,count,k,steps,inputs,failed_inputs,missing_pairs,min_reached,first_input,first_missing");
        for (int start=0;start<(1<<(K-2));start+=16)
            compact<std::uint16_t>(K,h,inv,start,true,keys);
        return 0;
    }
    if (K<1 || K>8 || h<K || h>(direct?26:31)) return 2;
    std::puts("k,steps,inputs,failed_inputs,missing_pairs,min_reached,first_input,first_missing");
    if (keys) {
        if (K<3) return 2;
        Inverse inv;
        for (int k=3; k<=K; ++k) compact(k,h,inv,0,false,true);
        return 0;
    }
    if (!direct && K>=2) {
        run<1>(1,h);
        Inverse inv;
        for (int k=2; k<=K; ++k) compact(k,h,inv);
        return 0;
    }
    for (int k=1; k<=K; ++k) {
        if (k<=6) run<1>(k,h);
        if (k==7) run<2>(k,h);
        if (k==8) run<4>(k,h);
    }
}
