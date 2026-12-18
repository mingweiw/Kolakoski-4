// Reachable colors with the full eightfold symmetry at a fixed height.
// A group of 64 targets contains all eight orientations of the last
// three bits and a contiguous interval of eight earlier combinations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

#include "walk_inverse.hpp"

struct Item { U key,mask; };
struct Counts {
    U bad=0,total=0,witness=0,worst=0;
    int most=0;
    inline void mark(U i,U m) {
        if (!m) return;
        ++bad;
        int n=__builtin_popcountll(m);
        total+=n;
        if (n>most) {
            most=n;
            witness=i;
            worst=m;
        }
    }
};

template<int cap,bool three>
void search(const PhaseMaps<cap>& inv, const PhaseMaps<three ? cap : 3,true>& forward,
            int k, int offset, bool keys) {
    const I group=1u<<(k-3);
    std::vector<U> dense(group,~U(0));
    std::vector<Item> sparse;
    for (I i=0;i<group;++i) {
        auto reach=[&](I z) {
            int p=int(z&(group-1))-offset;
            if (0<=p && p<8) dense[i]&=~(U(1)<<(8*(z/group)+p));
        };
        reach(i);
        if (keys) {
            I c=1-(i&1);
            reach(c+2*inv.apply(i>>1,c,k-1));
        }
    }
    for (int h=k; ;++h) {
        assert(h<=44);
        const U size=U(1)<<(h-3);
        Counts stats;
        if (!dense.empty()) {
            assert(size==dense.size());
            for (U i=0;i<size;++i) stats.mark(i,dense[i]);
        } else for (const auto& r:sparse) stats.mark(r.key,r.mask);
        unsigned q=stats.worst ? __builtin_ctzll(stats.worst) : 0;
        unsigned target=stats.worst ? offset+(q&7)+group*(q>>3) : 0;
        std::printf("%d,%d,%d,%d,%llu,%llu,%llu,%d,%llu,%u\n",offset,8,k,h-k+int(keys),
            (unsigned long long)size*8,(unsigned long long)stats.bad*8,
            (unsigned long long)stats.total*8,64-stats.most,(unsigned long long)stats.witness,target);
        std::fflush(stdout);
        if (h>=23) std::fprintf(stderr,"group %d h %d active %llu CPU %.2f s\n",
            offset,h,(unsigned long long)stats.bad,double(std::clock())/CLOCKS_PER_SEC);
        if (!stats.bad) break;
        if (!dense.empty() && stats.bad<=size/4) {
            sparse.reserve(stats.bad);
            for (U i=0;i<size;++i) if (dense[i]) sparse.push_back({i,dense[i]});
            std::vector<U>().swap(dense);
        }
        // For moderately sparse masks, a bitmap rejects most failed
        // lookups. The number of earlier set bits locates a surviving
        // entry in the sorted list. Switch to binary search on the
        // much smaller lists at the last few steps.
        std::vector<U> bits;
        std::vector<I> rank;
        if (dense.empty() && size<=(U(1)<<30) && stats.bad*512>=size) {
            bits.resize((size+63)/64);
            rank.resize(bits.size());
            for (auto r:sparse) bits[r.key>>6]|=U(1)<<(r.key&63);
            I seen=0;
            for (U j=0;j<bits.size();++j) {
                rank[j]=seen;
                seen+=__builtin_popcountll(bits[j]);
            }
            assert(seen==sparse.size());
        }
        auto intersect=[&](U j,U m) {
            const U low=j&(size-1);
            const unsigned t=j>>(h-3);
            if (!dense.empty()) return m&permute(dense[low],t);
            if (!bits.empty()) {
                const U block=low>>6, flag=U(1)<<(low&63), word=bits[block];
                if (!(word&flag)) return U(0);
                const I j=rank[block]+__builtin_popcountll(word&(flag-1));
                assert(sparse[j].key==low);
                return m&permute(sparse[j].mask,t);
            }
            auto it=std::lower_bound(sparse.begin(),sparse.end(),low,
                       [](const Item& a,U key) {return a.key<key;});
            if (it==sparse.end() || it->key!=low) return U(0);
            return m&permute(it->mask,t);
        };
        auto advance=[&](U i,U m,unsigned c) {
            m=intersect(inv.apply(i,1-c,h),m);
            if (three && m) m=intersect(forward.apply(i,c,h),m);
            return m;
        };
        if (!dense.empty()) {
            // Bound the allocated memory for the two generations.
            if (size>(U(1)<<27)) {
                std::fprintf(stderr,"A smaller partition is needed at h=%d\n",h);
                std::exit(3);
            }
            std::vector<U> next(2*size);
            for (U i=0;i<size;++i) if (dense[i]) {
                next[2*i]=advance(i,dense[i],0);
                next[2*i+1]=advance(i,dense[i],1);
            }
            dense.swap(next);
        } else {
            std::vector<Item> next;
            for (const auto& r:sparse) for (unsigned c=0;c<2;++c) {
                const U mask=advance(r.key,r.mask,c);
                if (mask) next.push_back({2*r.key+c,mask});
            }
            sparse.swap(next);
        }
    }
}

int main(int argc,char** argv) {
    if (argc!=5) return 2;
    const int k=std::stoi(argv[1]), lo=std::stoi(argv[3]), hi=std::stoi(argv[4]);
    if (k<6 || k>10 || lo<0 || lo%8 || hi%8 || lo>=hi || hi>(1<<(k-3))) return 2;
    const std::string mode=argv[2];
    const bool keys=mode=="keys";
    if (!keys && mode!="colors" && mode!="padded") return 2;
    std::puts("low,count,k,steps,inputs,failed_inputs,missing_pairs,min_reached,first_input,first_missing");
    if (mode=="padded") {
        const PhaseMaps<25> inv;
        const PhaseMaps<25,true> forward;
        for (int start=lo;start<hi;start+=8) search<25,true>(inv,forward,k,start,true);
    } else {
        const PhaseMaps<> inv;
        const PhaseMaps<3,true> unused;
        for (int start=lo;start<hi;start+=8) search<28,false>(inv,unused,k,start,keys);
    }
}
