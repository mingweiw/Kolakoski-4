#pragma once
// Included after the reference search in returns.cpp.
// Extend every smooth prefix with its derivatives already in memory.
// For each lag, lift the entire path of intermediate phases one bit
// at a time, so the positions index independent length-parity reads.

struct LiftedSearch : Search {
    static constexpr int width=max_lag+2;
    struct Lag {
        u64 words=0, equal=0, mass=0;
        std::vector<Counts> totals;
    };
    Lag results[width];
    alignas(64) u32 words[max_depth+1][width]{};
    unsigned lengths[max_depth+1]{};
    alignas(64) u32 trajectory[max_depth+1][width]{};
    std::array<std::vector<std::uint8_t>,max_depth> parity;
    std::array<u64,max_depth+1> multiplicity;
    int begin=2, end=2;

    explicit LiftedSearch(int height,bool use_parity=true):Search(height) {
        if (!use_parity) return;
        for (int k=1;k<h;++k) {
            const u32 count=1u<<(k+1);
            parity[k].resize(count);
            for (u32 i=0;i<count;++i)
                parity[k][i]=tables[k].lookup(i).length&1;
        }
    }

    // Only a 1 or 2 newly retained at the right can extend the derivative.
    // Make no changes on failure. On success return the last depth changed.
    int append(int j,u32 x) {
        assert(j<=max_depth);
        auto* v=words[j];
        const unsigned n=lengths[j];
        int last=j;
        if (n && x==v[n-1]) {
            if (n>=2 && v[n-2]==x) return -1;
            last=append(j+1,1);
        } else if (n>=2 && v[n-2]!=v[n-1]) {
            last=append(j+1,0);
        }
        if (last<0) return -1;
        v[n]=x;
        ++lengths[j];
        return last;
    }

    u64 mass() const {
        u64 result=size_at(max_depth);
        int j=0;
        while (lengths[j]>1) {
            assert(j<max_depth && result%3==0);
            result/=3;
            ++j;
        }
        return lengths[j]?result/2:result;
    }

    // Before this call, trajectory[k-1] holds seed and k-1 entering
    // colors at every intermediate position. 'flip' changes the initial
    // orientation of the penultimate integration at every position.
    void lift(int k,unsigned lag,u64 wt,Counts* totals,u32 flip) {
        const u32* prior=trajectory[k-1];
        u32* next_path=trajectory[k];
        u32 carry=0;
        if (k==1) {
            for (unsigned i=0;i<lag;++i) next_path[i]=prior[i]|((i&1)<<1);
        } else {
            const auto* p=parity[k-1].data();
            for (unsigned i=0;i<lag;++i) {
                const u32 key=prior[i]^flip;
                next_path[i]=key|(carry<<k);
                carry^=p[key];
            }
            if (carry) return;
        }
        // All phases in the orbit differ by a common XOR on the last
        // one or two bits, so the earlier-return flag is shared.
        const u32 initial=next_path[0];
        u32 earlier=0;
        for (unsigned i=2;i<lag;i+=2) earlier|=(next_path[i]==initial);
        const u64 copies=k==1?2:4;
        const u64 length=k==1?2*(1+(initial&1)):6ull*tables[k-1].lookup(initial).length;
        auto& c=totals[k];
        multiplicity[k]+=copies;
        c.hit+=u128(copies)*wt;
        c.marked_hit+=u128(length)*wt;
        if (!earlier) {
            c.first+=u128(copies)*wt;
            c.marked_first+=u128(length)*wt;
        }
        if (k<h) {
            lift(k+1,lag,wt,totals,0);
            if (k>=2) lift(k+1,lag,wt,totals,1u<<(k-1));
        }
    }

    virtual void examine_equal(unsigned lag,u64 wt,Counts* totals) {
        std::copy_n(words[0],lag,trajectory[0]);
        lift(1,lag,wt,totals,0);
    }

    void count(unsigned lag) {
        auto& r=results[lag];
        const u64 wt=mass();
        ++r.words;
        r.mass+=wt;
        if (lag<=30 || !(r.words%65536)) {
            std::string s;
            for (unsigned i=0;i<=lag;++i) s.push_back(char(words[0][i]));
            assert(cylinder(s)==wt);
        }
        if (words[0][0]!=words[0][lag]) return;
        ++r.equal;
        multiplicity.fill(0);
        examine_equal(lag,wt,r.totals.data());
        for (int k=1;k<=h;++k) {
            auto& x=r.totals[k];
            x.words+=multiplicity[k]>0;
            x.maximum=std::max(x.maximum,multiplicity[k]);
        }
    }

    void visit(int n) {
        assert(lengths[0]==unsigned(n));
        if ((n&1) && n>begin) count(n-1);
        if (n>end) return;
        for (u32 x:{0u,1u}) {
            const int last=append(0,x);
            if (last<0) continue;
            visit(n+1);
            for (int j=0;j<=last;++j) --lengths[j];
        }
    }

    void run(int first,int limit) {
        begin=first;
        end=limit;
        for (int d=begin;d<=end;d+=2) results[d].totals.resize(h+1);
        visit(0);
        std::puts("lag,h,words,equal_ends,support,max_fixed,cut_den,cut_return,cut_first,physical_den,physical_return,physical_first");
        for (int d=begin;d<=end;d+=2) {
            const auto& r=results[d];
            assert(r.mass==size_at(max_depth));
            sums=r.totals;
            output(d,r.words,r.equal);
        }
    }
};
