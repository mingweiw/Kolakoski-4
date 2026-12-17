#pragma once
// A second phase lift. There are 4+10+18 smooth words of even length
// at most six. One 32-bit mask per phase gives every next parity.
struct BlockSearch final : LiftedSearch {
    static constexpr int stride=6, keep=9;
    static constexpr int capacity=(max_lag+stride-1)/stride;
    struct Marks { std::uint16_t key[3]; };
    struct Candidate { std::uint16_t block,offset; };

    unsigned code[128]{}, id[capacity]{};
    std::vector<u32> masks[max_depth+1];
    std::vector<Marks> hits[keep+1];
    Candidate candidates[max_depth+1][max_lag/2]{};
    unsigned blocks=0;
    bool triples=false;
    std::array<bool,max_lag+1> selected{};

    // Locate all markers for which the last matching point is not the
    // first return. The top two phase bits are zero representatives.
    void save_triple(unsigned n,u32 start,u64 wt) {
        assert(h>=keep && n && !(start>>(h-1)));
        const unsigned lag=lengths[0]-1;
        std::printf("%u,%u,%u,%u,%u,%llu,",lag,1+words[0][0],start>>1,
                    n,6*candidates[h][0].block+candidates[h][0].offset,
                    static_cast<unsigned long long>(wt));
        for (unsigned j=0;j<=lag;++j) std::putchar('1'+words[0][j]);
        std::putchar('\n');
    }

    void run_triples(int first,int limit) {
        assert(h>=keep);
        begin=first;
        end=limit;
        triples=true;
        int lag;
        while (std::scanf("%d",&lag)==1) {
            assert(lag>=2 && lag<=max_lag && !(lag%2));
            if (lag>=first && lag<=limit) selected[lag]=true;
        }
        std::puts("lag,seed,phase,inside,first,mass,word");
        extend_triples(0);
    }

    u64 leaves=0;
    void extend_triples(unsigned n) {
        assert(lengths[0]==n);
        if (n && selected[n-1] && words[0][0]==words[0][n-1]) {
            examine_equal(n-1,mass(),nullptr);
        }
        if (n>unsigned(end)) {
            if (!(++leaves%65536)) {
                std::fprintf(stderr,"%llu leaves, CPU %.3f\n",
                            static_cast<unsigned long long>(leaves),
                            double(std::clock())/CLOCKS_PER_SEC);
                std::fflush(stdout);
            }
            return;
        }
        for (u32 x:{0u,1u}) {
            const int last=append(0,x);
            if (last<0) continue;
            extend_triples(n+1);
            for (int j=0;j<=last;++j) --lengths[j];
        }
    }

    explicit BlockSearch(int height):LiftedSearch(height,false) {
        unsigned count=0;
        std::array<std::string,32> patterns;
        for (unsigned n:{2u,4u,6u}) for (unsigned x=0;x<(1u<<n);++x) {
            std::string w;
            for (unsigned i=0;i<n;++i) w.push_back((x>>i)&1);
            if (!cylinder(w)) continue;
            assert(count<32);
            code[x|(1u<<n)]=count+1;
            patterns[count++]=w;
        }
        assert(count==32);
        for (int k=1;k<=h;++k) {
            // The final two starting colors have no effect on the
            // increment of the last bit. Only the lower k-2 bits index it.
            const u32 span=1u<<std::max(k-2,0);
            const u32 states=k<=keep?(1u<<k):span;
            masks[k].resize(span);
            if (k<=keep) hits[k].resize(32*states);
            for (u32 t=0;t<states;++t) {
                u32 mask=0;
                for (unsigned j=0;j<32;++j) {
                    u32 a=t<<1;
                    const auto& w=patterns[j];
                    Marks mark={{65535,65535,65535}};
                    for (unsigned i=0;i<w.size();++i) {
                        const u32 key=a|u32(w[i]);
                        if (k<=keep && !(i&1)) mark.key[i/2]=key;
                        a=tables[k].lookup(key).next;
                    }
                    mask|=(((a^(t<<1))>>k)&1u)<<j;
                    if (k<=keep) hits[k][32*t+j]=mark;
                }
                if (t<span) masks[k][t]=mask;
                else assert(masks[k][t%span]==mask);
            }
        }
    }

    // On crossing the retained height keep *all* earlier matches. At
    // later levels only such positions can still match. Test each by
    // at most four one-letter transitions from its own block boundary.
    unsigned earlier(int k,u32 start,unsigned n) {
        const auto* current=trajectory[k];
        unsigned m=0;
        if (k<=keep) {
            for (unsigned j=0;j<blocks;++j) {
                const Marks r=hits[k][(current[j]<<4)+id[j]];
                for (unsigned t=(j==0);t<3;++t) if (r.key[t]==start) {
                    if (k<keep) return 1;
                    candidates[k][m++]={std::uint16_t(j),std::uint16_t(2*t)};
                }
            }
        } else {
            for (unsigned i=0;i<n;++i) {
                const auto c=candidates[k-1][i];
                const u32* w=words[0]+stride*c.block;
                u32 a=current[c.block];
                for (unsigned t=0;t<c.offset;++t) a=tables[k].lookup(a|w[t]).next;
                if ((a|w[c.offset])==start) candidates[k][m++]=c;
            }
        }
        return m;
    }

    template<bool Triples>
    void visit_blocks(int k,u32 flip,unsigned before,u64 wt,Counts* totals) {
        auto* current=trajectory[k];
        const auto* prev=trajectory[k-1];
        const auto* table=masks[k].data();
        const u32 bits=(1u<<(k-1))-1;
        u32 carry=0;
        for (unsigned j=0;j<blocks;++j) {
            const u32 a=prev[j]^flip;
            current[j]=a|(carry<<k);
            carry^=(table[(a&bits)>>1]>>id[j])&1u;
        }
        if (carry) return;
        const u32 start=current[0]|words[0][0];
        unsigned n=before?earlier(k,start,before):0;
        if constexpr (Triples) {
            if (!n) return;
            if (k==h) {
                save_triple(n,start,wt);
                return;
            }
        } else {
            const u64 copies=k==1?2:4;
            const u64 mass=k==1?2*(1+(start&1)):6ull*tables[k-1].lookup(start).length;
            auto& c=totals[k];
            multiplicity[k]+=copies;
            c.hit+=u128(copies)*wt;
            c.marked_hit+=u128(mass)*wt;
            if (!n) {
                c.first+=u128(copies)*wt;
                c.marked_first+=u128(mass)*wt;
            }
        }
        if (k<h) {
            visit_blocks<Triples>(k+1,0,n,wt,totals);
            if (k>=2) visit_blocks<Triples>(k+1,1u<<(k-1),n,wt,totals);
        }
    }

    void examine_equal(unsigned lag,u64 wt,Counts* totals) override {
        blocks=0;
        for (unsigned a=0;a<lag;a+=stride) {
            const unsigned n=std::min(unsigned(stride),lag-a);
            unsigned x=1u<<n;
            for (unsigned i=0;i<n;++i) x|=words[0][a+i]<<i;
            assert(code[x]);
            id[blocks++]=code[x]-1;
        }
        // trajectory[0] stays zero. All blocks have even length.
        if (triples) visit_blocks<true>(1,0,1,wt,nullptr);
        else visit_blocks<false>(1,0,1,wt,totals);
    }
};
