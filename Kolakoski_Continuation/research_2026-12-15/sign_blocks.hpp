// Included inside Check in sign_census.cpp.
// Sparse position and phase checkpoints enable pipelined random lookups.
// The whole chain of checkpoints is verified, starting at the origin.
// Process the sign, extreme, and first-attainment tests in original order.
void batches(const ranges::Exact& top, const char* filename) {
    static constexpr int lanes=24;
    static constexpr u32 block=128;
    struct Group { u32 phase; Segment total; };
    struct Part {
        Cut cut;
        std::vector<std::uint8_t> letters;
        std::vector<Group> groups;
        u64 upper_next;
    };
    struct State {
        const std::uint8_t* p;
        u32 phase,key,initial,width;
        int sum,lo,hi;
    };
    std::array<Part,lanes> parts;
    std::array<State,lanes> states{};
    std::ifstream index(filename);
    std::string header;
    if (!std::getline(index,header) || header!="height,ordinal,position,phase")
        throw std::runtime_error("invalid cut header");
    auto read=[&](Cut& c)->int {
        int h=0;
        char a,b,d;
        if (!(index>>h>>a>>c.ordinal>>b>>c.position>>d>>c.phase)) return 0;
        assert(a==',' && b==',' && d==',' && h>depth && h<=33 && h-depth<=10);
        assert(!(c.phase&1) && c.phase<(u64(2)<<h));
        return h;
    };
    Cut first{},second{};
    const int height=read(first);
    if (!height || read(second)!=height) throw std::runtime_error("need two phase checkpoints");
    assert(first.phase==(u64(2)<<height)-2 && !first.ordinal && !first.position);
    const u64 stride=second.ordinal;
    assert(stride && stride<=32768 && !(stride%64));
    const int gap=height-depth;
    Macros upper(gap);
    ByteStream word;
    u64 ordinal=0,phase=first.phase;
    const u32 high=u32(1)<<depth;
    bool closing=false;
    const auto* data=top.entries.data();
    // At depth 15 the terminal flip still lies inside the 16-bit
    // mask. Exact::get uses only the nonflipped representative here.
    const u32 mask=ranges::Exact::mask & (high-1);
    while (n<=last) {
        int count=0;
        for (;count<lanes;++count) {
            auto& a=parts[count];
            if (ordinal==0) a.cut=first;
            else if (ordinal==stride) a.cut=second;
            else {
                const int h=read(a.cut);
                if (!h) {
                    closing=true;
                    break;
                }
                assert(h==height);
            }
            // long_scan writes one final row immediately after the
            // last tile. This sentinel need not be stride-aligned.
            if (a.cut.position>=size_at(last)) {
                assert(a.cut.ordinal<=ordinal && a.cut.ordinal>ordinal-stride);
                closing=true;
                break;
            }
            assert(a.cut.ordinal==ordinal);
            a.groups.clear();
            a.letters.clear();
            u32 up=u32(a.cut.phase)&((2u<<gap)-1);
            for (u32 i=0;i<stride;i+=64) {
                auto bits=word.chunk(ordinal);
                ordinal+=64;
                for (int j=0;j<64;++j,bits>>=1) {
                    const u32 key=up|(bits&1);
                    const auto t=upper.header[key&(upper.flip-1)];
                    const u32 flip=(key&upper.flip)!=0;
                    for (u32 r=0;r<t.width;++r)
                        a.letters.push_back(((upper.tape[t.first+r/64]>>(r%64))&1)^flip);
                    up=t.next^(key&upper.flip);
                }
            }
            a.upper_next=up;
        }
        if (!count) throw std::runtime_error("checkpoints do not reach the requested band");
        for (;;) {
            int active=0;
            int id[lanes];
            for (int j=0;j<count;++j) {
                const auto& a=parts[j];
                const auto i=a.groups.size()*block;
                if (i+block>a.letters.size()) continue;
                const u32 start=i?a.groups.back().total.next:u32(a.cut.phase>>gap)&~1u;
                const auto ptr=a.letters.data()+i;
                states[active]={ptr,start,start|ptr[0],start,0,0,0,0};
                id[active++]=j;
                __builtin_prefetch(data+((start|ptr[0])&(high-1)),0,0);
            }
            if (!active) break;
            for (u32 i=0;i<block;++i) {
                for (int j=0;j<active;++j) {
                    auto& a=states[j];
                    const u32 key=a.key;
                    const u64 x=data[key&(high-1)];
                    // Same 16-bit split and exact signed sum as Exact::get.
                    const u32 out=(u32(x&16383)<<16)|top.head[key&mask];
                    a.phase=out^(key&high);
                    if (i+1<block) {
                        a.key=a.phase|a.p[i+1];
                        __builtin_prefetch(data+(a.key&(high-1)),0,0);
                    }
                    a.width+=u32(x)>>14;
                    const int sign=-int(key>>depth);
                    const int change=int((x>>54)^512)-512;
                    a.sum+=(change^sign)-sign;
                    a.lo=std::min(a.lo,a.sum);
                    a.hi=std::max(a.hi,a.sum);
                }
            }
            for (int j=0;j<active;++j) {
                const auto& a=states[j];
                // The table construction enforces |prefix sum| < 2048.
                parts[id[j]].groups.push_back({a.initial,
                    {a.width,a.phase,a.sum,a.lo-2048,a.hi+2048}});
            }
        }
        for (int j=0;j<count;++j) {
            auto& a=parts[j];
            assert(a.cut.position==pos && a.cut.phase==phase);
            u32 current=u32(phase>>gap)&~1u;
            std::size_t cursor=0;
            for (const auto& group:a.groups) {
                assert(group.phase==current);
                if (absorb(group.total)) {
                    cursor+=block;
                    current=group.total.next;
                    continue;
                }
                const auto start=pos;
                const auto initial=sum;
                for (u32 t=0;t<block;++t) {
                    const auto key=current|a.letters[cursor++];
                    const auto unit=top.get(key);
                    inspect(key,unit);
                    if (n>last) return;
                    current=unit.next;
                }
                assert(current==group.total.next && pos==start+group.total.length
                       && sum==initial+group.total.sum);
            }
            for (;cursor<a.letters.size();++cursor) {
                const auto key=current|a.letters[cursor];
                const auto unit=top.get(key);
                inspect(key,unit);
                if (n>last) return;
                current=unit.next;
            }
            phase=(u64(current)<<gap)|a.upper_next;
        }
        if (!(ordinal%(stride*lanes*32)))
            std::fprintf(stderr,"%lu driver letters, %lu sites, phase checkpoints verified\n",
                         ordinal,pos);
        if (closing && n<=last) throw std::runtime_error("incomplete phase checkpoints");
    }
}
