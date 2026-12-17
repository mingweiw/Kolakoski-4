// ./dyadic h output.csv [histogram.csv]
// Standalone, scalar version of the optional measurement in first_replay.
#include "dyadic.hpp"
#include "stream.hpp"
#ifdef NDEBUG
#error Keep assertions.
#endif

int main(int argc,char** argv) {
    using namespace kola;
    if (argc!=3 && argc!=4) return 2;
    int h=std::stoi(argv[1]);
    if (h<1 || h>31) return 2;
    Dictionary table(h);
    ByteStream stream;
    Dyadic score(table,argv[2]);
    if (argc==4) score.hist.start(argv[3]);
    u32 phase=phases(h);
    for (u64 p=0;p<score.stop;p+=64) {
        auto bits=stream.chunk(p);
        for (int j=0;j<64 && p+j<score.stop;++j) {
            const u32 key=phase|(bits&1);
            score.increment(key);
            phase=table.get(key).next;
            bits>>=1;
        }
    }
    score.end_phase=phase;
    score.finish();
}
