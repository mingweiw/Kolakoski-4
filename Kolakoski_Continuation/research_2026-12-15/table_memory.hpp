#pragma once

// Optional Linux allocation hint for the very large read-only dictionary.
// The normal build uses only the standard vector allocator.
#include <vector>
#if defined(__linux__) && defined(KOLA_HUGEPAGES)
#include <cstdlib>
#include <limits>
#include <new>
#include <sys/mman.h>
#include <type_traits>

namespace packed_storage {
template<typename T> struct Allocator {
    using value_type = T;
    using is_always_equal = std::true_type;
    Allocator() = default;
    template<typename U> Allocator(const Allocator<U>&) noexcept {}
    T* allocate(std::size_t n) {
        if (n > std::numeric_limits<std::size_t>::max()/sizeof(T))
            throw std::bad_alloc();
        std::size_t bytes = n*sizeof(T);
        constexpr std::size_t huge = 1u << 21;
        void* p = nullptr;
        if (bytes >= huge && bytes % huge == 0) {
            if (posix_memalign(&p, huge, bytes) != 0) throw std::bad_alloc();
            (void)madvise(p, bytes, MADV_HUGEPAGE);
        } else p = std::malloc(bytes);
        if (!p && bytes) throw std::bad_alloc();
        return static_cast<T*>(p);
    }
    void deallocate(T* p, std::size_t) noexcept { std::free(p); }
};
template<typename T, typename U>
bool operator==(const Allocator<T>&, const Allocator<U>&) noexcept { return true; }
template<typename T, typename U>
bool operator!=(const Allocator<T>&, const Allocator<U>&) noexcept { return false; }
}
template<typename T> using LargeTable = std::vector<T,packed_storage::Allocator<T>>;
#else
template<typename T> using LargeTable = std::vector<T>;
#endif
