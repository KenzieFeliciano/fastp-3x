#ifndef FASTP_PACKPUBLICATION_H
#define FASTP_PACKPUBLICATION_H

#include <atomic>

namespace pack_publication {

// The single producer has already observed nullptr with acquire. The tag
// publishes that observation before the new pointer becomes available.
template <typename Pack>
inline void publish(std::atomic<Pack*>& slot, std::atomic<long>& generation, long index, Pack* pack) {
    generation.store(index, std::memory_order_release);
    slot.store(pack, std::memory_order_release);
}

// There is exactly one claimant for each index. Acquiring the new tag makes
// the preceding clear visible, so the pointer load can see null or this
// generation's pack. No later generation can arrive until this owner clears it.
template <typename Pack>
inline Pack* peek(const std::atomic<Pack*>& slot, const std::atomic<long>& generation, long index) {
    if (generation.load(std::memory_order_acquire) != index)
        return nullptr;
    return slot.load(std::memory_order_acquire);
}

}  // namespace pack_publication

#endif
