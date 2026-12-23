#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

namespace lbw {

/// Numbers distinct 64-bit keys 0, 1, ... in the order of their first use: a hash table with open addressing, at most
/// half full. Equal keys and only those share a number.
class KeyIndex {
    struct Slot { std::uint64_t key; int id = -1; };
    std::vector<Slot> slots_ = std::vector<Slot>(1024);
    int shift_ = 54;  // 64 - log2 of the number of slots
    int size_ = 0;

    Slot& find(std::uint64_t key) noexcept {
        // The product carries the low bits up; the fold first brings the high bits down (keys can be doubles).
        std::size_t h = ((key ^ (key >> 32)) * 0x9E3779B97F4A7C15u) >> shift_;
        while (slots_[h].id >= 0 && slots_[h].key != key) h = (h + 1) & (slots_.size() - 1);
        return slots_[h];
    }

public:
    int size() const noexcept { return size_; }

    int operator()(std::uint64_t key) {
        Slot* s = &find(key);
        if (s->id >= 0) return s->id;
        if (2 * static_cast<std::size_t>(size_) >= slots_.size()) {
            std::vector<Slot> old(4 * slots_.size());
            old.swap(slots_);
            shift_ -= 2;
            for (const Slot& o : old) if (o.id >= 0) find(o.key) = o;
            s = &find(key);
        }
        s->key = key;
        return s->id = size_++;
    }
};

} // namespace lbw
