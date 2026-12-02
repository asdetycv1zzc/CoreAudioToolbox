#ifndef CATB_AAC_RECOVERED_GROUPED_VALUES_H
#define CATB_AAC_RECOVERED_GROUPED_VALUES_H

#include <cstdint>

namespace catb::aac::recovered {

struct GroupedValueItem {
    float key;
    std::uint64_t value;
    std::uint64_t alternateValue;
};

struct GroupedValueBindings {
    int id;
    int count;
    const GroupedValueItem* items;
};

// Original 0x180412390, with its single external group descriptor supplied by
// the caller. Qword payloads remain opaque values. The first ordered key match
// terminates the search, including when selector is invalid or the result is zero.
std::uint64_t LookupGroupedValue(
    int selector,
    float key,
    int groupId,
    const GroupedValueBindings& group);

}  // namespace catb::aac::recovered

#endif
