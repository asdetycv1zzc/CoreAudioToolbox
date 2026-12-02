#include "grouped_values.h"

#include <cstddef>
#include <cstring>

namespace catb::aac::recovered {

static_assert(sizeof(int) == 4);
static_assert(sizeof(float) == 4);
static_assert(sizeof(GroupedValueItem) == 0x18);
static_assert(offsetof(GroupedValueItem, key) == 0);
static_assert(offsetof(GroupedValueItem, value) == 8);
static_assert(offsetof(GroupedValueItem, alternateValue) == 0x10);
static_assert(sizeof(GroupedValueBindings) == 0x10);
static_assert(offsetof(GroupedValueBindings, count) == 4);
static_assert(offsetof(GroupedValueBindings, items) == 8);

std::uint64_t LookupGroupedValue(
    int selector,
    float key,
    int groupId,
    const GroupedValueBindings& group)
{
    if (group.id != groupId)
        return 0;

    const int count = group.count;
    const GroupedValueItem* const items = group.items;
    if (items == nullptr)
        return 0;
    if (count <= 0)
        return 0;

    std::uint32_t keyBits;
    std::memcpy(&keyBits, &key, sizeof(keyBits));
    for (int index = 0; index < count; ++index) {
        const float itemKey = items[index].key;
        std::uint32_t itemBits;
        std::memcpy(&itemBits, &itemKey, sizeof(itemBits));
        const bool equal = itemKey == key;
        const bool ordered = (itemBits & 0x7fffffffu) <= 0x7f800000u &&
                             (keyBits & 0x7fffffffu) <= 0x7f800000u;
        if (!equal || !ordered)
            continue;

        switch (selector) {
        case 0:
        case 1:
        case 3:
            return items[index].value;
        case 2:
            return items[index].alternateValue;
        default:
            return 0;
        }
    }
    return 0;
}

}  // namespace catb::aac::recovered
