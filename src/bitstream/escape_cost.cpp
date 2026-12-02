#include "escape_cost.h"
#include "escape_cost_table.h"

namespace catb::aac::recovered {

using std::int32_t;
using std::uint32_t;
using std::int64_t;

void ComputeEscapePairCodebookCost(const int32_t* values, int32_t count, int32_t* costs)
{
    const int32_t* const costTable = detail::kEscapePairCosts;
    const auto magnitude32 = [](int32_t value) -> int32_t {
        const uint32_t bits = static_cast<uint32_t>(value);
        const uint32_t signMask = 0u - (bits >> 31);
        return static_cast<int32_t>((bits ^ signMask) - signMask);
    };

    uint32_t nonzeroCount = 0;
    uint32_t tableCost = 0;
    uint32_t escapeCost = 0;
    for (int64_t index = 0; index < static_cast<int64_t>(count); index += 2)
    {
        int32_t firstMagnitude = magnitude32(values[index]);
        int32_t secondMagnitude = magnitude32(values[index + 1]);
        nonzeroCount += static_cast<uint32_t>(firstMagnitude != 0);
        nonzeroCount += static_cast<uint32_t>(secondMagnitude != 0);

        const int32_t firstClipped = firstMagnitude < 16 ? firstMagnitude : 16;
        const int32_t secondClipped = secondMagnitude < 16 ? secondMagnitude : 16;
        const int64_t tableIndex = static_cast<int64_t>(firstClipped) * 17 +
                                   static_cast<int64_t>(secondClipped);
        tableCost += static_cast<uint32_t>(costTable[tableIndex]);

        if (firstMagnitude >= 16)
        {
            escapeCost += 5;
            firstMagnitude >>= 1;
            while (firstMagnitude >= 16)
            {
                escapeCost += 2;
                firstMagnitude >>= 1;
            }
        }
        if (secondMagnitude >= 16)
        {
            escapeCost += 5;
            secondMagnitude >>= 1;
            while (secondMagnitude >= 16)
            {
                escapeCost += 2;
                secondMagnitude >>= 1;
            }
        }
    }

    costs[11] = static_cast<int32_t>(escapeCost + nonzeroCount + tableCost);
    for (int slot = 1; slot <= 10; ++slot)
        costs[slot] = 0x1FFFFFFF;
}

}  // namespace catb::aac::recovered
