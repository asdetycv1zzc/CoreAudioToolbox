#include "grouped_spectral.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

std::int32_t ReadDword(const unsigned char* address)
{
    std::int32_t value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

std::int32_t WrappedAdd(std::int32_t left, std::int32_t right)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(left) +
                               static_cast<std::uint32_t>(right);
    std::int32_t result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

}  // namespace

static_assert(sizeof(int) == 4);
static_assert(sizeof(void*) == 8);

void ForEachGroupedRecord(
    void* records, void* groupTable, int* targets, void* bitStream,
    const SpectralCodeTableBindings& tables)
{
    auto* const tableBytes = static_cast<unsigned char*>(groupTable);
    const auto* const recordBytes = static_cast<const unsigned char*>(records);
    if (ReadDword(tableBytes + 0x10) <= 0)
        return;

    for (std::int32_t groupIndex = 0;
         groupIndex < ReadDword(tableBytes + 0x10);
         groupIndex = WrappedAdd(groupIndex, 1)) {
        auto* const group = tableBytes + 0x14 +
            static_cast<std::int64_t>(groupIndex) * 0x44;
        const std::int32_t firstIndex = ReadDword(group + 4);
        for (std::int32_t recordIndex = firstIndex;
             recordIndex < WrappedAdd(ReadDword(group + 4), ReadDword(group + 8));
             recordIndex = WrappedAdd(recordIndex, 1)) {
            const auto* const record = recordBytes +
                static_cast<std::int64_t>(recordIndex) * 0x28;
            const std::int32_t sampleIndex = ReadDword(record);
            const std::int32_t sampleCount = ReadDword(record + 4);
            const std::int32_t tag = ReadDword(group);
            EncodeTupleCodes(targets + sampleIndex, sampleCount, tag, bitStream, tables);
        }
    }
}

}  // namespace catb::aac::recovered
