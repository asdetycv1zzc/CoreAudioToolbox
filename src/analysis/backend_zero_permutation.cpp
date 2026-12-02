#include "backend_zero_permutation.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(std::uint32_t) == 4);

std::int32_t signedFromBits(const std::uint32_t bits)
{
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? static_cast<std::int64_t>(bits)
        : static_cast<std::int64_t>(bits) - 0x100000000LL);
}

std::int32_t arithmeticShiftRightOne(const std::int32_t value)
{
    if (value >= 0)
        return value / 2;
    return static_cast<std::int32_t>(-
        ((-static_cast<std::int64_t>(value) + 1) / 2));
}

std::uint32_t loadDword(const void* const base, const std::int64_t index)
{
    std::uint32_t value;
    const auto byteOffset = static_cast<std::ptrdiff_t>(index * 4);
    std::memcpy(&value,
                static_cast<const std::uint8_t*>(base) + byteOffset,
                sizeof(value));
    return value;
}

void storeDword(void* const base, const std::int64_t index,
                const std::uint32_t value)
{
    const auto byteOffset = static_cast<std::ptrdiff_t>(index * 4);
    std::memcpy(static_cast<std::uint8_t*>(base) + byteOffset,
                &value, sizeof(value));
}

void copyDword(void* const destination, const std::int64_t destinationIndex,
               const void* const source, const std::int64_t sourceIndex)
{
    const std::uint32_t value = loadDword(source, sourceIndex);
    storeDword(destination, destinationIndex, value);
}

}  // namespace

void BackendZeroPermuteCopy(
    void* const source, void* const destination, const std::uint32_t count,
    void* const permutationTable)
{
    const std::int32_t signedCount = signedFromBits(count);
    if (signedCount < 8) {
        copyDword(destination, 0, source, 0);
        const std::int64_t lastIndex = static_cast<std::int64_t>(signedCount) - 1;
        copyDword(destination, lastIndex, source, lastIndex);
        if (signedCount > 2) {
            copyDword(destination, 2, source, 1);
            copyDword(destination, 1, source, 2);
        }
        return;
    }

    const std::int64_t halfCount = arithmeticShiftRightOne(signedCount);
    const auto* table = static_cast<const std::int32_t*>(permutationTable);
    std::int32_t firstEntry = table[0];
    std::int32_t secondEntry = table[1];
    std::int32_t firstIndex = arithmeticShiftRightOne(firstEntry);

    while (firstIndex > 0) {
        const std::int64_t secondIndex = arithmeticShiftRightOne(secondEntry);
        copyDword(destination, secondIndex, source, firstIndex);
        copyDword(destination, secondIndex + 1, source,
                  halfCount + firstIndex);
        copyDword(destination, firstIndex, source, secondIndex);
        copyDword(destination, firstIndex + 1, source,
                  halfCount + secondIndex);
        copyDword(destination, halfCount + secondIndex, source,
                  firstIndex + 1);
        copyDword(destination, halfCount + secondIndex + 1, source,
                  halfCount + firstIndex + 1);
        copyDword(destination, halfCount + firstIndex, source,
                  secondIndex + 1);
        copyDword(destination, halfCount + firstIndex + 1, source,
                  halfCount + secondIndex + 1);

        secondEntry = table[3];
        firstEntry = table[2];
        table += 2;
        firstIndex = arithmeticShiftRightOne(firstEntry);
    }

    do {
        ++table;
        copyDword(destination, firstIndex, source, firstIndex);
        copyDword(destination, firstIndex + 1, source,
                  halfCount + firstIndex);
        copyDword(destination, halfCount + firstIndex, source,
                  firstIndex + 1);
        copyDword(destination, halfCount + firstIndex + 1, source,
                  halfCount + firstIndex + 1);
        firstIndex = arithmeticShiftRightOne(*table);
    } while (firstIndex > 0);
}

void BackendZeroPermuteInPlace(
    void* const buffer, const std::uint32_t count,
    void* const permutationTable)
{
    const std::int32_t signedCount = signedFromBits(count);
    if (signedCount <= 3)
        return;

    const std::int64_t halfCount = arithmeticShiftRightOne(signedCount);
    auto* table = static_cast<std::int32_t*>(permutationTable);
    std::int32_t firstEntry = table[0];
    std::int32_t secondEntry = table[1];
    std::int32_t firstIndex = arithmeticShiftRightOne(firstEntry);

    while (firstIndex > 0) {
        const std::int64_t secondIndex = arithmeticShiftRightOne(secondEntry);

        const std::uint32_t firstBase = loadDword(buffer, firstIndex);
        const std::uint32_t secondBase = loadDword(buffer, secondIndex);
        storeDword(buffer, firstIndex, secondBase);
        storeDword(buffer, secondIndex, firstBase);

        const std::uint32_t firstLowUpper =
            loadDword(buffer, firstIndex + 1);
        const std::uint32_t secondHighLower =
            loadDword(buffer, halfCount + secondIndex);
        storeDword(buffer, firstIndex + 1, secondHighLower);
        storeDword(buffer, halfCount + secondIndex, firstLowUpper);

        const std::uint32_t secondLowUpper =
            loadDword(buffer, secondIndex + 1);
        const std::uint32_t firstHighLower =
            loadDword(buffer, halfCount + firstIndex);
        storeDword(buffer, halfCount + firstIndex, secondLowUpper);
        storeDword(buffer, secondIndex + 1, firstHighLower);

        const std::uint32_t firstHighUpper =
            loadDword(buffer, halfCount + firstIndex + 1);
        const std::uint32_t secondHighUpper =
            loadDword(buffer, halfCount + secondIndex + 1);
        storeDword(buffer, halfCount + firstIndex + 1, secondHighUpper);
        storeDword(buffer, halfCount + secondIndex + 1, firstHighUpper);

        secondEntry = table[3];
        firstEntry = table[2];
        table += 2;
        firstIndex = arithmeticShiftRightOne(firstEntry);
    }

    do {
        ++table;
        const std::uint32_t lowerUpper = loadDword(buffer, firstIndex + 1);
        const std::uint32_t upperLower =
            loadDword(buffer, halfCount + firstIndex);
        storeDword(buffer, firstIndex + 1, upperLower);
        storeDword(buffer, halfCount + firstIndex, lowerUpper);
        firstIndex = arithmeticShiftRightOne(*table);
    } while (firstIndex > 0);
}

void BindRecoveredBackendZeroPermutations(
    BackendVariantZeroBindings& bindings) noexcept
{
    bindings.permuteInPlace = &BackendZeroPermuteInPlace;
    bindings.permuteCopy = &BackendZeroPermuteCopy;
}

}  // namespace catb::aac::recovered
