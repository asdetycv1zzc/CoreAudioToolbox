#include "pam_initialization_tables.h"

#include "channel_syntax.h"
#include "native_tables.h"
#include "pam_packed_power.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kAlignment = 16;
constexpr std::size_t kQuadCostBaseOffset = 212;
constexpr std::size_t kQuadCostFiveByFiveBaseOffset = 380;

static_assert(sizeof(std::uint32_t) == 4);
static_assert(sizeof(SpectralCodeLengthPair) == 4);

void storeDword(void* const base, const std::size_t offset,
               const std::uint32_t value) noexcept
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value, sizeof(value));
}

void storePointer(void* const base, const std::size_t offset,
                  void* const value) noexcept
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value, sizeof(value));
}

void* loadPointer(const void* const base, const std::size_t offset) noexcept
{
    void* value = nullptr;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

void* allocateExpandedTable() noexcept
{
    void* const table = ::operator new(kPamExpandedCostTableBytes,
                                       std::align_val_t{kAlignment},
                                       std::nothrow);
    if (table != nullptr)
        std::memset(table, 0, kPamExpandedCostTableBytes);
    return table;
}

void releaseExpandedTable(void*& table) noexcept
{
    if (table != nullptr) {
        ::operator delete(table, std::align_val_t{kAlignment});
        table = nullptr;
    }
}

int absoluteSmall(const int value) noexcept
{
    return value < 0 ? -value : value;
}

std::uint32_t packLength(const std::uint16_t low,
                         const std::int16_t high,
                         const std::uint32_t nonzeroCount) noexcept
{
    const std::int32_t signedHigh = static_cast<std::int32_t>(high);
    const std::uint32_t highBits =
        static_cast<std::uint32_t>(signedHigh * 0x10000);
    return highBits + nonzeroCount * 0x10001u + low;
}

std::uint32_t choosePackedLength(const std::uint32_t current,
                                 const std::uint32_t source) noexcept
{
    const std::uint16_t currentLow = static_cast<std::uint16_t>(current);
    const std::uint16_t sourceLow = static_cast<std::uint16_t>(source);
    const std::uint32_t low = sourceLow <= currentLow
        ? current & 0xffffu
        : source & 0xffffu;
    const std::int16_t currentHigh = static_cast<std::int16_t>(current >> 16);
    const std::int16_t sourceHigh = static_cast<std::int16_t>(source >> 16);
    const std::int32_t selectedHigh = sourceHigh <= currentHigh
        ? static_cast<std::int32_t>(currentHigh)
        : static_cast<std::int32_t>(sourceHigh);
    return low + static_cast<std::uint32_t>(selectedHigh * 0x10000);
}

std::uint32_t readDword(const void* const base, const std::size_t offset) noexcept
{
    std::uint32_t value = 0;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

void fillExpandedCostTable(void* const table) noexcept
{
    const auto& coefficientTables = NativeCoefficientCostStatisticsTables();
    const auto& spectralTables = NativeSpectralCodeTables();
    const std::uint32_t* const quadCost = coefficientTables.quadCostTable;
    const std::uint32_t* const sourceQuadCost =
        quadCost + kQuadCostBaseOffset;
    const std::uint32_t* const sourceFiveByFive =
        quadCost + kQuadCostFiveByFiveBaseOffset;
    const SpectralCodeLengthPair* const sourceQuadMagnitude =
        spectralTables.quadMagnitudeLengths;
    const SpectralCodeLengthPair* const sourceMagnitude8 =
        spectralTables.pairMagnitudeLengths;
    const SpectralCodeLengthPair* const sourceMagnitude13 =
        spectralTables.pairMagnitude13Lengths;
    const int* const sourceEscape = spectralTables.escapeLengths;

    // 0x000: the 3^4 low-bit cost table at native 0x18063CC80.
    for (int first = -1; first <= 1; ++first) {
        for (int second = -1; second <= 1; ++second) {
            for (int third = -1; third <= 1; ++third) {
                for (int fourth = -1; fourth <= 1; ++fourth) {
                    const int index = (((first + 1) * 3 + second + 1) * 3 +
                                       third + 1) * 3 + fourth + 1;
                    storeDword(table, static_cast<std::size_t>(index) * 4,
                               sourceQuadCost[index]);
                }
            }
        }
    }

    // 0x144: 5^4 signed-magnitude codebook lengths from native 0x18063CDD0.
    for (int first = -2; first <= 2; ++first) {
        for (int second = -2; second <= 2; ++second) {
            for (int third = -2; third <= 2; ++third) {
                for (int fourth = -2; fourth <= 2; ++fourth) {
                    const int sourceIndex =
                        ((absoluteSmall(first) * 3 + absoluteSmall(second)) * 3 +
                         absoluteSmall(third)) * 3 + absoluteSmall(fourth);
                    const auto& pair = sourceQuadMagnitude[sourceIndex];
                    const std::uint32_t nonzero =
                        static_cast<std::uint32_t>(first != 0) +
                        static_cast<std::uint32_t>(second != 0) +
                        static_cast<std::uint32_t>(third != 0) +
                        static_cast<std::uint32_t>(fourth != 0);
                    const int destinationIndex =
                        (((first + 2) * 5 + second + 2) * 5 + third + 2) * 5 +
                        fourth + 2;
                    storeDword(table, 0x144 + static_cast<std::size_t>(destinationIndex) * 4,
                               packLength(pair.low, pair.high, nonzero));
                }
            }
        }
    }

    // 0xB08: the 5x9 signed pair table from native 0x18063CF20.
    for (int first = -4; first <= 4; ++first) {
        for (int second = -4; second <= 4; ++second) {
            const int index = (first + 4) * 9 + second + 4;
            storeDword(table, 0xB08 + static_cast<std::size_t>(index) * 4,
                       sourceFiveByFive[index]);
        }
    }

    // 0xC4C: 15x15 signed-magnitude pair lengths from native 0x18063D070.
    for (int first = -7; first <= 7; ++first) {
        for (int second = -7; second <= 7; ++second) {
            const int sourceIndex = absoluteSmall(first) * 8 + absoluteSmall(second);
            const auto& pair = sourceMagnitude8[sourceIndex];
            const std::uint32_t nonzero =
                static_cast<std::uint32_t>(first != 0) +
                static_cast<std::uint32_t>(second != 0);
            const int destinationIndex = (first + 7) * 15 + second + 7;
            storeDword(table, 0xC4C + static_cast<std::size_t>(destinationIndex) * 4,
                       packLength(pair.low, pair.high, nonzero));
        }
    }

    // 0xFD0: 25x25 signed-magnitude pair lengths from native 0x18063D170.
    for (int first = -12; first <= 12; ++first) {
        for (int second = -12; second <= 12; ++second) {
            const int sourceIndex = absoluteSmall(first) * 13 + absoluteSmall(second);
            const auto& pair = sourceMagnitude13[sourceIndex];
            const std::uint32_t nonzero =
                static_cast<std::uint32_t>(first != 0) +
                static_cast<std::uint32_t>(second != 0);
            const int destinationIndex = (first + 12) * 25 + second + 12;
            storeDword(table, 0xFD0 + static_cast<std::size_t>(destinationIndex) * 4,
                       packLength(pair.low, pair.high, nonzero));
        }
    }

    // 0x1994: 33x33 escape lengths from native 0x18063D420.
    for (int first = -16; first <= 16; ++first) {
        for (int second = -16; second <= 16; ++second) {
            const int sourceIndex = absoluteSmall(first) * 17 + absoluteSmall(second);
            const std::uint32_t value =
                static_cast<std::uint32_t>(sourceEscape[sourceIndex]) +
                static_cast<std::uint32_t>(first != 0) +
                static_cast<std::uint32_t>(second != 0);
            const int destinationIndex = (first + 16) * 33 + second + 16;
            storeDword(table, 0x1994 + static_cast<std::size_t>(destinationIndex) * 4,
                       value);
        }
    }

    // 0x347C: component-wise max of the four-way packed costs.
    for (int first = -1; first <= 1; ++first) {
        for (int second = -1; second <= 1; ++second) {
            for (int third = -1; third <= 1; ++third) {
                for (int fourth = -1; fourth <= 1; ++fourth) {
                    const int packedIndex = absoluteSmall(fourth) +
                        (absoluteSmall(third) +
                         (absoluteSmall(second) + absoluteSmall(first) * 2) * 2) * 2;
                    const int sourceIndex =
                        (((first + 1) * 3 + second + 1) * 3 + third + 1) * 3 +
                        fourth + 1;
                    const std::uint32_t current =
                        readDword(table, 0x347C + static_cast<std::size_t>(packedIndex) * 4);
                    const std::uint32_t source = sourceQuadCost[sourceIndex];
                    storeDword(table, 0x347C + static_cast<std::size_t>(packedIndex) * 4,
                               choosePackedLength(current, source));
                }
            }
        }
    }

    // 0x3600: component-wise max of the 9x9 signed pair costs.
    for (int first = -4; first <= 4; ++first) {
        for (int second = -4; second <= 4; ++second) {
            const int packedIndex = absoluteSmall(second) + absoluteSmall(first) * 5;
            const int sourceIndex = (first + 4) * 9 + second + 4;
            const std::uint32_t current =
                readDword(table, 0x3600 + static_cast<std::size_t>(packedIndex) * 4);
            const std::uint32_t source = sourceFiveByFive[sourceIndex];
            storeDword(table, 0x3600 + static_cast<std::size_t>(packedIndex) * 4,
                       choosePackedLength(current, source));
        }
    }

    // The final three planes preserve each source table's signed high halfword
    // and unsigned low halfword exactly as the native constructor writes them.
    for (int first = 0; first < 8; ++first) {
        for (int second = 0; second < 8; ++second) {
            const auto& pair = sourceMagnitude8[first * 8 + second];
            storeDword(table, 0x3664 + static_cast<std::size_t>(first * 8 + second) * 4,
                       packLength(pair.low, pair.high,
                                  static_cast<std::uint32_t>(first != 0) +
                                  static_cast<std::uint32_t>(second != 0)));
        }
    }
    for (int first = 0; first < 13; ++first) {
        for (int second = 0; second < 13; ++second) {
            const auto& pair = sourceMagnitude13[first * 13 + second];
            storeDword(table, 0x3764 + static_cast<std::size_t>(first * 13 + second) * 4,
                       packLength(pair.low, pair.high,
                                  static_cast<std::uint32_t>(first != 0) +
                                  static_cast<std::uint32_t>(second != 0)));
        }
    }
    for (int first = 0; first < 17; ++first) {
        for (int second = 0; second < 17; ++second) {
            const int sourceIndex = first * 17 + second;
            const std::uint32_t value =
                static_cast<std::uint32_t>(sourceEscape[sourceIndex]) +
                static_cast<std::uint32_t>(first != 0) +
                static_cast<std::uint32_t>(second != 0);
            storeDword(table, 0x3A08 + static_cast<std::size_t>(sourceIndex) * 4,
                       value);
        }
    }

    const int* const scaleFactorLengths =
        NativeScaleFactorDeltaTables().bitLengthsAtDeltaZero - 60;
    for (std::uint32_t index = 0; index < 121; ++index) {
        storeDword(table, 0x2A98 + static_cast<std::size_t>(index) * 4,
                   static_cast<std::uint32_t>(scaleFactorLengths[index]));
    }

    for (std::uint32_t index = 0; index < 0x200; ++index) {
        std::uint32_t remaining = index << 4;
        std::int32_t bitCount = -1;
        while (remaining != 0) {
            remaining >>= 1;
            ++bitCount;
        }
        storeDword(table, 0x2C7C + static_cast<std::size_t>(index) * 4,
                   static_cast<std::uint32_t>(bitCount * 2 - 3));
    }
    storeDword(table, 0x2C7C, 0);
}

}  // namespace

bool InitializePamInitializationTables(void* const owner) noexcept
{
    if (owner == nullptr)
        return false;

    void* const expanded = allocateExpandedTable();
    if (expanded == nullptr)
        return false;
    fillExpandedCostTable(expanded);
    storePointer(owner, kPamExpandedCostTableOffset, expanded);

    const float* const exponent = NativePamPackedPowerExponent();
    float base[4]{};
    float output[4]{};
    std::uint8_t* const lookup = static_cast<std::uint8_t*>(owner) +
                                  kPamLookupTableOffset;
    for (std::uint32_t index = 0; index < kPamLookupTableFloats; index += 4) {
        for (std::uint32_t lane = 0; lane < 4; ++lane)
            base[lane] = static_cast<float>(index + lane);
        EvaluatePamPackedPowerSelectorZero(base, exponent, output);
        std::memcpy(lookup + static_cast<std::size_t>(index) * sizeof(float),
                    output, sizeof(output));
    }
    return true;
}

void DestroyPamInitializationTables(void* const owner) noexcept
{
    if (owner == nullptr)
        return;
    void* table = loadPointer(owner, kPamExpandedCostTableOffset);
    releaseExpandedTable(table);
    storePointer(owner, kPamExpandedCostTableOffset, nullptr);
}

}  // namespace catb::aac::recovered
