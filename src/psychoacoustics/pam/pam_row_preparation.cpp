#include "pam_row_preparation.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(std::uint32_t) == 4);

struct alignas(16) MergeScratch {
    unsigned char shadow[0x20];
    std::int32_t values[120];
    std::uint64_t cookie;
    unsigned char trailing[0x18];
};
static_assert(offsetof(MergeScratch, values) == 0x20);
static_assert(sizeof(MergeScratch) == 0x220);

template <typename T>
T loadField(const void* const base, const std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value,
                static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void storeField(void* const base, const std::size_t offset,
                const T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset,
                &value, sizeof(value));
}

std::int32_t signedBits(const std::uint32_t bits) noexcept
{
    return bits <= 0x7FFFFFFFu
        ? static_cast<std::int32_t>(bits)
        : -1 - static_cast<std::int32_t>(~bits);
}

std::int32_t add32(const std::int32_t left,
                   const std::uint32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) + right);
}

std::int32_t sub32(const std::int32_t left,
                   const std::uint32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) - right);
}

std::int32_t mul32(const std::int32_t left,
                   const std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) *
                      static_cast<std::uint32_t>(right));
}

std::uint32_t difference32(const std::int32_t left,
                           const std::int32_t right) noexcept
{
    return static_cast<std::uint32_t>(left) -
           static_cast<std::uint32_t>(right);
}

std::uint8_t readByte(const void* const base,
                      const std::uint64_t byteOffset) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return *reinterpret_cast<const std::uint8_t*>(address);
}

std::uint8_t readByteSignedIndex(const void* const base,
                                 const std::int32_t index,
                                 const std::uint32_t stride) noexcept
{
    const std::int64_t byteOffset =
        static_cast<std::int64_t>(index) * stride;
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return *reinterpret_cast<const std::uint8_t*>(address);
}

const std::uint8_t* addSignedBytes(const void* const base,
                                   const std::int64_t byteOffset) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<const std::uint8_t*>(address);
}

std::uint8_t* addSignedBytes(void* const base,
                             const std::int64_t byteOffset) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<std::uint8_t*>(address);
}

std::uint8_t* addUnsignedBytes(void* const base,
                               const std::uint64_t byteOffset) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<std::uint8_t*>(address);
}

const std::uint8_t* addUnsignedBytes(const void* const base,
                                    const std::uint64_t byteOffset) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<const std::uint8_t*>(address);
}

const std::uint8_t* elementAddress(const void* const base,
                                   const std::uint64_t index) noexcept
{
    return addUnsignedBytes(base, index * 4u);
}

std::uint8_t* elementAddress(void* const base,
                             const std::uint64_t index) noexcept
{
    return addUnsignedBytes(base, index * 4u);
}

const std::uint8_t* signedElementAddress(const void* const base,
                                         const std::int32_t index) noexcept
{
    return addSignedBytes(base, static_cast<std::int64_t>(index) * 4);
}

std::uint8_t* signedElementAddress(void* const base,
                                   const std::int32_t index) noexcept
{
    return addSignedBytes(base, static_cast<std::int64_t>(index) * 4);
}

std::int32_t loadDword(const void* const address) noexcept
{
    std::int32_t value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

void storeDword(void* const address, const std::int32_t value) noexcept
{
    std::memcpy(address, &value, sizeof(value));
}

void storeZeroDword(void* const address) noexcept
{
    const std::uint32_t zero = 0;
    std::memcpy(address, &zero, sizeof(zero));
}

std::uint64_t addressDifference(const void* const left,
                                const void* const right) noexcept
{
    return static_cast<std::uint64_t>(
        reinterpret_cast<std::uintptr_t>(left) -
        reinterpret_cast<std::uintptr_t>(right));
}

}  // namespace

void BuildPamOrdinaryKeys(const void* const state,
                          unsigned char* const keys,
                          std::int32_t* const keyCount) noexcept
{
    const std::int32_t initialRows = loadField<std::int32_t>(state, 0x56F0);
    const bool filtered = loadField<unsigned char>(state, 0x56E0) != 0;
    if (initialRows <= 0) {
        storeField(keyCount, 0, std::int32_t{0});
        return;
    }

    std::int32_t width = loadField<std::int32_t>(state, 0x6064);
    std::uint32_t flatIndexBits = 0;
    std::uint32_t written = 0;
    std::uint64_t outputIndex = 0;
    std::int32_t row = 0;

    if (filtered) {
        do {
            std::int32_t column = 0;
            while (column < width) {
                const auto* const flags =
                    loadField<const unsigned char*>(state, 0x6068);
                const std::int32_t flagIndex = signedBits(flatIndexBits);
                if ((readByteSignedIndex(flags, flagIndex, 4) & 0x20u) == 0) {
                    ++written;
                    *addUnsignedBytes(keys, outputIndex) =
                        static_cast<unsigned char>(flatIndexBits);
                    ++outputIndex;
                }
                width = loadField<std::int32_t>(state, 0x6064);
                column = add32(column, 1u);
                ++flatIndexBits;
            }
            const std::int32_t stride =
                loadField<std::int32_t>(state, 0x6060);
            row = add32(row, 1u);
            flatIndexBits += difference32(stride, width);
        } while (row < loadField<std::int32_t>(state, 0x56F0));
    } else {
        do {
            std::int32_t column = 0;
            while (column < width) {
                *addUnsignedBytes(keys, outputIndex) =
                    static_cast<unsigned char>(flatIndexBits);
                column = add32(column, 1u);
                width = loadField<std::int32_t>(state, 0x6064);
                ++flatIndexBits;
                ++outputIndex;
                ++written;
            }
            const std::int32_t stride =
                loadField<std::int32_t>(state, 0x6060);
            row = add32(row, 1u);
            flatIndexBits += difference32(stride, width);
        } while (row < loadField<std::int32_t>(state, 0x56F0));
    }

    storeField(keyCount, 0, signedBits(written));
}

void PartitionPamRows(const void* const state,
                      const std::int32_t* const source,
                      std::int32_t* const flaggedOutput,
                      std::int32_t* const ordinaryOutput) noexcept
{
    const bool filtered = loadField<unsigned char>(state, 0x56E0) != 0;
    if (filtered) {
        std::int32_t row = 0;
        std::int32_t sourceIndex = 0;
        if (loadField<std::int32_t>(state, 0x56F0) <= 0)
            return;

        std::int32_t width = loadField<std::int32_t>(state, 0x6064);
        std::uint64_t flaggedIndex = 0;
        std::uint64_t ordinaryIndex = 0;
        do {
            std::int32_t column = 0;
            if (width > 0) {
                const auto* sourceCursor = signedElementAddress(source, sourceIndex);
                do {
                    const auto* const flags =
                        loadField<const unsigned char*>(state, 0x6068);
                    const std::int32_t value = loadDword(sourceCursor);
                    const std::uint64_t flagOffset =
                        addressDifference(sourceCursor, source);
                    const auto* const flagAddress = addUnsignedBytes(
                        flags, flagOffset);
                    if ((*flagAddress & 0x20u) != 0) {
                        storeDword(elementAddress(flaggedOutput, flaggedIndex), value);
                        ++flaggedIndex;
                    } else {
                        storeDword(elementAddress(ordinaryOutput, ordinaryIndex), value);
                        ++ordinaryIndex;
                    }
                    width = loadField<std::int32_t>(state, 0x6064);
                    column = add32(column, 1u);
                    sourceIndex = add32(sourceIndex, 1u);
                    sourceCursor = addSignedBytes(sourceCursor, 4);
                } while (column < width);
            }
            const std::int32_t stride =
                loadField<std::int32_t>(state, 0x6060);
            row = add32(row, 1u);
            sourceIndex = add32(sourceIndex, difference32(stride, width));
        } while (row < loadField<std::int32_t>(state, 0x56F0));
        return;
    }

    std::int32_t row;
    std::int32_t sourceIndex;
    std::int32_t outputIndex;
    if (source == ordinaryOutput) {
        sourceIndex = loadField<std::int32_t>(state, 0x6060);
        row = 1;
        outputIndex = loadField<std::int32_t>(state, 0x6064);
    } else {
        row = 0;
        sourceIndex = 0;
        outputIndex = 0;
    }
    if (row >= loadField<std::int32_t>(state, 0x56F0))
        return;

    std::int32_t width = loadField<std::int32_t>(state, 0x6064);
    auto* outputCursor = signedElementAddress(ordinaryOutput, outputIndex);
    do {
        std::int32_t column = 0;
        if (width > 0) {
            auto* sourceCursor = signedElementAddress(source, sourceIndex);
            do {
                const std::int32_t value = loadDword(sourceCursor);
                sourceCursor = addSignedBytes(sourceCursor, 4);
                storeDword(outputCursor, value);
                column = add32(column, 1u);
                width = loadField<std::int32_t>(state, 0x6064);
                outputCursor = addSignedBytes(outputCursor, 4);
                sourceIndex = add32(sourceIndex, 1u);
            } while (column < width);
        }
        const std::int32_t stride = loadField<std::int32_t>(state, 0x6060);
        row = add32(row, 1u);
        sourceIndex = add32(sourceIndex, difference32(stride, width));
    } while (row < loadField<std::int32_t>(state, 0x56F0));
}

void MergeAndPadPamRows(const void* const state,
                        const std::int32_t* const flaggedInput,
                        const std::int32_t* const ordinaryInput,
                        std::int32_t* const output) noexcept
{
    MergeScratch scratch;
    const bool filtered = loadField<unsigned char>(state, 0x56E0) != 0;

    if (filtered) {
        const std::int32_t rows = loadField<std::int32_t>(state, 0x56F0);
        std::uint32_t total = 0;
        if (rows > 0) {
            std::uint64_t rowsRemaining = static_cast<std::uint32_t>(rows);
            std::uint64_t flaggedIndex = 0;
            std::uint64_t ordinaryIndex = 0;
            std::uint64_t outputIndex = 0;
            do {
                const std::int32_t count =
                    loadField<std::int32_t>(state, 0x6064);
                std::int32_t filled = 0;
                if (count > 0) {
                    const auto* const flags =
                        loadField<const unsigned char*>(state, 0x6068);
                    filled = count;
                    std::uint64_t remaining = static_cast<std::uint32_t>(count);
                    total += static_cast<std::uint32_t>(count);
                    do {
                        std::int32_t value;
                        if ((readByte(flags, outputIndex * 4u) & 0x20u) != 0) {
                            if (flaggedInput != nullptr) {
                                value = loadDword(
                                    elementAddress(flaggedInput, flaggedIndex));
                                ++flaggedIndex;
                            } else {
                                value = 0;
                            }
                        } else {
                            value = loadDword(
                                elementAddress(ordinaryInput, ordinaryIndex));
                            ++ordinaryIndex;
                        }
                        storeDword(elementAddress(scratch.values, outputIndex), value);
                        ++outputIndex;
                        --remaining;
                    } while (remaining != 0);
                }

                const std::int32_t width =
                    loadField<std::int32_t>(state, 0x6060);
                if (filled < width) {
                    const std::uint32_t padding =
                        static_cast<std::uint32_t>(width) -
                        static_cast<std::uint32_t>(filled);
                    total += padding;
                    std::uint64_t remaining = padding;
                    do {
                        storeZeroDword(elementAddress(scratch.values, outputIndex));
                        ++outputIndex;
                        --remaining;
                    } while (remaining != 0);
                }
                --rowsRemaining;
            } while (rowsRemaining != 0);
        }

        const std::int64_t signedElements = signedBits(total);
        const std::int64_t signedByteCount = signedElements * 4;
        std::memmove(output, scratch.values,
                     static_cast<std::size_t>(signedByteCount));
        return;
    }

    const std::int32_t rows = loadField<std::int32_t>(state, 0x56F0);
    const std::int32_t widthForPadding =
        loadField<std::int32_t>(state, 0x6060);
    const std::int32_t inputWidthForPadding =
        loadField<std::int32_t>(state, 0x6064);
    const std::int32_t padding =
        signedBits(difference32(widthForPadding, inputWidthForPadding));
    std::int32_t outputIndexBits = sub32(
        mul32(rows, loadField<std::int32_t>(state, 0x6060)), 1u);
    const bool inPlace = ordinaryInput == output;
    std::int32_t row = inPlace ? 1 : 0;

    if (row < rows) {
        const std::int32_t inputIndexBits = sub32(
            mul32(rows, loadField<std::int32_t>(state, 0x6064)), 1u);
        auto* outputCursor = signedElementAddress(output, outputIndexBits);
        const std::uint8_t* inputCursor =
            signedElementAddress(ordinaryInput, inputIndexBits);
        do {
            std::int32_t filled = 0;
            if (padding > 0) {
                filled = padding;
                outputIndexBits -= static_cast<std::uint32_t>(padding);
                std::uint64_t remaining = static_cast<std::uint32_t>(padding);
                do {
                    storeZeroDword(outputCursor);
                    outputCursor = addSignedBytes(outputCursor, -4);
                    --remaining;
                } while (remaining != 0);
            }

            if (filled < loadField<std::int32_t>(state, 0x6060)) {
                do {
                    const std::int32_t value = loadDword(inputCursor);
                    filled = add32(filled, 1u);
                    storeDword(outputCursor, value);
                    --outputIndexBits;
                    outputCursor = addSignedBytes(outputCursor, -4);
                    inputCursor = addSignedBytes(inputCursor, -4);
                } while (filled < loadField<std::int32_t>(state, 0x6060));
            }
            row = add32(row, 1u);
        } while (row < loadField<std::int32_t>(state, 0x56F0));
    }

    if (inPlace && padding > 0) {
        auto* outputCursor = signedElementAddress(
            output, signedBits(static_cast<std::uint32_t>(outputIndexBits)));
        std::uint64_t remaining = static_cast<std::uint32_t>(padding);
        do {
            storeZeroDword(outputCursor);
            outputCursor = addSignedBytes(outputCursor, -4);
            --remaining;
        } while (remaining != 0);
    }
}

}  // namespace catb::aac::recovered
