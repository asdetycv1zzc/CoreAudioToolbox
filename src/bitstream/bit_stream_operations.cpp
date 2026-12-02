#include "bit_stream_operations.h"

#include "bit_writer.h"
#include "frame_assembly.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

template <class T>
T Read(const void* object, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(object) + offset, sizeof(value));
    return value;
}

void WriteReaderPosition(void* reader, std::int32_t position) noexcept
{
    std::memcpy(static_cast<unsigned char*>(reader) + 0x08, &position, sizeof(position));
}

static_assert(sizeof(void*) == 8, "recovered bit stream operations require x64");
static_assert(sizeof(unsigned int) == 4);
static_assert(sizeof(std::int32_t) == 4);

std::int32_t SignedFromBits(const std::uint32_t value)
{
    if (value <= 0x7FFFFFFFu)
        return static_cast<std::int32_t>(value);
    return static_cast<std::int32_t>(
        static_cast<std::int64_t>(value) - 0x100000000LL);
}

std::int32_t Add32(const std::int32_t left, const std::int32_t right)
{
    return SignedFromBits(
        static_cast<std::uint32_t>(left) + static_cast<std::uint32_t>(right));
}

std::int32_t Subtract32(const std::int32_t left, const std::int32_t right)
{
    return SignedFromBits(
        static_cast<std::uint32_t>(left) - static_cast<std::uint32_t>(right));
}

void WriteBitsIgnoringStatus(
    void* const bitStream, const unsigned int value, const int bitCount)
{
    (void)WritePackedBitsWithFeedback(bitStream, value, bitCount);
}

}  // namespace

void ResetBitStreamWriter(void* const bitStream) noexcept
{
    auto* const state = static_cast<BitWriterState*>(bitStream);
    const auto capacity = static_cast<std::uint32_t>(state->chunkEnd);
    const std::uint32_t words = (capacity >> 5) + ((capacity & 31u) != 0 ? 1u : 0u);
    std::memset(state->words, 0, static_cast<std::size_t>(words) * 4);
    std::memset(static_cast<unsigned char*>(bitStream) + 8, 0, 8);
    state->feedbackRemaining = 0;
    static_cast<unsigned char*>(bitStream)[0x14] = 0;
}

std::int32_t GetBitStreamBitPosition(void* const bitStream)
{
    return static_cast<BitWriterState*>(bitStream)->bitPosition;
}

std::uint16_t GetBitStreamHeaderBitPosition(void* const bitStream)
{
    return static_cast<BitWriterState*>(bitStream)->feedbackState;
}

void MoveBitStreamBitPosition(
    void* const bitStream, const std::int32_t bitDelta)
{
    auto* const state = static_cast<BitWriterState*>(bitStream);
    std::int32_t position = Add32(state->bitPosition, bitDelta);
    state->bitPosition = position;
    if (position < 0) {
        do {
            position = Add32(position, state->chunkEnd);
        } while (position < 0);
        state->bitPosition = position;
    }
    if (state->chunkEnd <= position) {
        do {
            position = Subtract32(position, state->chunkEnd);
        } while (state->chunkEnd <= position);
        state->bitPosition = position;
    }
}

std::uint32_t ReadBitStreamBits(
    void* const reader, const std::int32_t requestedBits)
{
    const std::int32_t position = Read<std::int32_t>(reader, 0x08);
    const std::uint32_t positionBits = static_cast<std::uint32_t>(position);
    const std::uint32_t requestedBitsValue =
        static_cast<std::uint32_t>(requestedBits);
    const std::uint32_t availableBits =
        positionBits - static_cast<std::uint32_t>(Read<std::int32_t>(reader, 0x10)) +
        requestedBitsValue;
    const std::uint32_t nextPositionBits = positionBits + requestedBitsValue;

    WriteReaderPosition(reader, SignedFromBits(nextPositionBits));
    if (requestedBits <= 0)
        return 0;

    unsigned int* const words = Read<unsigned int*>(reader, 0x00);
    const std::int32_t wordIndex = position / 32;
    const std::int32_t bitOffset = position % 32;
    std::uint32_t count = requestedBitsValue;
    const bool availableIsNonnegative = availableBits <= 0x7FFFFFFFu;

    if (availableIsNonnegative) {
        count -= availableBits;
        WriteReaderPosition(reader, static_cast<std::int32_t>(availableBits));
    }

    std::uint32_t result = words[wordIndex] <<
        (static_cast<std::uint32_t>(bitOffset) & 31u);
    const std::uint32_t spanBits =
        static_cast<std::uint32_t>(bitOffset) + count;
    if (spanBits > 32u && spanBits < 0x80000000u) {
        result |= words[wordIndex + 1] >>
            ((32u - static_cast<std::uint32_t>(bitOffset)) & 31u);
    }

    result >>= (32u - count) & 31u;
    if (availableIsNonnegative && availableBits > 0) {
        result = (words[0] >> ((32u - availableBits) & 31u)) |
                 (result << (availableBits & 31u));
    }

    return result;
}

void AdvanceBitStreamElement(void* const bitStream)
{
    AdvanceMaskedState(static_cast<BitWriterState*>(bitStream));
}

std::int32_t WritePaddedBitChunk(
    void* const destination,
    void* const sourceReader,
    std::int32_t remainingBits)
{
    while (remainingBits >= 7) {
        remainingBits -= 7;
        std::int32_t chunkBytes = remainingBits >> 3;
        if (chunkBytes > 15)
            chunkBytes = 15;

        (void)WritePackedBitsWithFeedback(destination, 6u, 3);
        (void)WritePackedBitsWithFeedback(
            destination, static_cast<std::uint32_t>(chunkBytes), 4);

        if (chunkBytes == 15) {
            std::int32_t extraBytes = (remainingBits >> 3) - 15;
            if (extraBytes > 255)
                extraBytes = 255;

            (void)WritePackedBitsWithFeedback(
                destination, static_cast<std::uint32_t>(extraBytes), 8);
            remainingBits -= 8;
            chunkBytes = extraBytes + 14;
        }

        std::uint32_t paddingBytes = static_cast<std::uint32_t>(chunkBytes);
        if (sourceReader != nullptr) {
            const std::uint32_t availableBits = static_cast<std::uint32_t>(
                GetBitStreamBitPosition(sourceReader));

            const std::uint32_t wordCount = availableBits >> 5;
            for (std::uint32_t i = 0; i < wordCount; ++i) {
                const std::uint32_t value = ReadBitStreamBits(sourceReader, 32);
                (void)WritePackedBitsWithFeedback(destination, value, 32);
            }

            const std::uint32_t leftoverBits =
                availableBits - (wordCount << 5);
            const std::uint32_t byteCount = leftoverBits >> 3;
            for (std::uint32_t i = 0; i < byteCount; ++i) {
                const std::uint32_t value = ReadBitStreamBits(sourceReader, 8);
                (void)WritePackedBitsWithFeedback(destination, value, 8);
            }

            const std::uint32_t strayBits =
                leftoverBits - (byteCount << 3);
            for (std::uint32_t i = 0; i < strayBits; ++i) {
                const std::uint32_t value = ReadBitStreamBits(sourceReader, 1);
                (void)WritePackedBitsWithFeedback(destination, value, 1);
            }

            remainingBits = SignedFromBits(
                static_cast<std::uint32_t>(remainingBits) - availableBits);
            const std::int32_t availableBytes = SignedFromBits(availableBits >> 3);
            if (availableBytes > chunkBytes)
                continue;

            paddingBytes -= availableBits >> 3;
        }

        if (SignedFromBits(paddingBytes) > 0) {
            std::uint32_t remainingPaddingBytes = paddingBytes;
            do {
                (void)WritePackedBitsWithFeedback(destination, 0u, 8);
                --remainingPaddingBytes;
            } while (remainingPaddingBytes != 0);

            remainingBits = SignedFromBits(
                static_cast<std::uint32_t>(remainingBits) +
                paddingBytes * static_cast<std::uint32_t>(-8));
        }
    }

    return remainingBits;
}

void WriteReservoirFillPattern(
    void* const bitStream,
    const std::int32_t byteCount,
    std::int32_t* const reservoirFillBits)
{
    const std::uint32_t rawBitCount =
        static_cast<std::uint32_t>(byteCount) * 8u;
    const std::int32_t bitCount = SignedFromBits(rawBitCount);

    if (byteCount <= 0) {
        *reservoirFillBits = bitCount;
        return;
    }

    (void)WritePackedBitsWithFeedback(bitStream, 1u, 4);
    (void)WritePackedBitsWithFeedback(bitStream, 0u, 4);

    std::uint32_t remaining = static_cast<std::uint32_t>(byteCount - 1);
    while (remaining != 0) {
        (void)WritePackedBitsWithFeedback(bitStream, 0xA5u, 8);
        --remaining;
    }

    *reservoirFillBits = bitCount;
}

void BindRecoveredBitStreamOperations(FrameAssemblyBindings& bindings)
{
    bindings.setValueIfEnabled = &SetBitWriterValueIfEnabled;
    bindings.bitPosition = &GetBitStreamBitPosition;
    bindings.headerBitPosition = &GetBitStreamHeaderBitPosition;
    bindings.moveBitPosition = &MoveBitStreamBitPosition;
    bindings.writeBits = &WriteBitsIgnoringStatus;
    bindings.alignElement = &AdvanceBitStreamElement;
    bindings.copyPaddingBits = &WritePaddedBitChunk;
    bindings.writeReservoirFill = &WriteReservoirFillPattern;
    bindings.readBits = &ReadBitStreamBits;
}

}  // namespace catb::aac::recovered
