#include "pam_frame_budget.h"

#include "channel_syntax.h"
#include "frame_budget.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(void*) == 8);

constexpr std::uint32_t kBudgetOneBits = 0x3F800000u;
constexpr std::uint32_t kBudgetUpperLimitBits = 0x3F666666u;

constexpr char kBudgetSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_pam.c";
constexpr char kLfeWindowError[] = "encoder error: LFE must be long window";
constexpr char kUnknownElementError[] = "unknown element type";
constexpr char kAvailableBitsError[] = "available Bits < 0";

std::int32_t SignedBits(const std::uint32_t bits) noexcept
{
    return bits <= 0x7fffffffu
        ? static_cast<std::int32_t>(bits)
        : -1 - static_cast<std::int32_t>(~bits);
}

std::int32_t Add32(const std::int32_t left, const std::int32_t right) noexcept
{
    return SignedBits(static_cast<std::uint32_t>(left) +
                      static_cast<std::uint32_t>(right));
}

std::int32_t Subtract32(const std::int32_t left, const std::int32_t right) noexcept
{
    return SignedBits(static_cast<std::uint32_t>(left) -
                      static_cast<std::uint32_t>(right));
}

std::int32_t ReadInt32(const void* const address) noexcept
{
    std::int32_t value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

void WriteInt32(void* const address, const std::int32_t value) noexcept
{
    std::memcpy(address, &value, sizeof(value));
}

template <typename Pointer>
Pointer ReadPointer(const void* const address) noexcept
{
    Pointer value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

std::uintptr_t AddBytes(const void* const base, const std::uint64_t offset) noexcept
{
    return reinterpret_cast<std::uintptr_t>(base) + offset;
}

std::uintptr_t AddSignedIndex(const void* const base,
                              const std::int32_t index,
                              const std::uint32_t stride) noexcept
{
    const std::uint64_t offset =
        static_cast<std::uint64_t>(static_cast<std::int64_t>(index)) * stride;
    return AddBytes(base, offset);
}

std::int32_t ReadIndexedInt32(const void* const base,
                              const std::int32_t index,
                              const std::uint32_t stride = 4) noexcept
{
    return ReadInt32(reinterpret_cast<const void*>(AddSignedIndex(base, index, stride)));
}

void WriteIndexedInt32(void* const base,
                       const std::int32_t index,
                       const std::int32_t value) noexcept
{
    WriteInt32(reinterpret_cast<void*>(AddSignedIndex(base, index, 4)), value);
}

float FloatFromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float IntToScalar(const std::int32_t value) noexcept
{
    return static_cast<float>(value);
}

std::int32_t ScalarToInt(const float value) noexcept
{
    return detail::TruncateFloatToInt32(value);
}

float AddScalar(const float left, const float right) noexcept
{
    return detail::AddFloat32(left, right);
}

float MultiplyScalar(const float left, const float right) noexcept
{
    return detail::MultiplyFloat32(left, right);
}

float DivideScalar(const float left, const float right) noexcept
{
    return detail::DivideFloat32(left, right);
}

float ReadFloat(const void* const address) noexcept
{
    float value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

void WriteFloat(void* const address, const float value) noexcept
{
    std::memcpy(address, &value, sizeof(value));
}

std::uint16_t ReadUInt16(const std::uintptr_t address) noexcept
{
    std::uint16_t value;
    std::memcpy(&value, reinterpret_cast<const void*>(address), sizeof(value));
    return value;
}

std::int32_t CalculateChannelCost(const unsigned char* const data) noexcept
{
    if (data == nullptr || data[0] == 0)
        return 0;

    const std::int32_t rowCount = ReadInt32(data + 0x0c);
    if (rowCount <= 0)
        return 0;

    const bool singleRow = rowCount == 1;
    std::uintptr_t row = AddBytes(data, 0x30);
    std::uint32_t total = 0;
    std::uint32_t rowsLeft = static_cast<std::uint32_t>(rowCount);

    do {
        total += singleRow ? 2u : 1u;

        const std::int32_t cellCount = ReadInt32(reinterpret_cast<const void*>(row - 0x1c));
        if (cellCount > 0) {
            total += 1u;
            const std::uint32_t cellOverhead = singleRow ? 11u : 7u;
            std::uintptr_t cell = row;
            std::uint32_t cellsLeft = static_cast<std::uint32_t>(cellCount);

            do {
                total += cellOverhead;

                const std::int32_t itemCount =
                    ReadInt32(reinterpret_cast<const void*>(cell - 0x0c));
                if (itemCount > 0) {
                    total += 2u;
                    const std::uint32_t itemCountUnsigned =
                        static_cast<std::uint32_t>(itemCount);
                    std::uint32_t itemWidth;

                    if (ReadInt32(reinterpret_cast<const void*>(row - 0x18)) == 4) {
                        itemWidth = 3;
                        for (std::uint32_t itemIndex = 0;
                             itemIndex < itemCountUnsigned; ++itemIndex) {
                            const std::uint16_t item = ReadUInt16(
                                cell + static_cast<std::uint64_t>(itemIndex) * 2u);
                            if (static_cast<std::uint16_t>(item + 4u) > 7u) {
                                itemWidth = 4;
                                break;
                            }
                        }
                    } else {
                        itemWidth = 2;
                        for (std::uint32_t itemIndex = 0;
                             itemIndex < itemCountUnsigned; ++itemIndex) {
                            const std::uint16_t item = ReadUInt16(
                                cell + static_cast<std::uint64_t>(itemIndex) * 2u);
                            if (static_cast<std::uint16_t>(item + 2u) > 3u) {
                                itemWidth = 3;
                                break;
                            }
                        }
                    }

                    total += itemCountUnsigned * itemWidth;
                }

                cell += 0x30;
            } while (--cellsLeft != 0);
        }

        row += 0xe0;
    } while (--rowsLeft != 0);

    return SignedBits(total);
}

std::int32_t CountStridedValuesWithMixedParity(
    const std::int32_t endOffset,
    const std::int32_t blockStride,
    const std::int32_t valuesPerBlock,
    const unsigned int* const data) noexcept
{
    if (endOffset <= 0)
        return 0;

    bool sawEven = false;
    bool sawOdd = false;
    std::uint32_t scannedCount = 0;
    std::uint64_t offsetBits = 0;
    std::uintptr_t dataAddress = reinterpret_cast<std::uintptr_t>(data);

    while ((offsetBits & 0x8000000000000000ull) != 0 ||
           offsetBits < static_cast<std::uint64_t>(endOffset)) {
        if (valuesPerBlock > 0) {
            scannedCount += static_cast<std::uint32_t>(valuesPerBlock);
            for (std::uint32_t index = 0;
                 index < static_cast<std::uint32_t>(valuesPerBlock); ++index) {
                const std::uint32_t value = ReadInt32(
                    reinterpret_cast<const void*>(dataAddress +
                        static_cast<std::uint64_t>(index) * 4u));
                if ((value & 1u) == 0)
                    sawEven = true;
                else
                    sawOdd = true;
            }
        }

        const std::uint64_t dataStep =
            static_cast<std::uint64_t>(static_cast<std::int64_t>(blockStride)) * 4u;
        dataAddress += dataStep;
        offsetBits += static_cast<std::uint64_t>(
            static_cast<std::int64_t>(blockStride));
    }

    if (!sawEven || !sawOdd)
        return 0;
    return SignedBits(scannedCount);
}

std::int32_t CalculateEntrySequenceSize(const unsigned char* const object)
{
    const std::int32_t count = ReadInt32(object + 0x24);
    std::uint32_t size = 8u;

    if (count > 0) {
        const unsigned char* entries = ReadPointer<const unsigned char*>(object + 0x28);
        for (std::int32_t index = 0; index < count; ++index) {
            const std::uintptr_t entry = AddBytes(
                entries, static_cast<std::uint64_t>(static_cast<std::uint32_t>(index)) * 0x10u);
            const int* const node = ReadPointer<const int*>(
                reinterpret_cast<const void*>(entry + 8u));
            size += ReadInt32(node) == 1 ? 7u : 5u;
        }
    }

    size += 4u;

    if (count > 0) {
        const unsigned char* entries = ReadPointer<const unsigned char*>(object + 0x28);
        const int* const sizes = NativeScaleFactorDeltaTables().bitLengthsAtDeltaZero;
        std::uint32_t written = 0;

        for (std::int32_t index = 0; index < count; ++index) {
            const std::uintptr_t entry = AddBytes(
                entries, static_cast<std::uint64_t>(static_cast<std::uint32_t>(index)) * 0x10u);
            written += 1u;

            if (written > 1u && written <= 0x7fffffffu) {
                if (ReadInt32(object + 0x14) == 0)
                    size += 1u;

                const std::int32_t tableIndex = ReadInt32(
                    reinterpret_cast<const void*>(entry));
                size += static_cast<std::uint32_t>(sizes[tableIndex]);
            }

            const int* const node = ReadPointer<const int*>(
                reinterpret_cast<const void*>(entry + 8u));
            if (ReadInt32(node) == 1) {
                written += 1u;

                if (ReadInt32(object + 0x14) == 0)
                    size += 1u;

                const std::int32_t tableIndex = ReadInt32(
                    reinterpret_cast<const void*>(entry + 4u));
                size += static_cast<std::uint32_t>(sizes[tableIndex]);
            }
        }
    }

    return SignedBits(size);
}

unsigned char* ChannelStateAt(unsigned char** const channelStates,
                              const std::int32_t channelIndex) noexcept
{
    const std::uintptr_t address = AddSignedIndex(channelStates, channelIndex, 8);
    return ReadPointer<unsigned char*>(reinterpret_cast<const void*>(address));
}

std::int32_t ChannelCostAt(unsigned char** const channelStates,
                           const std::int32_t channelIndex) noexcept
{
    unsigned char* const channel = ChannelStateAt(channelStates, channelIndex);
    const unsigned char* const data =
        ReadPointer<const unsigned char*>(channel + 0xbc0);
    return CalculatePamChannelElementBits(data);
}

std::int32_t WindowTypeAt(unsigned char* const encoderState,
                          const std::int32_t channelIndex) noexcept
{
    return ReadIndexedInt32(encoderState + 0x380, channelIndex);
}

bool IsSupportedTableSelector(const std::int32_t selector) noexcept
{
    return selector >= 0 && selector <= 3;
}

void* CreateBudgetError(const PamFrameBudgetBindings& bindings,
                        const int line,
                        const char* const message)
{
    return bindings.createErrorInfo(kBudgetSourceFile, line, nullptr, message);
}

}  // namespace

std::int32_t CalculatePamChannelElementBits(
    const unsigned char* const data) noexcept
{
    return CalculateChannelCost(data);
}

void* ComputeFrameBitBudget(
    unsigned char* const encoderState,
    unsigned char** const channelStates,
    const unsigned char* const frameInformation,
    const std::int32_t* const windowTypeSource,
    const std::int32_t unusedStackValue,
    const std::int32_t initialBits,
    const PamFrameBudgetBindings& bindings)
{
    static_cast<void>(unusedStackValue);

    std::int32_t copyIndex = 0;
    if (ReadInt32(encoderState + 0x35c) > 0) {
        do {
            WriteIndexedInt32(encoderState + 0x380, copyIndex,
                              ReadIndexedInt32(windowTypeSource, copyIndex));
            copyIndex = Add32(copyIndex, 1);
        } while (copyIndex < ReadInt32(encoderState + 0x35c));
    }

    std::int32_t frameCapacity = UpdateScaledDivisionStateAndOutput(
        ReadPointer<void*>(encoderState + 0x460), encoderState + 0x468);
    WriteInt32(encoderState + 0x3c4, frameCapacity);
    if (encoderState[0x488] != 0 && ReadInt32(encoderState + 0x49c) == 0) {
        frameCapacity = Subtract32(frameCapacity,
                                   encoderState[0x489] != 0 ? 0x48 : 0x38);
        WriteInt32(encoderState + 0x3c4, frameCapacity);
    }

    WriteInt32(encoderState + 0x400, initialBits);
    WriteInt32(encoderState + 0x3c0,
               ReadInt32(encoderState + 0x3fc) == 0 ? initialBits : 0);

    alignas(8) unsigned char channelHome[8];
    bool channelHomeInitialized = false;
    auto addFrameBits = [&](const std::int32_t amount) {
        WriteInt32(encoderState + 0x3c0,
                   Add32(ReadInt32(encoderState + 0x3c0), amount));
    };
    auto currentChannelIndex = [&]() -> std::int32_t {
        return ReadInt32(channelHome);
    };
    auto setCurrentChannel = [&](const std::int32_t channel) {
        WriteInt32(channelHome, channel);
        channelHomeInitialized = true;
    };
    auto addWindowBits = [&](const std::int32_t channel) {
        const std::int32_t windowType = WindowTypeAt(encoderState, channel);
        if (windowType >= 0) {
            if (windowType <= 1 || windowType == 3)
                addFrameBits(11);
            else if (windowType == 2)
                addFrameBits(15);
        }
    };

    std::uint32_t elementIndexBits = 0;
    std::uint64_t elementByteOffset = 0;
    if (ReadInt32(encoderState + 0x18) > 0) {
        do {
            const void* const elementTable =
                ReadPointer<const void*>(encoderState + 0x20);
            const unsigned char* const element = ReadPointer<const unsigned char*>(
                reinterpret_cast<const void*>(AddBytes(elementTable, elementByteOffset)));
            const std::int32_t elementType = ReadInt32(element);

            if (elementType == 0) {
                const std::int32_t channel = ReadInt32(element + 8);
                setCurrentChannel(channel);
                addFrameBits(0x12);
                addFrameBits(ChannelCostAt(channelStates, channel));
                addWindowBits(channel);
            } else if (elementType == 1) {
                addFrameBits(0x1e);
                for (std::int32_t member = 0; member < 2; ++member) {
                    const std::int32_t channel = ReadInt32(element + 8 + member * 4);
                    WriteInt32(channelHome + member * 4, channel);
                    channelHomeInitialized = true;
                    addFrameBits(ChannelCostAt(channelStates, channel));
                }

                const std::int32_t firstChannel = ReadInt32(channelHome);
                const std::int32_t secondChannel = ReadInt32(channelHome + 4);
                std::int32_t lastMember = 1;
                if (ChannelStateAt(channelStates, firstChannel)[0x5b8] != 0 &&
                    ChannelStateAt(channelStates, secondChannel)[0x5b8] != 0) {
                    addFrameBits(2);
                    unsigned char* const channel =
                        ChannelStateAt(channelStates, firstChannel);
                    const std::int32_t endOffset = ReadInt32(channel + 0x5c8);
                    const std::int32_t blockStride = ReadInt32(channel + 0x5cc);
                    const std::int32_t valuesPerBlock = ReadInt32(channel + 0x5d0);
                    const auto* const parityData =
                        reinterpret_cast<const unsigned int*>(channel + 0x9d4);
                    addFrameBits(CountStridedValuesWithMixedParity(
                        endOffset, blockStride, valuesPerBlock, parityData));
                    lastMember = 0;
                }

                for (std::int32_t member = lastMember; member >= 0; --member)
                    addWindowBits(ReadInt32(channelHome + member * 4));
            } else if (elementType == 2) {
                if (!channelHomeInitialized)
                    setCurrentChannel(bindings.initialChannelScratch);
                addFrameBits(3);
                const std::int32_t sequenceBits =
                    CalculateEntrySequenceSize(element + 8);
                addFrameBits(Add32(sequenceBits, 11));
                addFrameBits(ChannelCostAt(channelStates, currentChannelIndex()));

                const std::int32_t channel = ReadInt32(element + 8);
                setCurrentChannel(channel);
                addWindowBits(channel);
            } else if (elementType == 3) {
                const std::int32_t channel = ReadInt32(element + 8);
                setCurrentChannel(channel);
                if (WindowTypeAt(encoderState, channel) != 0)
                    return CreateBudgetError(bindings, 0x1c4, kLfeWindowError);
                addFrameBits(0x1d);
            } else if (elementType == 5) {
                if ((encoderState[0x47d] == 0 && encoderState[0x488] == 0) ||
                    encoderState[0x47e] != 0) {
                    WriteInt32(encoderState + 0x480, 0);
                } else {
                    const std::uint32_t fillBytes = static_cast<std::uint32_t>(
                        ReadInt32(encoderState + 0x480));
                    addFrameBits(SignedBits(fillBytes << 3));
                }
            } else {
                return CreateBudgetError(bindings, 0x231, kUnknownElementError);
            }

            elementIndexBits += 1u;
            elementByteOffset += 8u;
        } while (SignedBits(elementIndexBits) < ReadInt32(encoderState + 0x18));
    }

    addFrameBits(3);
    std::int32_t availableBits = Subtract32(
        Subtract32(ReadInt32(encoderState + 0x3c4),
                  ReadInt32(encoderState + 0x358)),
        ReadInt32(encoderState + 0x3c0));
    WriteInt32(encoderState + 0x3c8, availableBits);
    if (availableBits < 1)
        return CreateBudgetError(bindings, 0x241, kAvailableBitsError);
    if (encoderState[0x369] != 0)
        return nullptr;

    const std::int32_t initialWindowCount = ReadInt32(encoderState + 0x35c);
    std::memset(encoderState + 0x404, 0, 8);
    const float bitsPerWindow = DivideScalar(
        FloatFromBits(kBudgetOneBits), IntToScalar(initialWindowCount));
    float firstSum = 0.0f;
    float secondSum = 0.0f;
    float firstOutput = FloatFromBits(static_cast<std::uint32_t>(initialBits));

    if (initialWindowCount > 0) {
        std::int32_t window = 0;
        do {
            const std::int32_t windowChannel =
                ReadIndexedInt32(frameInformation + 0x6c, window);
            const std::int32_t selector = WindowTypeAt(encoderState, windowChannel);
            float secondOutput = 0.0f;
            if (channelHomeInitialized)
                secondOutput = ReadFloat(channelHome);
            else if (!IsSupportedTableSelector(selector)) {
                WriteInt32(channelHome, bindings.initialChannelScratch);
                secondOutput = FloatFromBits(
                    static_cast<std::uint32_t>(bindings.initialChannelScratch));
                channelHomeInitialized = true;
            }

            RemapRatioThroughSegmentTable(
                ReadInt32(encoderState + 0x474),
                ReadInt32(encoderState + 0x478),
                ReadPointer<const float*>(encoderState + 0x370),
                ReadPointer<const float*>(encoderState + 0x378),
                selector, &firstOutput, &secondOutput);
            WriteFloat(channelHome, secondOutput);
            channelHomeInitialized = true;

            firstSum = AddScalar(firstSum, firstOutput);
            secondSum = AddScalar(secondSum, secondOutput);
            window = Add32(window, 1);
        } while (window < ReadInt32(encoderState + 0x35c));
        availableBits = ReadInt32(encoderState + 0x3c8);
    }

    const std::int32_t maxFrameBits = ReadInt32(encoderState + 0x478);
    const std::int32_t minFrameBits = ReadInt32(encoderState + 0x474);
    const std::int32_t range = Subtract32(maxFrameBits, minFrameBits);
    const float maxFrameBitsFloat = IntToScalar(maxFrameBits);
    const float lowerFirstProduct = MultiplyScalar(maxFrameBitsFloat, firstSum);
    const float lowerAdjustment = MultiplyScalar(lowerFirstProduct, bitsPerWindow);
    const float upperFirstProduct = MultiplyScalar(bitsPerWindow, secondSum);
    const float upperAdjustment = MultiplyScalar(upperFirstProduct, maxFrameBitsFloat);
    const float upperLimit = MultiplyScalar(
        IntToScalar(minFrameBits), FloatFromBits(kBudgetUpperLimitBits));
    const float cappedUpper = detail::MinFloat32SecondOnTie(
        upperAdjustment, upperLimit);
    const std::int32_t upperBits = ScalarToInt(cappedUpper);
    WriteInt32(encoderState + 0x404, Add32(availableBits, upperBits));

    const std::int32_t proposedDeduction = ScalarToInt(lowerAdjustment);
    const std::int32_t deduction = range <= proposedDeduction
        ? range
        : proposedDeduction;
    WriteInt32(encoderState + 0x408, Subtract32(availableBits, deduction));
    return nullptr;
}

}  // namespace catb::aac::recovered
