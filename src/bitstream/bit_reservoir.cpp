#include "bit_reservoir.h"

#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr float kReservoirScaleWhenModeIsZero = 0.9F;
constexpr float kReservoirScaleOtherwise = 1.0F;
constexpr float kReservoirRoundingBias = 7.0F;
constexpr std::size_t kReservoirStateSize = 0x38;

static_assert(sizeof(void*) == 8, "recovered bit reservoir requires x64");
static_assert(sizeof(std::int32_t) == 4);
static_assert(offsetof(BitReservoirState, field_00) == 0x00);
static_assert(offsetof(BitReservoirState, field_04) == 0x04);
static_assert(offsetof(BitReservoirState, field_08) == 0x08);
static_assert(offsetof(BitReservoirState, field_0C) == 0x0C);
static_assert(offsetof(BitReservoirState, field_10) == 0x10);
static_assert(offsetof(BitReservoirState, field_14) == 0x14);
static_assert(offsetof(BitReservoirState, field_18) == 0x18);
static_assert(offsetof(BitReservoirState, field_1C) == 0x1C);
static_assert(offsetof(BitReservoirState, field_24) == 0x24);
static_assert(offsetof(BitReservoirState, reservoirBits) == 0x2C);
static_assert(offsetof(BitReservoirState, reservoirLimitBits) == 0x30);
static_assert(offsetof(BitReservoirState, field_34) == 0x34);
static_assert(sizeof(BitReservoirState) == kReservoirStateSize);

std::int32_t SignedFromBits(const std::uint32_t value)
{
    if (value <= 0x7FFFFFFFu)
        return static_cast<std::int32_t>(value);
    return static_cast<std::int32_t>(
        static_cast<std::int64_t>(value) - 0x100000000LL);
}

std::int32_t Subtract32(const std::int32_t left, const std::int32_t right)
{
    return SignedFromBits(
        static_cast<std::uint32_t>(left) - static_cast<std::uint32_t>(right));
}

std::int32_t Multiply32(const std::int32_t left, const std::int32_t right)
{
    return SignedFromBits(
        static_cast<std::uint32_t>(left) * static_cast<std::uint32_t>(right));
}

std::int32_t ArithmeticShiftRight3(const std::int32_t value)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(value);
    std::uint32_t shifted = bits >> 3;
    if ((bits & 0x80000000u) != 0)
        shifted |= 0xE0000000u;
    return SignedFromBits(shifted);
}

std::int32_t TruncateFloatToInt32(const float value)
{
    // Retained CVTTSS2SI conversion is replaced by scalar truncation.
    return detail::TruncateFloatToInt32(value);
}

}  // namespace

std::int32_t GetMaximumReservoirBits(void* const encoder)
{
    const auto* const bytes = static_cast<const unsigned char*>(encoder);
    std::int32_t value;
    std::memcpy(&value, bytes + 0x474, sizeof(value));
    return value;
}

std::int32_t SumChannelElementBitCosts(void* const channelOwner)
{
    const auto* const bytes = static_cast<const unsigned char*>(channelOwner);
    std::int32_t count;
    std::memcpy(&count, bytes + 0xC0, sizeof(count));
    const auto valueAt = [bytes](std::int64_t index) {
        std::int32_t value;
        std::memcpy(&value, bytes + 0x2D0 + index * sizeof(value), sizeof(value));
        return static_cast<std::uint32_t>(value);
    };

    std::uint32_t firstIndexTotal = 0;
    std::uint32_t secondIndexTotal = 0;
    std::uint32_t trailingValue = 0;
    std::int64_t consumedCount = 0;

    if (count > 1) {
        const std::int64_t pairCount =
            (static_cast<std::int64_t>(count) - 2) / 2 + 1;
        consumedCount = pairCount * 2;
        for (std::int64_t i = 0; i < pairCount; ++i) {
            firstIndexTotal += valueAt(i * 2);
            secondIndexTotal += valueAt(i * 2 + 1);
        }
    }

    if (consumedCount < count)
        trailingValue = valueAt(consumedCount);

    return SignedFromBits(firstIndexTotal + secondIndexTotal + trailingValue);
}

std::int32_t AdvanceReservoirForTarget(
    void* const reservoir, const std::int32_t targetDelta)
{
    auto* const state = static_cast<BitReservoirState*>(reservoir);
    const std::uint32_t limit =
        static_cast<std::uint32_t>(state->reservoirLimitBits);
    std::uint32_t next = static_cast<std::uint32_t>(state->reservoirBits);
    if (limit != 0)
        next += static_cast<std::uint32_t>(targetDelta);

    std::uint32_t clamped = next;
    if (SignedFromBits(limit) <= SignedFromBits(next))
        clamped = limit;

    std::uint32_t remainder = clamped & 0x80000007u;
    if (SignedFromBits(remainder) < 0)
        remainder = ((remainder - 1u) | 0xFFFFFFF8u) + 1u;

    state->reservoirBits = SignedFromBits(clamped - remainder);

    const std::int32_t excess = SignedFromBits(next - limit);
    const std::uint32_t positiveExcess = excess > 0
        ? static_cast<std::uint32_t>(excess) : 0u;
    return SignedFromBits(remainder + positiveExcess);
}

void* InitializeBitReservoirState(
    void** const outState,
    const BitReservoirInitialization& parameters,
    const BitReservoirZeroedAllocate allocateZeroed,
    const FrameAssemblyErrorFactory createError)
{
    const float scale = parameters.mode == 0
        ? kReservoirScaleWhenModeIsZero : kReservoirScaleOtherwise;
    void* const allocation = allocateZeroed(
        1ULL, static_cast<unsigned long long>(kReservoirStateSize));
    *outState = allocation;
    if (allocation == nullptr) {
        return createError(
            "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\bit_fram.c",
            0x93,
            nullptr,
            "out of memory");
    }

    auto* const state = ::new (allocation) BitReservoirState;
    state->field_04 = parameters.numerator;
    state->field_0C = parameters.sampleRate;
    state->field_10 = parameters.initialValue;
    state->field_1C = parameters.mode;
    state->field_18 = static_cast<float>(parameters.numerator);
    state->field_14 = 1.0F;
    state->field_08 = parameters.frameLength;
    state->field_24 = parameters.channelCount;

    std::int32_t adjustedFrameTotal = parameters.frameTotal;
    const std::int32_t numeratorFrameProduct =
        Multiply32(parameters.numerator, parameters.frameLength);
    adjustedFrameTotal = Subtract32(
        adjustedFrameTotal, numeratorFrameProduct / parameters.sampleRate);

    std::int32_t units = 0;
    if (parameters.mode == 0) {
        if (adjustedFrameTotal < 1)
            adjustedFrameTotal = 0;

        const float ratio = detail::DivideFloat32(
            static_cast<float>(parameters.numerator),
            static_cast<float>(parameters.denominator));
        const float budget = static_cast<float>(adjustedFrameTotal);
        const float scaledBudget = detail::MultiplyFloat32(ratio, budget);
        const float biasedBudget = detail::AddFloat32(
            scaledBudget, kReservoirRoundingBias);
        units = ArithmeticShiftRight3(TruncateFloatToInt32(biasedBudget));
    }

    state->field_00 = Multiply32(units, 8);
    const float scaledReservoir = detail::MultiplyFloat32(
        static_cast<float>(units), scale);
    const std::int32_t scaledUnits = TruncateFloatToInt32(scaledReservoir);
    state->reservoirBits = Multiply32(scaledUnits, 8);
    state->reservoirLimitBits = state->field_00;

    const std::int32_t frameLengthUnits = ArithmeticShiftRight3(state->field_08);
    const std::int32_t frameProduct =
        Multiply32(frameLengthUnits, state->field_04);
    state->field_34 = frameProduct % state->field_0C;

    return nullptr;
}

void BindRecoveredReservoirOperations(FrameAssemblyBindings& bindings)
{
    bindings.maximumReservoirBits = &GetMaximumReservoirBits;
    bindings.channelElementBits = &SumChannelElementBitCosts;
    bindings.reservoirBitsForTarget = &AdvanceReservoirForTarget;
}

}  // namespace catb::aac::recovered
