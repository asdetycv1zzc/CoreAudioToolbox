#include "pam_search_feedback.h"

#include "pam_commit.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template <typename T>
T Read(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

std::int32_t Signed(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t Subtract(std::int32_t left, std::int32_t right) noexcept
{
    return Signed(static_cast<std::uint32_t>(left) -
                  static_cast<std::uint32_t>(right));
}

std::int32_t ScaledInteger(std::int32_t value, float factor) noexcept
{
    return detail::TruncateFloatToInt32(
        detail::MultiplyFloat32(static_cast<float>(value), factor));
}

void RefineStepOnDirectionChange(PamSearchBudgetFeedback& state) noexcept
{
    // Original SQRTSD path, with the same binary64 sqrt then binary32 rounding.
    if (static_cast<double>(state.weightStep) < 0.6 &&
        (state.flags & 0x10u) != 0) {
        const double root = detail::SquareRootFloat64(
            static_cast<double>(state.weightStep));
        state.weightStep = static_cast<float>(root);
    }
}

}  // namespace

PamSearchBudgetBounds ResolvePamSearchBudgetBounds(
    const void* budgetState, const std::int32_t channelCount) noexcept
{
    PamSearchBudgetBounds bounds;
    std::int32_t cap;
    const std::uint32_t selector = Read<std::uint32_t>(budgetState, 0x364);
    if (selector - 1u < 3u) {
        bounds.anchorPassLimit = 8;
        cap = Read<std::int32_t>(budgetState, 0x444);
        const std::int32_t channelCap = channelCount * 0x1800;
        if (channelCap <= cap)
            cap = channelCap;
        bounds.targetBits = Read<std::int32_t>(budgetState, 0x448);
        if (bounds.targetBits < 1)
            bounds.targetBits = 0;
    } else {
        bounds.anchorPassLimit = 0x18;
        cap = Read<std::int32_t>(budgetState, 0x404);
        bounds.targetBits = Read<std::int32_t>(budgetState, 0x408);
    }
    bounds.maximumBits = Subtract(
        Read<std::int32_t>(budgetState, 0x44C),
        Read<std::int32_t>(budgetState, 0x3C0));
    if (cap < bounds.maximumBits)
        bounds.maximumBits = cap;
    return bounds;
}

PamSearchBudgetFeedback BeginPamSearchBudgetFeedback(
    const PamSearchBudgetBounds bounds, const float initialScoreWeight,
    const std::uint32_t initialFlags) noexcept
{
    PamSearchBudgetFeedback state{};
    state.bounds = bounds;
    state.flags = initialFlags & 0xFFFF3781u;
    state.initialScoreWeight = initialScoreWeight;
    ResetPamSearchWeightCycle(state);
    return state;
}

void ResetPamSearchWeightCycle(PamSearchBudgetFeedback& state) noexcept
{
    state.flags &= 0xFFFFFBAFu;
    state.weightIteration = 0;
    state.scoreWeight = state.initialScoreWeight;
    state.weightStep = 0.4f;  // Original 6374BC = 3ECCCCCD.
}

void BeginPamSearchWeightTrial(PamSearchBudgetFeedback& state) noexcept
{
    state.flags |= 0x20020u;
}

void ObservePamSearchCandidateColumns(
    PamSearchBudgetFeedback& state, const std::int32_t activeItems,
    const std::int32_t zeroColumns) noexcept
{
    if (activeItems > 0 && static_cast<float>(zeroColumns) <=
        detail::MultiplyFloat32(static_cast<float>(activeItems), 0.7f))
        state.flags &= 0xFFFFFFDFu;
}

bool AdvancePamSearchBudgetFeedback(
    PamSearchBudgetFeedback& state, void* budgetState,
    const std::int32_t actualBits,
    const bool anyChannelWithBothProgressFlagsClear) noexcept
{
    if ((state.flags & 0x2000u) == 0)
        return false;
    if ((state.flags & 0x100u) != 0)
        std::memcpy(static_cast<unsigned char*>(budgetState) + 0x40C,
                    &actualBits, sizeof(actualBits));
    if (actualBits < ScaledInteger(state.previousBits, 1.02f) &&
        state.previousBits < ScaledInteger(actualBits, 1.02f) &&
        (state.flags & 0x400u) == 0) {
        state.stablePasses = Signed(
            static_cast<std::uint32_t>(state.stablePasses) + 1u);
    } else {
        state.stablePasses = 0;
    }
    state.flags &= 0xFFFFFBFFu;
    state.previousBits = actualBits;
    if (state.bounds.maximumBits < actualBits) {
        if ((state.flags & 2u) != 0)
            state.flags |= 0x10u;
        state.flags = (state.flags & 0xFFFFFFF5u) | 4u;
        if ((state.flags & 0x22u) == 0x20u || state.stablePasses > 0 ||
            ScaledInteger(state.bounds.maximumBits, 1.3f) < actualBits ||
            (state.flags & 0x8000u) != 0)
            state.weightIteration = 0x31;
        if (state.negativeAnchorPasses > 0 && (state.flags & 0x4000u) == 0) {
            state.negativeAnchorPasses = 0;
            state.flags = (state.flags & 0xFFFFEFE5u) | 0xC004u;
            state.weightIteration = 0x31;
        } else if (state.weightIteration < 0x31) {
            RefineStepOnDirectionChange(state);
            state.scoreWeight = detail::MultiplyFloat32(
                state.scoreWeight, state.weightStep);
        }
    } else {
        if ((state.flags & 4u) != 0)
            state.flags |= 0x10u;
        if (actualBits < state.bounds.targetBits) {
            state.flags = (state.flags & 0xFFFFF7FFu) | 2u;
            if (anyChannelWithBothProgressFlagsClear) {
                state.flags |= 0x800u;
            } else if (state.positiveAnchorPasses == 0) {
                state.flags |= 8u;
            } else if ((state.flags & 0x4000u) == 0) {
                state.positiveAnchorPasses = 0;
                state.flags = (state.flags & 0xFFFFEFEDu) | 0xC004u;
                state.weightIteration = 0x31;
            }
            if (state.stablePasses < 2 && state.bounds.targetBits <=
                ScaledInteger(actualBits, 1.5f) &&
                (state.flags & 0x8000u) == 0) {
                if (state.weightIteration < 0x31) {
                    RefineStepOnDirectionChange(state);
                    state.scoreWeight = detail::DivideFloat32(
                        state.scoreWeight, state.weightStep);
                }
            } else {
                state.weightIteration = 0x31;
                if (state.stablePasses > 2)
                    state.flags = (state.flags & 0xFFFFEFFFu) | 0x4000u;
            }
        } else if ((state.flags & 0x1100u) == 0x1000u) {
            state.weightIteration = 0x1E;
            state.flags = (state.flags & 0xFFFFEFF1u) | 0x400u;
        } else {
            state.flags = (state.flags & 0xFFFFFEF7u) | 2u;
            return false;
        }
    }
    state.flags &= 0xFFFFFEFFu;
    if (state.weightIteration >= 0x31)
        return false;
    ++state.weightIteration;
    return true;
}

PamSearchAnchorAction ChoosePamSearchAnchorAction(
    PamSearchBudgetFeedback& state, const std::int32_t currentAnchor,
    const std::int32_t initialAnchor) noexcept
{
    if ((state.flags & 0x2000u) == 0)
        return PamSearchAnchorAction::EndSearch;
    const std::int32_t iteration = state.anchorIteration;
    state.anchorIteration = Signed(
        static_cast<std::uint32_t>(state.anchorIteration) + 1u);
    if (state.bounds.anchorPassLimit <= iteration ||
        Subtract(currentAnchor, initialAnchor) > 0x18) {
        if (((state.flags & 2u) != 0 && (state.flags & 0x20000u) != 0) ||
            iteration > 0x3B)
            return PamSearchAnchorAction::EndSearch;
        state.flags = (state.flags & 0xFFFFEFFFu) | 0x4000u;
    }
    if ((state.flags & 2u) == 0) {
        if ((state.flags & 0x4000u) == 0)
            state.flags |= 0x1000u;
        state.positiveAnchorPasses = Signed(
            static_cast<std::uint32_t>(state.positiveAnchorPasses) + 1u);
        state.scoreWeight = state.initialScoreWeight;
        return PamSearchAnchorAction::IncreaseAnchor;
    }
    if ((state.flags & 8u) != 0) {
        if ((state.flags & 0x4000u) == 0)
            state.flags |= 0x1000u;
        state.negativeAnchorPasses = Signed(
            static_cast<std::uint32_t>(state.negativeAnchorPasses) + 1u);
        state.scoreWeight = state.initialScoreWeight;
        return PamSearchAnchorAction::DecreaseAnchor;
    }
    return PamSearchAnchorAction::EndSearch;
}

std::int32_t ComputePamSearchPositiveAnchorStep(
    const PamSearchBudgetFeedback& state,
    const std::int32_t candidateCount) noexcept
{
    if ((state.flags & 0x8000u) != 0)
        return candidateCount > 1 ? 1 : candidateCount;
    const float fraction =
        ScaledInteger(state.bounds.maximumBits, 1.3f) < state.previousBits
        ? 0.5f : 0.3f;
    std::int32_t step = ScaledInteger(candidateCount, fraction);
    if (step < 1 && candidateCount > 0)
        step = 1;
    return step;
}

bool TryCommitPamSearchCandidates(
    void* owner, const std::uint32_t* channelBits,
    PamSearchBudgetFeedback& state, std::int32_t* nextChannelOrder,
    std::int32_t* nextChannelCount) noexcept
{
    if ((state.flags & 0x20000u) == 0)
        state.flags &= 0xFFFBFFFFu;
    const std::int32_t channels = Read<std::int32_t>(owner, 0xC0);
    const std::int32_t elements = Read<std::int32_t>(owner, 0x108);
    for (std::int32_t element = 0; element < elements; ++element) {
        std::uint32_t bits = 0;
        std::int32_t members[2];
        std::int32_t count = 0;
        for (std::int32_t index = 0; index < channels; ++index) {
            if (Read<std::int32_t>(
                    owner, 0x12C + static_cast<std::size_t>(index) * 4) == element) {
                bits += channelBits[index];
                members[count++] = index;
            }
        }
        const std::int32_t cap = count * 0x1599;
        if (cap < Signed(bits)) {
            for (std::int32_t index = 0; index < count; ++index)
                nextChannelOrder[index] = members[index];
            *nextChannelCount = count;
            state.bounds.maximumBits = cap;
            state.bounds.targetBits = ScaledInteger(cap, 0.75f);
            state.flags &= 0xFFFF3781u;
            state.previousBits = 0;
            state.stablePasses = 0;
            state.anchorIteration = 0;
            state.flags &= 0xFFFFFBAFu;
            state.weightIteration = 0;
            state.weightStep = 0.4f;
            // Unlike anchor movement, this outer repeat retains the current
            // scoreWeight. The native parent restores the initial weight only
            // on its positive/negative anchor branches.
            return false;
        }
    }
    state.flags &= 0xFFF7FFFFu;
    for (std::int32_t index = 0; index < channels; ++index) {
        auto* const channel = Read<unsigned char*>(
            owner, 0x178 + static_cast<std::size_t>(index) * 8);
        NormalizePamCommitScales(
            channel + 0x6A08,
            reinterpret_cast<std::int32_t*>(channel + 0x6460),
            reinterpret_cast<std::int32_t*>(channel + 0x6450));
        const auto entries = static_cast<std::size_t>(
            Read<std::int32_t>(channel, 0x6060)) *
            static_cast<std::size_t>(Read<std::int32_t>(channel, 0x56F0));
        SnapshotPamCommitValues(channel, entries * sizeof(std::int32_t));
    }
    auto* const ownerBytes = static_cast<unsigned char*>(owner);
    for (std::int32_t index = 0; index < channels; ++index) {
        const auto offset = static_cast<std::size_t>(index);
        const auto* const channel = Read<const unsigned char*>(
            owner, 0x178 + offset * 8);
        auto* const encoding = Read<unsigned char*>(owner, 0x2F0 + offset * 8);
        PublishPamGroupMetadata(channel + 0x6A08, encoding, owner);
        std::memcpy(ownerBytes + 0x2D0 + offset * 4,
                    channelBits + index, sizeof(std::uint32_t));
    }
    ownerBytes[0x33C] = 1;
    return true;
}

}  // namespace catb::aac::recovered
