#ifndef CATB_AAC_RECOVERED_PAM_SEARCH_FEEDBACK_H
#define CATB_AAC_RECOVERED_PAM_SEARCH_FEEDBACK_H

#include <cstdint>

namespace catb::aac::recovered {

struct PamSearchBudgetBounds {
    std::int32_t maximumBits;
    std::int32_t targetBits;
    std::int32_t anchorPassLimit;
};

// Budget selection from optimized main 3E7AE0. Modes 1..3 use +444/+448,
// cap the upper value at channelCount*6144 and allow eight anchor passes.
// Mode zero uses +404/+408 and 24 passes. The remaining frame allowance
// (+44c minus +3c0) also caps the upper bound. channelCount is 1..2.
PamSearchBudgetBounds ResolvePamSearchBudgetBounds(
    const void* budgetState, std::int32_t channelCount) noexcept;

// Explicit state for the native optimized loop's weight-search region.
// Raw flags keep their original bit positions so the surrounding anchor/cache
// control can preserve them. Counts refer to native anchor directions, not to
// inferred bitrate modes. All arithmetic inputs/intermediates must be finite;
// weightStep must be positive. The caller supplies initialized native storage.
struct PamSearchBudgetFeedback {
    PamSearchBudgetBounds bounds;
    std::uint32_t flags;
    std::int32_t previousBits;
    std::int32_t stablePasses;
    std::int32_t weightIteration;
    std::int32_t anchorIteration;
    std::int32_t positiveAnchorPasses;
    std::int32_t negativeAnchorPasses;
    float initialScoreWeight;
    float scoreWeight;
    float weightStep;
};

// initialFlags includes the channel-prefill and outer-loop flags established
// by 3E7AE0. This resets the native outer cycle and first weight cycle.
PamSearchBudgetFeedback BeginPamSearchBudgetFeedback(
    PamSearchBudgetBounds bounds, float initialScoreWeight,
    std::uint32_t initialFlags) noexcept;

// Starts a weight cycle after the surrounding code changes anchors/caches.
// Retains stability/history/anchor counters and restores the initial weight.
void ResetPamSearchWeightCycle(PamSearchBudgetFeedback& state) noexcept;

// Call before evaluating each trial, then observe each nonempty channel's
// returned zero-column count. The native sparse-choice gate is 0.7f.
void BeginPamSearchWeightTrial(PamSearchBudgetFeedback& state) noexcept;
void ObservePamSearchCandidateColumns(
    PamSearchBudgetFeedback& state, std::int32_t activeItems,
    std::int32_t zeroColumns) noexcept;

// Original 3E7AE0 weight-feedback region (3E892B..3E8B88). Writes the first
// observed total at budgetState+40c when native flag 100 is present. The bool
// is true exactly when a selected channel's two native progress bytes are both
// zero. Returns true to evaluate another trial at the updated scoreWeight;
// false returns control to the surrounding anchor/termination stage.
// weightIteration is 0..49: at most 49 retries follow the initial evaluation.
// Candidate generation, anchor movement and final commit are separate stages.
bool AdvancePamSearchBudgetFeedback(
    PamSearchBudgetFeedback& state, void* budgetState,
    std::int32_t actualBits, bool anyChannelWithBothProgressFlagsClear) noexcept;

enum class PamSearchAnchorAction {
    EndSearch,
    IncreaseAnchor,
    DecreaseAnchor,
    // A newly exposed cache column could not be evaluated.
    EvaluationFailure,
};

// Original 3E8B88..3E8C05 / 3E8DC4..3E8DF1. Called after a weight cycle
// ends. Applies the 8/24-pass limits, the anchor-distance limit and the native
// 60-cycle ceiling, then chooses the next anchor direction. currentAnchor and
// initialAnchor are the loop-wide last-channel values used by the parent.
// A movement increments its direction counter and restores the initial weight;
// the caller moves/refills caches before ResetPamSearchWeightCycle.
PamSearchAnchorAction ChoosePamSearchAnchorAction(
    PamSearchBudgetFeedback& state, std::int32_t currentAnchor,
    std::int32_t initialAnchor) noexcept;

// Native positive-anchor step: trunc(width*0.3f), or trunc(width*0.5f) for
// cost > trunc(upper*1.3f), at least one for a positive width. Native flag8000
// restricts the step to at most one. candidateCount is 0..10.
std::int32_t ComputePamSearchPositiveAnchorStep(
    const PamSearchBudgetFeedback& state,
    std::int32_t candidateCount) noexcept;

// Checks channel-to-element mappings and the native 5529-bit-per-channel
// element ceiling. The over-cap path selects that element's channels,
// replaces upper/target bounds (target = trunc(upper*0.75f)), resets the outer
// search cycle while retaining the current weight and anchor-direction counts,
// and returns false.
//
// On true, normalizes committed scales, copies them to channel+6090, publishes
// group metadata/bit totals and marks owner+33c ready. Requires initialized
// native layouts, 1..2 channels, valid mappings, all per-channel bit counts,
// and at most 120 physical scale entries per channel. Output order/count and
// bit-count storage must be mutually disjoint and separate from owner/state.
bool TryCommitPamSearchCandidates(
    void* owner, const std::uint32_t* channelBits,
    PamSearchBudgetFeedback& state, std::int32_t* nextChannelOrder,
    std::int32_t* nextChannelCount) noexcept;

}  // namespace catb::aac::recovered

#endif
