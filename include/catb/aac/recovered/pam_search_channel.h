#ifndef CATB_AAC_RECOVERED_PAM_SEARCH_CHANNEL_H
#define CATB_AAC_RECOVERED_PAM_SEARCH_CHANNEL_H

#include "encoder_flow.h"
#include "scalar_logarithm.h"

#include <cstdint>

namespace catb::aac::recovered {

struct PamSearchBudgetFeedback;
enum class PamSearchAnchorAction;

struct PamSearchWeightTrialChannel {
    std::int32_t channelIndex;
    std::int32_t candidateCount;
    const std::uint8_t* keys;
    std::int32_t keyCount;
    std::uint32_t mode;
    bool positiveProgress;
    bool negativeProgress;
    // Parent 3E7AE0 retains this across estimate and exact-materialization trials.
    std::int32_t* finalColumn = nullptr;
};

struct PamSearchWeightTrialResult {
    std::uint32_t totalBits;
    bool repeatWeightTrial;
};

// Original 4071E0 CPU dispatch. Positive selector uses 4074A0's four running
// lane sums and (lane3+lane1)+(lane2+lane0) reduction; otherwise uses 407290.
// The finite, four-aligned source/record domain below applies to both paths.
bool ComputePamBandDistortions(
    const float* originalMagnitudes, const std::uint32_t* quantized,
    const float* reconstructionLookup, const void* bandRecords,
    std::int32_t scaleAnchor, const std::int32_t* bandScales,
    float* distortions, std::uint32_t activeColumns,
    std::uint32_t rowStride, std::uint32_t rowCount,
    std::int32_t cpuSelector) noexcept;

// Original scalar 407290, selected by 4071E0. Reconstructs four unsigned
// quantizer indices at a time through the owner's 8192-float lookup, accumulates
// squared errors with native float32 group rounding, and multiplies by each
// 0x28-byte band record's +0x20 value. Only active columns receive writes.
//
// Native storage preconditions: valid nonoverlapping source/output planes,
// finite intermediates, anchor-minus-scale in [-159,159], rowCount <=8,
// activeColumns <=rowStride, and every accessed band index <120. Returns false
// before lookup if a quantized index is outside the 8192-float table. Each band
// must have a nonempty, four-aligned range; its endpoint is the NEXT record's
// start DWORD, including the sentinel after the last processed band. The
// original has no scalar remainder or empty-band fallback. The last-scale cache
// starts at INT_MAX with factor zero, as in the source.
bool ComputePamBandDistortionsSelectorZero(
    const float* originalMagnitudes, const std::uint32_t* quantized,
    const float* reconstructionLookup, const void* bandRecords,
    std::int32_t scaleAnchor, const std::int32_t* bandScales,
    float* distortions, std::uint32_t activeColumns,
    std::uint32_t rowStride, std::uint32_t rowCount) noexcept;

struct PamSearchChannelEvaluation {
    std::uint32_t bitCount;
    std::int32_t zeroColumns;
};

// Original 3EA9A0, scoped to the observed selector-zero path. Requantizes the
// current channel workspace, computes band distortions, writes seed logarithms,
// fills preferred raw coding-cost rows, and copies/pads the 120-entry cost vector.
// expandedOwner is the initialized owner that holds the expanded cost-table
// pointer at +0x330 and reconstruction lookup at +0x344. outputScores and
// outputCosts each cover 120 entries. Fresh channel+0x91A0 distortions are
// transformed into outputScores, leaving the distortion array unchanged.
// Returns false when a quantized index exceeds the reconstruction table.
bool RecomputePamSearchChannelSelectorZero(
    const void* expandedOwner, void* channel,
    float* outputScores, std::int32_t* outputCosts);

// Exact 3EA9A0 -> 3EB1B0 cache-column composition. Recomputes the channel, then
// stores the resulting scores and raw costs in channel+0x9380 at the requested
// column. keys/keyCount follow StorePamSearchCacheColumn's row mapping contract.
bool RecomputeAndStorePamSearchCacheColumnSelectorZero(
    const void* expandedOwner, void* channel, float* scoreScratch,
    float cacheWeight, std::int32_t column, const std::uint8_t* keys,
    std::int32_t keyCount);

// Original 3E7AE0 baseline column setup after 40B120->409100: consume the
// existing G+0x91A0 distortion results, transform them into initial scores,
// build the preferred raw-cost context, and copy its row costs. Both output
// arrays cover 120 entries; scores beyond +0x6058 are zero-padded and costs
// beyond physical rows use 1000. Requires scoreCount and physical row count in
// 0..120 and valid owner/channel tables.
void PreparePamSearchCacheBaselineSelectorZero(
    const void* expandedOwner, void* channel,
    float* initialScores, std::int32_t* initialCosts);

struct PamSearchChannelCacheInitialization {
    std::int32_t availableAnchorSteps;
    bool hasActiveItems;
    bool clearPositiveProgress;
    bool valid;
};

// Original 3E7AE0 per-channel cache startup after the all-channel
// 40B120/409100 prepass: consume existing quantized values and +0x91A0
// distortions, establish 407D30/40A6E0 baseline scores, obtain the 409C10
// anchor-step bound, raise short windows to ten columns, and initialize G+9380
// column 0 plus nine lower-anchor columns. stableSeedScores is caller-owned
// 120-entry score scratch overwritten by every recomputation. Empty channels
// do not touch their cache or scratch. valid is false when a trial quantized
// value cannot be reconstructed by the lookup table.
PamSearchChannelCacheInitialization InitializePamSearchChannelCacheSelectorZero(
    const void* expandedOwner, void* channel, float cacheWeight,
    const std::uint8_t* keys, std::int32_t keyCount,
    float* stableSeedScores, ScalarLogErrorHandler logError);

// Original 3E7AE0 cache prefill: store the caller's baseline in column 0, then
// lower +0x6450 for columns 1..9, recompute/store each column, and restore the
// baseline anchor. initialScores/initialCosts are the already computed baseline;
// scoreScratch is overwritten with each trial's fresh distortion logarithms;
// it may alias initialScores, which is consumed before trial recomputation.
// It must not overlap channel+0x91A0.
bool PrefillPamSearchAnchorCacheSelectorZero(
    const void* expandedOwner, void* channel, float cacheWeight,
    const std::uint8_t* keys, std::int32_t keyCount,
    const float* initialScores, const std::int32_t* initialCosts,
    float* scoreScratch);

struct PamSearchAnchorCacheMove {
    std::int32_t anchor;
    std::int32_t columnCount;
    bool exhausted;
    bool negativeProgress;
    bool valid;
};

enum class PamSearchCacheDirection {
    IncreaseAnchor,
    DecreaseAnchor,
};

// Native anchor movement slides retained score/cost pairs and recomputes newly
// exposed columns through 3EA9A0/3EB1B0. A zero step is valid only for
// DecreaseAnchor and refreshes every column. Native cache-column ranges are
// supplied by the parent search; this helper does not clamp or reject anchors.
// valid is false only when a newly materialized channel evaluation fails.
PamSearchAnchorCacheMove ShiftPamSearchAnchorCacheSelectorZero(
    const void* expandedOwner, void* channel, float* scoreScratch,
    float cacheWeight, const std::uint8_t* keys, std::int32_t keyCount,
    std::int32_t oldColumnCount, std::int32_t newColumnCount,
    std::int32_t step, PamSearchCacheDirection direction,
    ScalarLogErrorHandler logError);

struct PamSearchAnchorChannelState {
    std::int32_t channelIndex;
    std::int32_t initialAnchor;
    std::int32_t availableAnchorSteps;
    std::int32_t candidateCount;
    const std::uint8_t* keys;
    std::int32_t keyCount;
    float* scoreScratch;
    std::uint32_t mode;
    bool positiveProgress;
    bool negativeProgress;
};

// Chooses the next native anchor direction from the completed weight feedback,
// applies per-channel positive (0.3/0.5) or negative (6/1) steps, slides/refills
// caches, updates available windows/progress bytes, and resets the weight cycle.
// Channels are mutable caller-owned records in native processing order; their
// initialAnchor values capture post-initialization anchors. Returns EndSearch
// without modifying channel records when no further anchor pass is selected.
PamSearchAnchorAction AdvancePamSearchAnchorStageSelectorZero(
    void* owner, PamSearchBudgetFeedback& feedback,
    PamSearchAnchorChannelState* channels, std::int32_t channelCount,
    float cacheWeight, ScalarLogErrorHandler logError);

// Actual candidate evaluation from 3E7AE0: partition current values, generate
// the cross-band candidate, merge/pad both values and change flags, apply
// indexed scales, quantize, restore signs, compute real grouped bit costs and
// preserve the resulting scales at channel+0x6460. zeroColumns is the parent's
// pre-adjustment feedback count. It does not commit scales to +0x6090 or write
// owner budget totals; the complete loop chooses when to publish them.
//
// The initialized native owner/channel layouts and all dependency contracts
// apply. channelIndex is 0..1, keyCount is 1..120, keys exactly match the
// channel's ordinary-band partition, and physical rowStride*rowCount <=120.
// Candidate and delta bounds are those of pam_search_cache.h. The actual-cost
// phase additionally requires valid codebook/scalefactor ranges and tables.
// All scalar transform/quantizer selectors explicitly use backend zero.
PamSearchChannelEvaluation EvaluatePamSearchScaleCandidateSelectorZero(
    void* owner, std::int32_t channelIndex, std::int32_t candidateCount,
    float scoreWeight, const std::uint8_t* keys, std::int32_t keyCount,
    std::uint32_t mode, ScalarLogErrorHandler logError,
    std::int32_t* finalColumn = nullptr, bool reuseFinalColumn = false,
    float* scaledScratch = nullptr);

// Executes one 3E7AE0 weight trial across the selected mono/stereo channels.
// Flags 1100==1000 select the cached-cost estimate branch, leaving spectra and
// committed-scale scratch untouched; bit 400 materializes that retained path
// without rerunning its candidate search. Other trials reevaluate actual bits.
// Records selected-channel bits and zero-column feedback, then advances the
// native weight state. Inputs
// list selected owner channels in native processing order; channelBits is indexed
// by channelIndex, covers every owner channel, and must be zeroed before the first
// trial. Only selected entries are overwritten, preserving other element bits
// across the native per-element ceiling retry.
PamSearchWeightTrialResult EvaluatePamSearchWeightTrialSelectorZero(
    void* owner, const PamSearchWeightTrialChannel* channels,
    std::int32_t channelCount, PamSearchBudgetFeedback& feedback,
    void* budgetState, ScalarLogErrorHandler logError,
    std::uint32_t* channelBits, float* scaledScratch = nullptr);

// Runs the optimized weight/anchor loop and final per-element ceiling retry over
// already initialized channels and caches. feedback must come from
// BeginPamSearchBudgetFeedback; channel states cover each owner channel exactly
// once, and channelBits must be zero-initialized and cover every owner channel.
// Initializes no native owner/channel state; returns true only after TryCommit
// publishes the committed scales and bit totals. Returns false if a cache move
// would address outside the captured PAM scale-table domain.
bool RunPamSearchFeedbackLoopSelectorZero(
    void* owner, void* budgetState, PamSearchBudgetFeedback& feedback,
    PamSearchAnchorChannelState* channels, std::int32_t channelCount,
    float cacheWeight, ScalarLogErrorHandler logError,
    std::uint32_t* channelBits);

// Original optimized 3E7AE0 entry for the independent mono/stereo library path.
// Prepares each channel from workTable, builds keys and scale anchors, initializes
// the per-channel baseline/search caches, resolves frame budget bounds, then runs
// the weight/anchor/commit loop. Requires native owner/work/budget layouts for
// 1..2 channels and valid finite selector-zero channel inputs. Returns null on
// success or the native invalid-parameter error for a null owner/out-of-domain count.
void* RunPamOptimizedSearchSelectorZero(
    void* owner, void* const* workTable, void* budgetState,
    float initialScoreWeight, float cacheWeight,
    ScalarLogErrorHandler logError, EncoderErrorFactory createError);

}  // namespace catb::aac::recovered

#endif
