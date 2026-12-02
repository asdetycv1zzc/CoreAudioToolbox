#ifndef CATB_AAC_RECOVERED_PAM_CHANNEL_TOOLS_H
#define CATB_AAC_RECOVERED_PAM_CHANNEL_TOOLS_H

#include <cstddef>
#include <cstdint>

#include "psychoacoustic_kernels.h"
#include "pam_scalar_math.h"

namespace catb::aac::recovered {

using PamChannelErrorReporter = void* (*)(
    const char* fileName,
    int line,
    const char* functionName,
    void* error);

struct PamStereoSelectionBindings;

enum class PamChannelToolFloatConstant : std::uint32_t {
    MinimumSentinel,
    BoostThreshold,
    BoostMultiplier,
    ScalarEpsilon,
    RatioEpsilon,
    RatioFloor,
    RatioLowerBound,
    RatioCeiling,
    RatioStepFloor,
    NormalizationEpsilon,
    BlockFloorScale,
    DecibelOffset,
    OutputLevelOffset,
    AlternateLevelScale,
    DefaultLevelScale,
    PowerScale,
    PowerCap,
    HoldScale,
    HoldDecay,
    Count
};

struct PamChannelToolStaticData {
    // Captured 0x18063FB44 table, including its full 32-DWORD span.
    const std::uint32_t* ratioThresholdBits = nullptr;
    std::size_t ratioThresholdWordCount = 0;
    // Captured 0x18063FBC0 gain table, indices 0..30.
    const std::uint32_t* gainTableBits = nullptr;
    std::size_t gainTableWordCount = 0;
    std::uint32_t floatConstantBits[
        static_cast<std::uint32_t>(PamChannelToolFloatConstant::Count)]{};
    ApproximatePowerDbTableBindings powerDbTables{};
};

struct PamChannelToolBindings {
    PsychoacousticErrorFactory errorFactory = nullptr;
    PamChannelErrorReporter errorReporter = nullptr;
    // Atomic scalar power service used by the stereo refinement dependency.
    // Concrete original runtime-zero default; finite-domain preconditions are
    // stated in pam_scalar_math.h. A host may explicitly override this primitive.
    float (*power)(float base, float exponent) = &EvaluatePamFloatPowerSelectorZero;
    const PamChannelToolStaticData* staticData = nullptr;
    const PamStereoSelectionBindings* stereoSelection = nullptr;
};

const PamChannelToolStaticData& NativePamChannelToolStaticData() noexcept;

// Outer quality classes 0x20/0x40 dispatch the band-product CPU kernel;
// class 0x60 calls native 411A50 directly. Stereo refinement has an independent
// 411E70 dispatch. Captured table extents are supplied through `staticData`.
void* ProcessPamChannelsAndElements(
    const void* layoutDescription,
    void** channelTable,
    std::int32_t mode,
    void* context,
    const PamChannelToolBindings& bindings);

}  // namespace catb::aac::recovered

#endif
