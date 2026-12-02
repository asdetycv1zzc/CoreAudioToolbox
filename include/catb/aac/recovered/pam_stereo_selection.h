#ifndef CATB_AAC_RECOVERED_PAM_STEREO_SELECTION_H
#define CATB_AAC_RECOVERED_PAM_STEREO_SELECTION_H

#include "psychoacoustic_kernels.h"
#include "psychoacoustic_model.h"

#include <cstdint>

namespace catb::aac::recovered {

using PamStereoErrorReporter = void* (*)(
    const char* fileName, int line, const char* functionName, void* error);

struct PamStereoSelectionMathBindings {
    void* context;
    // Retained for factory compatibility; scalar paths call pam_scalar_math directly.
    float (*sqrtFloat)(void* context, float value);
    float (*expFloat)(void* context, float value);
    float (*powFloat)(void* context, float base, float exponent);
    void (*logPair)(void* context, const float input[2], float output[2]);
    void (*expPair)(void* context, const float input[2], float output[2]);
};

enum class PamStereoSelectionFloatConstant : std::uint32_t {
    CorrelationInitialSum,   // 0x18063FAD4
    CurveInitialLimit,       // 0x18063FAF4
    CurveNegativeScale,      // 0x18063FAF0
    CurvePositiveScale,      // 0x18063AE98
    CurveMaximum,            // 0x180635B7C
    PostprocessDefault,      // 0x18063FB08
    PostprocessLimit,        // 0x1806374C8
    PostprocessKnee,         // 0x18063AE3C
    PostprocessLowerKnee,    // 0x1806374BC
    PostprocessScale,        // 0x18063FADC
    PostprocessUpperScale,   // 0x18063FAE0
    PairedExponentOffset,    // 0x18063FAEC
    PairedExponentScale,     // 0x18063FAE8
    PairedExponentBias,      // 0x18063FAE4
    PairedSmoothBias,        // 0x18063AE38
    PairedSmoothLimit,       // 0x1806374D8
    PairedSmoothFloor,       // 0x1806372B4
    PairedSmoothScale,       // 0x18063FB0C
    PairedNoiseScale,        // 0x1806372AC
    PairedNoiseOffset,       // 0x180636920
    PairedNoiseUpper,        // 0x18063FAFC
    PairedNoiseLower,        // 0x18063FAF8
    PairedNoiseFloor,        // 0x18063FAF4
    PairedVarianceScale,     // 0x18063AF64
    SpectrumScale,           // 0x1806374C8
    SpectrumCellAllowance,   // 0x1806374C4
    NegativeSignMask,        // 0x18063B620
    Count
};

struct PamStereoSelectionStaticData {
    // Raw DWORDs at 0x18063F9B8..0x18063FA00, inclusive (19 entries).
    const std::uint32_t* f9b8TableWords;
    std::uint32_t floatConstantBits[
        static_cast<std::uint32_t>(PamStereoSelectionFloatConstant::Count)];

    // Raw 128-bit constants loaded by the selector's packed helper paths.
    std::uint32_t mask636960[4];
    std::uint32_t vectorB810[4];
    std::uint32_t vectorB820[4];
    std::uint32_t vectorFB20[4];
    std::uint32_t vectorFB30[4];
    std::uint32_t vectorAFA0[4];
    std::uint32_t vectorFB10[4];
};

struct PamStereoSelectionBindings {
    const PamStereoSelectionStaticData* staticData;
    const PsychoacousticModelStaticData* encodedFloatModel;
    PamStereoSelectionMathBindings math;
    PsychoacousticErrorFactory errorFactory;
    PamStereoErrorReporter reportError;
    std::int32_t cpuSelector = 0;
};

// Original 40C700 dispatch. Positive selector uses 40CA00's 63FB10 input
// bias and reciprocal-square-root estimates; ranges must be multiples of four.
float ComputePamNormalizedCorrelation(
    std::int32_t begin, std::int32_t end,
    const float* first, const float* second,
    const PamStereoSelectionBindings& bindings);

// Restores 0x18040B270 and its paired analysis paths. Native layouts,
// pointers, the 19-word F9B8 table, scalar constants, and seven packed vectors must
// be complete; the encoded-float model table must contain the 64 captured words,
// and each conversion index must be in [0, 63]. Require firstBand == 0,
// 1..15 short bands, at most 8 short rows, no more than 124 long work entries,
// positive per-row channel counts, valid row strides/offsets/matrices, and finite
// positive samples for log plus finite nonnegative values for sqrt; DAZ must be
// disabled for subnormal log inputs. Scalar power/exp calls must stay within the
// contracts in pam_scalar_math.h. Scalar callback fields remain for composite-factory
// compatibility but are unused; packed pair services are the only math callbacks.
// Error handlers are required and must implement the corresponding native behavior.
void* UpdatePamStereoBandSelections(
    std::uint8_t* decisionState,
    std::uint8_t* bandState,
    std::uint8_t* pairedBandState,
    std::uint8_t* candidateStateA,
    std::uint8_t* candidateStateB,
    float* thresholdTable,
    std::int32_t firstBand,
    std::int32_t processingFlags,
    const PamStereoSelectionBindings& bindings);

}  // namespace catb::aac::recovered

#endif
