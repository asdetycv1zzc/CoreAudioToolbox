#ifndef CATB_AAC_RECOVERED_ANALYSIS_TRANSFORM_H
#define CATB_AAC_RECOVERED_ANALYSIS_TRANSFORM_H

#include "analysis_window.h"
#include "transform_stages.h"

#include <cstdint>

namespace catb::aac::recovered {

// Original 0x1801E4A50 / 0x1801E4A70 call shape. The dispatcher has its own
// CPU/backend selector (0x180813090), separate from the auxiliary selector below.
using AnalysisBackendDispatch = void (*)(
    float* firstInput, float* secondInput, float* firstOutput, float* secondOutput,
    void* plan, void* workspace);

struct AnalysisComplexStageBindings {
    AnalysisBackendDispatch forwardDispatch;
    AnalysisBackendDispatch inverseDispatch;
};

struct AnalysisNumericalBindings {
    // Original 0x1807F8940. -1 invokes the initializer; its return value chooses
    // that stage. The selector is read again before each subsequent stage.
    const std::int32_t* auxiliarySelector;
    std::int32_t (*initializeAuxiliarySelector)();
    AnalysisComplexStageBindings complex;

    // Observed immutable DWORDs: 0x1806372A8=0x40000000 and
    // 0x18063B620=0x80000000. Explicit values also permit controlled bindings.
    float preScale = 2.0f;
    std::uint32_t signXorMask = 0x80000000u;

    // Required only when the reached auxiliary selector is positive. These are
    // normalized C++ boundaries for 469750 / 46A460 / 46A180 / 46AD30;
    // executable addresses are not embedded in this library.
    decltype(&FoldDualPre) alternateDualPre = nullptr;
    decltype(&FoldSinglePre) alternateSinglePre = nullptr;
    decltype(&MixMid) alternateMid = nullptr;
    decltype(&MixPost) alternatePost = nullptr;
};

// Original 0x1804B17C0. state +0x10 holds a {plan,workspace} pointer; unsigned
// state +8 gates dispatch at 0x01000000. Valid nonnull holder storage is required:
// the native null-holder branch reads address zero rather than returning an
// error constant. Reached backend results are ignored, as in the original.
std::uint32_t RunAnalysisComplexStage(
    void* state, const FloatPair* inputs, const FloatPair* outputs, int direction,
    const AnalysisComplexStageBindings& bindings);

// Original 0x18046AE80 / 0x18046B040. These execute actual generic numerical
// pre/mid/post stages and preserve one/two complex-stage calls and auxiliary
// selection order. descriptor +0x20 supplies coefficients; +8 is an embedded
// central-stage state, not the coefficient pointer or ComplexTransformPlan.
// Coefficients, plan/backend kernels and all reached bindings must be valid.
// Lengths must fit the original 8192/4096-byte scratch and numerical stage
// domains; the original does not add a size guard. Zero coefficient pointers
// return 0x21737474; central-stage status is deliberately not propagated.
std::uint64_t RunDualBufferAnalysisTransform(
    AnalysisTransformDescriptor* descriptor, float* first, float* second,
    const AnalysisNumericalBindings& bindings);
std::uint64_t RunSingleBufferAnalysisTransform(
    AnalysisTransformDescriptor* descriptor, float* first, float* second,
    const AnalysisNumericalBindings& bindings);

}  // namespace catb::aac::recovered

#endif
