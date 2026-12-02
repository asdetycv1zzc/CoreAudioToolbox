#ifndef CATB_AAC_RECOVERED_TRANSFORM_PLAN_H
#define CATB_AAC_RECOVERED_TRANSFORM_PLAN_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

// Normalized view of the plan fields consumed by original 0x1801E51F0.
// The reserved fields retain the observed offsets without assigning meaning.
struct ComplexTransformPlan {
    std::int32_t kind;                         // +0x00, accepted value is 5
    std::int32_t exponent;                     // +0x04
    std::int32_t scaleEnabled;                 // +0x08, zero/nonzero selector
    std::uint32_t reserved_0c;                 // +0x0C
    std::uint32_t scaleBits;                   // +0x10
    std::uint32_t reserved_14;                 // +0x14
    std::int32_t workspaceBytes;               // +0x18
    std::uint32_t reserved_1c[4];              // +0x1C..+0x2B
    void* permutationTable;                     // +0x30
    void* stageCoefficients;                     // +0x38
};

using SmallTransform = void (*)(void*, void*, void*, void*);
using ScaledSmallTransform = void (*)(void*, void*, void*, void*, std::uint32_t);
using PermuteInPlace = void (*)(void*, std::uint32_t, void*);
using PermuteCopy = void (*)(void*, void*, std::uint32_t, void*);
using ComplexButterflyStage = void (*)(float*, float*, std::int32_t, void*);
using ScaleTransformBuffer = void (*)(float, float*, std::uint32_t);
using LargeComplexTransform = void (*)(
    ComplexTransformPlan*, void*, void*, void*, void*, std::int32_t, void*);
using TransformWorkspaceAllocate = void* (*)(std::int32_t);
using TransformWorkspaceRelease = void (*)(void*);

struct BackendVariantZeroBindings {
    // Supply signed-index-biased tables if negative plan exponents are valid.
    const SmallTransform* smallUnscaled;
    const ScaledSmallTransform* smallScaled;
    PermuteInPlace permuteInPlace;
    PermuteCopy permuteCopy;
    ComplexButterflyStage butterflyStage;
    ScaleTransformBuffer scaleBuffer;
    LargeComplexTransform largeTransform;
    TransformWorkspaceAllocate allocateWorkspace;
    TransformWorkspaceRelease releaseWorkspace;
};

// Executes only backend selector variant 0 of the plan-driven transform stages;
// it preserves callback boundaries but does not supply the specialized kernels,
// tables, or complete AAC MDCT/window pipeline.
std::int32_t RunBackendVariantZeroPlan(
    void* firstInput,
    void* secondInput,
    void* firstOutput,
    void* secondOutput,
    ComplexTransformPlan* plan,
    void* workspace,
    const BackendVariantZeroBindings& bindings);

}  // namespace catb::aac::recovered

#endif
