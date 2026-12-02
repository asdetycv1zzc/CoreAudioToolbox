#ifndef CATB_AAC_RECOVERED_BACKEND_INTERMEDIATE_RUNTIME_H
#define CATB_AAC_RECOVERED_BACKEND_INTERMEDIATE_RUNTIME_H

#include "analysis_initialization.h"
#include "analysis_transform.h"
#include "transform_plan.h"

namespace catb::aac::recovered {

// Owned AAC analysis domain of native selectors 1..5: exponents 6/9, option 8.
// Tables, stage schedules and separate binary32 operations are recovered from
// the corresponding native C and checked against ASM. No backend substitution.
std::int32_t CreateOwnedIntermediateAnalysisPlan(
    void** output, std::uint32_t exponent, std::int32_t option,
    std::int32_t hint, std::int32_t backend);
std::int32_t RunIntermediateAnalysisForward(
    const float* real, const float* imaginary, float* outputReal,
    float* outputImaginary, ComplexTransformPlan* plan, void* workspace,
    std::int32_t backend);

// Complete the existing selector-0/6 bindings with native selectors 1..5.
const AnalysisInitializationBindings&
NativeCompleteAnalysisInitializationBindings() noexcept;
void BindNativeCompleteAnalysisForward(AnalysisNumericalBindings& bindings) noexcept;

}  // namespace catb::aac::recovered
#endif
