#ifndef CATB_AAC_RECOVERED_ANALYSIS_PRIMITIVES_H
#define CATB_AAC_RECOVERED_ANALYSIS_PRIMITIVES_H

#include "analysis_window.h"

namespace catb::aac::recovered {

// Bind the selector-zero unit-stride multiply and process-region primitives
// used by the original analysis-window path.
const AnalysisWindowBindings& BackendZeroAnalysisWindowBindings() noexcept;

// Bind the cached native CPU selector for analysis-window unit-stride multiplies.
const AnalysisWindowBindings& NativeAnalysisWindowBindings() noexcept;

// Native selector-six AVX implementation reached through 0x180002250.
std::int32_t MultiplyWindowSamplesSelectorSix(
    float* lhs, float* rhs, float* output, int count) noexcept;

}  // namespace catb::aac::recovered

#endif
