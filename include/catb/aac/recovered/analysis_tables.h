#ifndef CATB_AAC_RECOVERED_ANALYSIS_TABLES_H
#define CATB_AAC_RECOVERED_ANALYSIS_TABLES_H

#include "analysis_window.h"

#include <cstdint>

namespace catb::aac::recovered {

// shape is the recovered getter selector: 0 uses 0x18046B370 and 1 uses
// 0x18046B340. Supported window sizes are 1024 and 128; other inputs return
// nullptr. Returned coefficient storage must be treated as immutable.
const float* NativeAnalysisWindowCoefficients(
    std::uint32_t shape, std::uint32_t sampleCount) noexcept;

// Supported transform sizes are 1024, 128, 256, and 320. Other sizes return
// nullptr. The table values are retained as captured IEEE-754 float bits.
const float* NativeAnalysisTransformCoefficients(
    std::uint32_t sampleCount) noexcept;

// Original 0x1807FA6A0 seed consumed by the backend-zero table producer with
// seed exponent 10. The first 257 float values (indices 0..256) are valid seed
// entries; captured alignment bytes after them have no seed semantics.
const float* NativeBackendZeroStageSeed() noexcept;

// Convenience binding for existing analysis state. It only writes the four
// window pointers and each transform descriptor's pointer at byte offset 0x20;
// it is not a substitute for the original state initialization. Returns false
// without modifying state when any requested table is unavailable.
bool BindNativeAnalysisTables(AnalysisWindowState* state) noexcept;

}  // namespace catb::aac::recovered

#endif
