#ifndef CATB_AAC_RECOVERED_SAMPLE_ARITHMETIC_H
#define CATB_AAC_RECOVERED_SAMPLE_ARITHMETIC_H

namespace catb::aac::recovered {

using UnitStrideMultiply = void (*)(float* lhs, float* rhs, float* out, int count);

// Original 0x1803FFC80. The all-unit-stride path calls the supplied target even
// for nonpositive count; its original implementation remains an external binding.
// Other paths preserve signed strides, wrapped offsets, and sequential stores.
void MultiplyStridedElements(
    float* lhs,
    int lhsStride,
    float* rhs,
    int rhsStride,
    float* out,
    int outStride,
    int count,
    UnitStrideMultiply unitStrideTarget);

}  // namespace catb::aac::recovered

#endif
