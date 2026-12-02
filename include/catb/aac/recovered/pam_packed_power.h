#ifndef CATB_AAC_RECOVERED_PAM_PACKED_POWER_H
#define CATB_AAC_RECOVERED_PAM_PACKED_POWER_H

namespace catb::aac::recovered {

// The four original float values at native 0x180637500, retained as raw bits
// in the implementation. The returned storage has process lifetime.
const float* NativePamPackedPowerExponent() noexcept;

// Four-lane selector-zero kernel dispatched by native 0x1805F6BB0 to
// 0x1805F7110. Each pointer addresses at least four floats; inputs are read
// before any output is written, so output may alias either input.
// Supported caller domain: the four consecutive integer bases used by the
// PAM lookup constructor (0 through 8191, converted to float), with the
// corresponding original exponent vector at 0x180637500. Arithmetic keeps
// the current MXCSR rounding mode; floating-point exceptions must be masked.
// The positive lanes stay within the original finite fast-path thresholds;
// +zero uses the original finite, positive-exponent repair branch. Other
// inputs are outside this interface's contract. Compile with contraction and
// unsafe floating-point reassociation disabled.
void EvaluatePamPackedPowerSelectorZero(const float* base,
                                       const float* exponent,
                                       float* output) noexcept;

}  // namespace catb::aac::recovered

#endif
