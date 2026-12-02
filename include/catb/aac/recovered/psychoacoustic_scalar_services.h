#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_SCALAR_SERVICES_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_SCALAR_SERVICES_H

namespace catb::aac::recovered {

// Original local 3C9110 numerical kernel, fixed to runtime-zero SSE. The input
// must be positive and finite. Normal/subnormal inputs, the near-one path and
// the mask-derived 257-row lookup are supported; subnormal inputs require DAZ
// disabled. Original double arithmetic and current SSE rounding are retained.
// Nonpositive/nonfinite handlers and the alternative AVX/FMA path are excluded.
double EvaluatePamPositiveDoubleLog10(double input) noexcept;

// Original local floor(double) at 602918: round toward negative infinity.
// Supports every finite input of either sign, including signed zeros, which
// retain their original sign. Uses the native fraction mask and negative
// fractional correction; the NaN handler is outside this finite contract.
double EvaluatePamModelRounding(double input) noexcept;

}  // namespace catb::aac::recovered

#endif
