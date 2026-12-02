#ifndef CATB_AAC_RECOVERED_PAM_SCALAR_MATH_H
#define CATB_AAC_RECOVERED_PAM_SCALAR_MATH_H

namespace catb::aac::recovered {

// Original 6029D0 float(float,float), fixed to runtime zero. Preconditions:
// base is strictly positive and finite; exponent is finite. The original
// exponent +/-0 and +1 identities are supported. Otherwise the native computed
// double z (its logarithm polynomial times exponent) must satisfy
// bits(C059D1DA00000000) < z <= bits(40562E4300000000), with a finite float
// result. Final float rounding, including subnormal conversion, is retained.
// Positive subnormal inputs require DAZ disabled, as in the original packed
// float-to-double conversion. Negative/zero bases, nonfinite operands and
// native math-error paths are outside this contract. CE00's base is positive.
float EvaluatePamFloatPowerSelectorZero(float base, float exponent) noexcept;

// Original 6038A0 runtime-zero finite range-reduction path. Input is finite;
// its original double-scaled value input*bits(40571547652B82FE) must lie in
// [-9600,8192). Original SSE rounding and the final float conversion are kept.
// Overflow/underflow handler branches and the AVX/FMA backend are excluded.
float EvaluatePamNormalExpSelectorZero(float input) noexcept;

// Original 605CDC finite nonnegative SQRTSS path, including both signed zeros.
// Negative/nonfinite operands and the native error handler are excluded.
float EvaluatePamNonnegativeSqrtSelectorZero(float input) noexcept;

}  // namespace catb::aac::recovered

#endif
