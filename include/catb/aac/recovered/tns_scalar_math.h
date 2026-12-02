#ifndef CATB_AAC_RECOVERED_TNS_SCALAR_MATH_H
#define CATB_AAC_RECOVERED_TNS_SCALAR_MATH_H

namespace catb::aac::recovered {

// Original selector-zero double asin value path for finite |input| <= 1.
// Preserves signed zero, the exact endpoint constants, SQRTSD and the native
// rational-polynomial rounding order under the caller's current MXCSR.
// Unsupported nonfinite/out-of-domain inputs return a quiet-NaN marker.
// SSE status is retained; the CRT's x87 status bookkeeping, error callbacks
// and errno policy are outside this value interface.
double EvaluateTnsFiniteAsinSelectorZero(double input) noexcept;

// Original selector-zero double sine for finite TNS reconstruction angles
// around [-pi/2, pi/2], including the caller's original float rounding.
// Retains native short-range quadrant reduction and sine/cosine polynomials.
// The native inline branch requires |input| < 500000.0. Inputs at or beyond
// that cutoff, and nonfinite inputs, return a quiet-NaN marker.
// No host sin or replacement reduction is used.
double EvaluateTnsReducedSineSelectorZero(double input) noexcept;

}  // namespace catb::aac::recovered

#endif
