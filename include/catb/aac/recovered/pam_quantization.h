#ifndef CATB_AAC_RECOVERED_PAM_QUANTIZATION_H
#define CATB_AAC_RECOVERED_PAM_QUANTIZATION_H

#include "scalar_math.h"

#include <cstdint>

namespace catb::aac::recovered {

// Captured 484-byte scale window contains 121 DWORDs. Positive quotient
// indexing starts at word 40; negative quotient indexing starts at word 0.
inline constexpr std::int32_t kPamCapturedScaleTableWordCount = 121;
inline constexpr std::int32_t kPamPositiveQuotientBaseWord = 40;

struct PamMagnitudeSignBindings {
    std::uint64_t magnitudeMaskBits;
    double (*scalarTransform)(double);
};

// scalarTransform must provide the original 0x180602448 call behavior.
// It is invoked twice per element, with a float rounding between the calls.
PamMagnitudeSignBindings NativePamMagnitudeSignBindings(
    double (*scalarTransform)(double)) noexcept;
int BuildPamMagnitudeSignProducts(
    const float* source,
    float* magnitudes,
    unsigned char* signs,
    float* products,
    int count,
    const PamMagnitudeSignBindings& bindings);

// Uses the captured magnitude mask and the recovered SQRTSD/error-routing
// implementation instead of an external scalar transform callback.
int BuildPamMagnitudeSignProducts(
    const float* source,
    float* magnitudes,
    unsigned char* signs,
    float* products,
    int count,
    const SqrtErrorBindings& bindings);

// Original 41A690, reached by 41A460 for a positive auxiliary selector.
// Uses the captured float masks/bias and RSQRTPS/RCPPS refinement, not the
// scalar double-sqrt formula. A nonpositive count accesses no buffer. For a
// positive count the source, magnitude and product planes must cover count
// rounded up to four floats; signs must cover count rounded up to sixteen
// bytes, matching the original overlapping four-lane final block.
int BuildPamMagnitudeSignProductsPacked(
    const float* source, float* magnitudes, unsigned char* signs,
    float* products, int count);

struct PamScaledBlockBindings {
    const float* negativeFraction;
    const float* negativeQuotient;
    const float* positiveFraction;
    const float* positiveQuotient;
    float bias;
    const int* mode;
    int (*queryMode)();
};

// Validates the scaled-block anchor against the captured quotient-table domain.
// The native initial anchor clamp is separately [-100,155].
bool IsPamScaledBlockScaleSupported(std::int32_t scaleValue) noexcept;

// Original 407290's reconstruction factor, using only the captured quarter-step
// fractions at 63F110/63F120 and the 40-entry quotient planes.
// The signed anchor-minus-band-scale difference must be in [-159,159].
float ComputePamQuarterScaleFactor(std::int32_t scaleDifference) noexcept;

// Uses only the captured fractional tables and 40-entry quotient planes.
// Mode is read after factor calculation; queryMode is called only when that
// single mode read equals -1.
PamScaledBlockBindings NativePamScaledBlockBindings(
    const int* mode,
    int (*queryMode)()) noexcept;
void DispatchPamScaledBlock(
    int scaleValue,
    unsigned int count,
    void* firstBuffer,
    void* secondBuffer,
    const PamScaledBlockBindings& bindings);
void DispatchPamScaledBlock(
    int scaleValue,
    unsigned int count,
    void* firstBuffer,
    void* secondBuffer,
    const int* mode,
    int (*queryMode)());

// Original 0x180418100. Prefix elements use CVTTSS2SI32 and retain the low
// 16 bits; four-element blocks use CVTTSS2SI64 and store the low 32 bits.
// The prefix follows count's low two bits before the signed count check.
void ConvertPamScaledValues(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count);

// Original 0x180418210. Complete blocks use CVTTPS2DQ; the scalar tail uses
// CVTTSS2SI32 and retains the low 16 bits. A nonpositive count accesses neither
// buffer. These two entry points intentionally retain their distinct conversions.
void ConvertPamScaledValuesPacked(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count);

}  // namespace catb::aac::recovered

#endif
