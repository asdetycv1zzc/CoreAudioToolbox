#ifndef CATB_AAC_RECOVERED_TRANSFORM_STAGES_H
#define CATB_AAC_RECOVERED_TRANSFORM_STAGES_H

#include <cstdint>

namespace catb::aac::recovered {

// Two caller-owned float streams. The descriptor never owns either buffer.
// Pair descriptors must remain readable and unchanged for the duration of a call.
struct FloatPair {
    float* first;
    float* second;
};

// Recovered from 0x180469490. XOR masks are supplied as raw float bits.
// All buffers must cover the exact indices reached by count; overlap is allowed
// and the implementation retains the original load/store sequence.
void FoldDualPre(
    const float* a,
    const float* b,
    const float* coefficients,
    const FloatPair* scratchFirstPair,
    const FloatPair* scratchSecondPair,
    float scale,
    std::uint32_t count,
    std::uint32_t signXorMask);

// Recovered from 0x18046A2C0. This single-pair stage uses the same explicit
// coefficient scale and sign-bit binding as FoldDualPre.
void FoldSinglePre(
    const float* a,
    const float* b,
    const float* coefficients,
    const FloatPair* outputPair,
    float scale,
    std::uint32_t count,
    std::uint32_t signXorMask);

// Recovered from 0x180469D40. Each pair member is read-only; output is written
// in the order observed in the native scalar operations. The central count&3
// samples are left unwritten. Callers must supply every accessed address.
void MixMid(
    const FloatPair* inputPair,
    const float* coefficients,
    float* output,
    std::uint32_t count);

// Recovered from 0x18046AC60: MixMid followed by signXorMask XORs at the
// original odd-word positions. The caller binds the captured mask explicitly.
void MixPost(
    const FloatPair* inputPair,
    const float* coefficients,
    float* output,
    std::uint32_t count,
    std::uint32_t signXorMask);

// Positive auxiliary-selector bodies: 469750 / 46A460 / 46A180 / 46AD30.
// The owned analysis domain uses counts 128/1024 (multiples of sixteen).
// Each iteration retains the native four-value load/store batches. The post
// stage uses the captured 67A6F0 mask {80000000,0,80000000,0}.
void FoldDualPrePacked(
    const float* a, const float* b, const float* coefficients,
    const FloatPair* scratchFirstPair, const FloatPair* scratchSecondPair,
    float scale, std::uint32_t count, std::uint32_t signXorMask);
void FoldSinglePrePacked(
    const float* a, const float* b, const float* coefficients,
    const FloatPair* outputPair, float scale, std::uint32_t count,
    std::uint32_t signXorMask);
void MixMidPacked(
    const FloatPair* inputPair, const float* coefficients, float* output,
    std::uint32_t count);
void MixPostPacked(
    const FloatPair* inputPair, const float* coefficients, float* output,
    std::uint32_t count, std::uint32_t signXorMask);

}  // namespace catb::aac::recovered

#endif
