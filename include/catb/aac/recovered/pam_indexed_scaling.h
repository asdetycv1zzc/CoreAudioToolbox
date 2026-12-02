#ifndef CATB_AAC_RECOVERED_PAM_INDEXED_SCALING_H
#define CATB_AAC_RECOVERED_PAM_INDEXED_SCALING_H

#include <cstdint>

namespace catb::aac::recovered {

// Original selector-zero 0x180001BD0. Returns -8 for a null buffer, -6 for
// nonpositive count and 0 on success. Unity uses the native forward-copy order;
// zero clears the destination. Other values use the recovered scalar/SIMD scale.
std::int32_t ScalePamFloatBufferSelectorZero(
    const float* source, float multiplier, float* destination,
    std::int32_t count) noexcept;

// Copies DWORD representations with the native forward-copy overlap order.
std::int32_t CopyPamFourByteBufferSelectorZero(
    const void* source, void* destination, std::int32_t count) noexcept;

// Original 0x1804076C0 processIndexedScales binding. The packed offsets table
// stores 120 sample offsets followed by 120 element counts. This implementation
// explicitly selects selector-zero ScaleFloatBuffer behavior; it does not read
// or emulate the target's runtime selector. The caller must provide valid table
// indices and source/destination storage for every reached physical index.
void ProcessPamIndexedScales(
    std::int32_t rowStride,
    std::int32_t rowCount,
    std::uint32_t runLength,
    const std::int32_t* offsets,
    void* firstBuffer,
    void* secondBuffer,
    const std::int32_t* scaleValues,
    const std::int32_t* flags);

}  // namespace catb::aac::recovered

#endif
