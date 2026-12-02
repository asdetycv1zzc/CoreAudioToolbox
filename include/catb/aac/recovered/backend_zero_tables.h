#ifndef CATB_AAC_RECOVERED_BACKEND_ZERO_TABLES_H
#define CATB_AAC_RECOVERED_BACKEND_ZERO_TABLES_H

#include <cstdint>

namespace catb::aac::recovered {

// Original 0x1801AF3F0. Writes the signed-index permutation table to caller
// storage and returns the following 64-byte-aligned stage-coefficient address.
void* BuildBackendZeroPermutationTable(
    std::int32_t exponent, void* permutationStorage) noexcept;

// Original 0x1801AF4C0. Builds three complex coefficient pairs per iteration
// from the caller-provided seed, then returns the following 64-byte-aligned end.
// Raw seed words are copied unchanged where the original uses DWORD stores.
void* BuildBackendZeroStageTable(
    std::uint8_t exponent, const float* seed, std::int8_t seedExponent,
    void* destinationStorage) noexcept;

}  // namespace catb::aac::recovered

#endif
