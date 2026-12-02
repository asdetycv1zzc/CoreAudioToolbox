#include "pam_quantization.h"

#include <array>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

// Exact 484-byte window captured from 0x18063EFD0 through 0x18063F1B3.
constexpr std::uint32_t kScaleTableBits[] = {
    0x3f800000u, 0x40000000u, 0x40800000u, 0x41000000u,
    0x41800000u, 0x42000000u, 0x42800000u, 0x43000000u,
    0x43800000u, 0x44000000u, 0x44800000u, 0x45000000u,
    0x45800000u, 0x46000000u, 0x46800000u, 0x47000000u,
    0x47800000u, 0x48000000u, 0x48800000u, 0x49000000u,
    0x49800000u, 0x4a000000u, 0x4a800000u, 0x4b000000u,
    0x4b800000u, 0x4c000000u, 0x4c800000u, 0x4d000000u,
    0x4d800000u, 0x4e000000u, 0x4e800000u, 0x4f000000u,
    0x4f800000u, 0x50000000u, 0x50800000u, 0x51000000u,
    0x51800000u, 0x52000000u, 0x52800000u, 0x53000000u,
    0x3f800000u, 0x3f000000u, 0x3e800000u, 0x3e000000u,
    0x3d800000u, 0x3d000000u, 0x3c800000u, 0x3c000000u,
    0x3b800000u, 0x3b000000u, 0x3a800000u, 0x3a000000u,
    0x39800000u, 0x39000000u, 0x38800000u, 0x38000000u,
    0x37800000u, 0x37000000u, 0x36800000u, 0x36000000u,
    0x35800000u, 0x35000000u, 0x34800000u, 0x34000000u,
    0x33800000u, 0x33000000u, 0x32800000u, 0x32000000u,
    0x31800000u, 0x31000000u, 0x30800000u, 0x30000000u,
    0x2f800000u, 0x2f000000u, 0x2e800000u, 0x2e000000u,
    0x2d800000u, 0x2d000000u, 0x2c800000u, 0x2c000000u,
    0x3f800000u, 0x3f9837f0u, 0x3fb504f3u, 0x3fd744fdu,
    0x3f800000u, 0x3f5744fdu, 0x3f3504f3u, 0x3f1837f0u,
    0x3f800000u, 0x3f85aac3u, 0x3f8b95c2u, 0x3f91c3d3u,
    0x3f9837f0u, 0x3f9ef532u, 0x3fa5fed7u, 0x3fad583fu,
    0x3fb504f3u, 0x3fbd08a4u, 0x3fc5672au, 0x3fce248cu,
    0x3fd744feu, 0x3fe0ccdfu, 0x3feac0c7u, 0x3ff5257du,
    0x3f800000u, 0x3f75257eu, 0x3f6ac0c7u, 0x3f60cce0u,
    0x3f5744fdu, 0x3f4e248du, 0x3f45672au, 0x3f3d08a4u,
    0x3f3504f3u, 0x3f2d583fu, 0x3f25fed7u, 0x3f1ef532u,
    0x3f1837efu, 0x3f11c3d3u, 0x3f0b95c2u, 0x3f05aac3u,
    0x3ecf9097u,
};
static_assert(sizeof(kScaleTableBits) == 484);
static_assert(sizeof(float) == sizeof(std::uint32_t));

const std::array<float, 121>& capturedScaleValues() noexcept
{
    static const auto values = [] {
        std::array<float, 121> decoded;
        std::memcpy(decoded.data(), kScaleTableBits, sizeof(kScaleTableBits));
        return decoded;
    }();
    return values;
}

}  // namespace

bool IsPamScaledBlockScaleSupported(const std::int32_t scaleValue) noexcept
{
    const std::int64_t wide = scaleValue;
    const std::int64_t magnitude = wide < 0 ? -wide : wide;
    const std::int64_t quotientIndex = magnitude * 3 / 16;
    const std::int64_t quotientBase = scaleValue < 0
        ? 0 : kPamPositiveQuotientBaseWord;
    return quotientBase + quotientIndex < kPamCapturedScaleTableWordCount;
}

PamMagnitudeSignBindings NativePamMagnitudeSignBindings(
    double (*scalarTransform)(double)) noexcept
{
    return {0x7FFFFFFFFFFFFFFFULL, scalarTransform};
}

PamScaledBlockBindings NativePamScaledBlockBindings(
    const int* mode,
    int (*queryMode)()) noexcept
{
    const auto& values = capturedScaleValues();
    return {
        values.data() + 88,
        values.data(),
        values.data() + 104,
        values.data() + 40,
        values[120],
        mode,
        queryMode,
    };
}

float ComputePamQuarterScaleFactor(const std::int32_t scaleDifference) noexcept
{
    const auto& values = capturedScaleValues();
    const std::uint32_t bits = static_cast<std::uint32_t>(scaleDifference);
    if (scaleDifference < 0) {
        const std::uint32_t magnitude = 0u - bits;
        return values[40 + (magnitude >> 2)] *
            values[84 + (magnitude & 3u)];
    }
    return values[bits >> 2] * values[80 + (bits & 3u)];
}

void DispatchPamScaledBlock(
    int scaleValue,
    unsigned int count,
    void* firstBuffer,
    void* secondBuffer,
    const int* mode,
    int (*queryMode)())
{
    const auto bindings = NativePamScaledBlockBindings(mode, queryMode);
    DispatchPamScaledBlock(scaleValue, count, firstBuffer, secondBuffer, bindings);
}

}  // namespace catb::aac::recovered
