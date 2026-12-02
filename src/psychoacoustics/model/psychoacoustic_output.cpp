#include "psychoacoustic_output.h"

#include "psychoacoustic_grouping.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

template <typename T>
T Load(const void* base, std::ptrdiff_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

std::int32_t WrappedAdd(std::int32_t first, std::int32_t second) noexcept
{
    const std::uint32_t sum = static_cast<std::uint32_t>(first) +
                              static_cast<std::uint32_t>(second);
    std::int32_t result;
    std::memcpy(&result, &sum, sizeof(result));
    return result;
}

std::size_t HeaderCopyBytes(const void* descriptor) noexcept
{
    const auto* const header = Load<const unsigned char*>(descriptor, 0);
    return static_cast<std::size_t>(Load<std::uint16_t>(header, 2)) * 4u;
}

}  // namespace

void ApplyPsychoacousticDescriptorWeights(
    const void* descriptor, float* bandValues) noexcept
{
    std::int64_t band = Load<std::int32_t>(descriptor, 0x30);
    const std::int64_t end = WrappedAdd(
        Load<std::int32_t>(descriptor, 0x34),
        Load<std::int32_t>(descriptor, 0x30));
    std::int32_t coefficientsUsed = 0;
    if (band < end) {
        if (end - band > 3) {
            const std::int64_t blocks = (end - band - 4) / 4 + 1;
            for (std::int64_t block = 0; block < blocks; ++block) {
                const auto source = static_cast<std::ptrdiff_t>(0x28) +
                                    static_cast<std::ptrdiff_t>(coefficientsUsed) * 4;
                bandValues[band] = Load<float>(descriptor, source) * bandValues[band];
                bandValues[band + 1] = bandValues[band + 1] *
                                      Load<float>(descriptor, source + 4);
                bandValues[band + 2] = Load<float>(descriptor, source + 8) *
                                      bandValues[band + 2];
                bandValues[band + 3] = Load<float>(descriptor, source + 12) *
                                      bandValues[band + 3];
                coefficientsUsed = WrappedAdd(coefficientsUsed, 4);
                band += 4;
            }
        }
        while (band < end) {
            const float coefficient = Load<float>(
                descriptor, static_cast<std::ptrdiff_t>(coefficientsUsed + 10) * 4);
            coefficientsUsed = WrappedAdd(coefficientsUsed, 1);
            bandValues[band] = coefficient * bandValues[band];
            ++band;
        }
    }
}

void ApplyPsychoacousticChannelWeights(
    const void* metadata, std::int32_t rowIndex, std::int32_t bandCount,
    float* bandValues) noexcept
{
    if (metadata == nullptr || Load<std::uint8_t>(metadata, 0) != 1)
        return;

    const std::ptrdiff_t rowOffset =
        static_cast<std::ptrdiff_t>(rowIndex) * 0x1CC + 0x790;
    std::int64_t band = 0;
    if (bandCount >= 4) {
        const std::int64_t blocks =
            (static_cast<std::int64_t>(bandCount) - 4) / 4 + 1;
        for (std::int64_t block = 0; block < blocks; ++block) {
            const auto coefficients = rowOffset + static_cast<std::ptrdiff_t>(band) * 4;
            // The second input is read before the first output store in 3FFF00.
            const float secondValue = bandValues[band + 1];
            bandValues[band] = Load<float>(metadata, coefficients) * bandValues[band];
            bandValues[band + 1] = secondValue * Load<float>(metadata, coefficients + 4);
            bandValues[band + 2] = Load<float>(metadata, coefficients + 8) *
                                  bandValues[band + 2];
            bandValues[band + 3] = Load<float>(metadata, coefficients + 12) *
                                  bandValues[band + 3];
            band += 4;
        }
    }
    while (band < bandCount) {
        bandValues[band] = Load<float>(
            metadata, rowOffset + static_cast<std::ptrdiff_t>(band) * 4) * bandValues[band];
        ++band;
    }
}

void PublishPsychoacousticModelOutputs(
    void* block, std::int32_t blockType, const void* modelParameters,
    const void* longDescriptor, const void* shortDescriptor,
    const void* optionalChannelMetadata) noexcept
{
    auto* const bytes = static_cast<unsigned char*>(block);
    if (blockType == 2) {
        // All eight pairs are published before the later weighting traversal.
        for (std::ptrdiff_t row = 0; row < 8; ++row) {
            const std::size_t count = HeaderCopyBytes(shortDescriptor);
            const auto* const firstRows = Load<const unsigned char*>(block, 0x50);
            std::memmove(bytes + 0x7EC + row * 0x3C,
                         Load<const void*>(firstRows, row * 8), count);
            const auto* const secondRows = Load<const unsigned char*>(block, 0x40);
            std::memmove(bytes + 0x9CC + row * 0x3C,
                         Load<const void*>(secondRows, row * 8), count);
        }
        for (std::int32_t row = 0; row < 8; ++row) {
            auto* const values = reinterpret_cast<float*>(
                bytes + 0x7EC + static_cast<std::ptrdiff_t>(row) * 0x3C);
            ApplyPsychoacousticDescriptorWeights(shortDescriptor, values);
            ApplyPsychoacousticChannelWeights(
                optionalChannelMetadata, row,
                Load<std::int32_t>(modelParameters, 0x30), values);
        }
    } else {
        const std::size_t count = HeaderCopyBytes(longDescriptor);
        std::memmove(bytes + 0x7EC, Load<const void*>(block, 0x48), count);
        std::memmove(bytes + 0x9CC, Load<const void*>(block, 0x38), count);
        auto* const values = reinterpret_cast<float*>(bytes + 0x7EC);
        ApplyPsychoacousticDescriptorWeights(longDescriptor, values);
        ApplyPsychoacousticChannelWeights(
            optionalChannelMetadata, 0,
            Load<std::int32_t>(modelParameters, 0x2C), values);
    }
}

void FinalizePsychoacousticChannelOutput(
    void* channel, void* block, std::int32_t blockType,
    const void* modelParameters, const void* longDescriptor,
    const void* shortDescriptor, const void* optionalChannelMetadata) noexcept
{
    PublishPsychoacousticModelOutputs(
        block, blockType, modelParameters, longDescriptor, shortDescriptor,
        optionalChannelMetadata);
    if (blockType == 2) {
        const auto* const header = Load<const unsigned char*>(shortDescriptor, 0);
        UpdatePsychoacousticShortWindowGroups(
            channel, block, Load<std::uint16_t>(header, 2));
    }
}

}  // namespace catb::aac::recovered
